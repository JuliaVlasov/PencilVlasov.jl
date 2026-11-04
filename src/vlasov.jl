export Vlasov, initialize!, transposexv!, transposevx!
export spatial_advection!, velocity_advection!, step!, advance!, diagnostics

"""
    Vlasov(mesh; comm=MPI.COMM_WORLD, background_density=1, neutrality_tol=1e-10)

Distributed 2D2V electron Vlasov-Poisson solver. Call `MPI.Init()` first.
The physical distribution is `real.(fn)`, a 4D PencilArray in `(x,y,vx,vy)`
order, split in `vy`. `ft` is a staging pencil in the same logical order,
split in `y`. Complex storage supports reusable in-place, batched 2D FFTs;
only spatial OR velocity axes are ever transformed.

The shared slab topology supports at most `min(nx, ny, nvy)` ranks, including
uneven partitions. Use `global_view(s.fn)` for local data with global indices.
"""
mutable struct Vlasov{A,X,IX,V,IV,P,TX,TV,C}
    mesh::Mesh
    comm::MPI.Comm
    fn::A
    ft::A
    spatial_fft::X
    spatial_ifft::IX
    velocity_fft::V
    velocity_ifft::IV
    poisson::P
    to_velocity::TX
    to_spatial::TV
    interpolation_caches::C
    kx::Vector{Float64}
    ky::Vector{Float64}
    kvx::Vector{Float64}
    kvy::Vector{Float64}
    time::Float64
end

function Vlasov(mesh::Mesh; comm=MPI.COMM_WORLD, kwargs...)
    check_mpi()
    nranks = MPI.Comm_size(comm)
    nranks <= min(mesh.nx1, mesh.nx2, mesh.nx4) ||
        throw(ArgumentError("phase-space/Poisson slabs require at most min(nx, ny, nvy) ranks"))
    topology = MPITopology(comm, (nranks,))
    px = Pencil(topology, size(mesh), (4,))
    pv = Pencil(px; decomp_dims=(2,))
    fn = PencilArray{ComplexF64}(undef, px)
    ft = PencilArray{ComplexF64}(undef, pv)
    sx = plan_fft!(parent(fn), (1, 2); flags=FFTW.ESTIMATE)
    ix = plan_bfft!(parent(fn), (1, 2); flags=FFTW.ESTIMATE)
    sv = plan_fft!(parent(ft), (3, 4); flags=FFTW.ESTIMATE)
    iv = plan_bfft!(parent(ft), (3, 4); flags=FFTW.ESTIMATE)
    field = PoissonSolver(mesh, topology; comm=comm, kwargs...)
    range_local(field.density) == range_local(ft)[1:2] ||
        error("density and phase-space field layouts do not match")
    tx = PencilArrays.Transpositions.Transposition(ft, fn)
    tv = PencilArrays.Transpositions.Transposition(fn, ft)
    periodic_cache(axis, upper) = length(axis) < 3 ? nothing :
        FastInterpolations.CubicSplineCache(vcat(axis, upper);
                                            bc=FastInterpolations.PeriodicBC())
    interpolation_caches = (periodic_cache(mesh.x1, mesh.x1max),
                            periodic_cache(mesh.x2, mesh.x2max),
                            periodic_cache(mesh.x3, mesh.x3max),
                            periodic_cache(mesh.x4, mesh.x4max))
    fill!(fn, 0)
    fill!(ft, 0)
    Vlasov(mesh, comm, fn, ft, sx, ix, sv, iv, field, tx, tv, interpolation_caches,
           wavenumbers(mesh.nx1, mesh.x1min, mesh.x1max; derivative=true),
           wavenumbers(mesh.nx2, mesh.x2min, mesh.x2max; derivative=true),
           wavenumbers(mesh.nx3, mesh.x3min, mesh.x3max; derivative=true),
           wavenumbers(mesh.nx4, mesh.x4min, mesh.x4max; derivative=true), 0.0)
end

"""
    initialize!(s, f0; normalize=false)

Evaluate the real function `f0(x,y,vx,vy)` only on the local spatial pencil.
Optionally rescale to the background's total mass (discrete neutrality).
Resets the clock to zero. Initialization and all solver operations must be
called collectively on the solver communicator.
"""
function initialize!(s::Vlasov, f0; normalize=false)
    m = s.mesh
    f = global_view(s.fn)
    valid = true
    for I in CartesianIndices(f)
        i, j, k, l = Tuple(I)
        value = f0(m.x1[i], m.x2[j], m.x3[k], m.x4[l])
        if value isa Real && isfinite(value)
            f[I] = value
        else
            valid = false
        end
    end
    MPI.Allreduce(valid, MPI.LAND, s.comm) ||
        throw(ArgumentError("f0 must return finite real values"))
    if normalize
        mean_density = MPI.Allreduce(sum(real, parent(s.fn)), +, s.comm) *
                       m.dx3 * m.dx4 / (m.nx1 * m.nx2)
        isfinite(mean_density) && mean_density > 0 ||
            throw(ArgumentError("normalization requires finite positive mass"))
        parent(s.fn) .*= s.poisson.background_density / mean_density
    end
    s.time = 0
    s
end

"""Redistribute `fn` to `ft` with MPI, preserving `(x,y,vx,vy)` logical order."""
function transposexv!(s::Vlasov)
    transpose!(s.to_velocity)
    s
end

"""Redistribute `ft` back to the canonical physical pencil `fn` with MPI."""
function transposevx!(s::Vlasov)
    transpose!(s.to_spatial)
    s
end

function check_dt(dt::Real)
    isfinite(dt) || throw(ArgumentError("time step must be finite"))
end

"""Translate `fn` in `(x,y)`; choose `method=:spectral` or `:semi_lagrangian`."""
function check_advection_method(method)
    method in (:spectral, :semi_lagrangian) ||
        throw(ArgumentError("method must be :spectral or :semi_lagrangian"))
end

function periodic_queries!(queries, coordinates, displacement, lower, period)
    for i in eachindex(coordinates)
        queries[i] = lower + mod(coordinates[i] - displacement - lower, period)
    end
    queries
end

function cubic_translate_line!(output, cache, input, queries)
    input[end] = input[1]
    FastInterpolations.cubic_interp!(output, cache, input, queries)
end

function spatial_semi_lagrangian!(s, dt)
    f = global_view(s.fn)
    m = s.mesh
    nx, ny = m.nx1, m.nx2
    cx, cy = s.interpolation_caches[1:2]
    (cx === nothing || cy === nothing) &&
        throw(ArgumentError(
            "semi-Lagrangian transport requires at least 3 points per advected axis"))
    xinput, xoutput, xqueries = Vector{Float64}(undef, nx + 1),
                                Vector{Float64}(undef, nx), Vector{Float64}(undef, nx)
    yinput, youtput, yqueries = Vector{Float64}(undef, ny + 1),
                                Vector{Float64}(undef, ny), Vector{Float64}(undef, ny)

    for l in axes(f, 4), k in axes(f, 3), j in axes(f, 2)
        velocity = m.x3[k]
        for i in 1:nx
            xinput[i] = real(f[i, j, k, l])
        end
        periodic_queries!(xqueries, m.x1, dt * velocity, m.x1min, m.x1max - m.x1min)
        cubic_translate_line!(xoutput, cx, xinput, xqueries)
        for i in 1:nx
            f[i, j, k, l] = xoutput[i]
        end
    end

    for l in axes(f, 4), k in axes(f, 3), i in axes(f, 1)
        velocity = m.x4[l]
        for j in 1:ny
            yinput[j] = real(f[i, j, k, l])
        end
        periodic_queries!(yqueries, m.x2, dt * velocity, m.x2min, m.x2max - m.x2min)
        cubic_translate_line!(youtput, cy, yinput, yqueries)
        for j in 1:ny
            f[i, j, k, l] = youtput[j]
        end
    end
    s
end

function spatial_advection!(s::Vlasov, dt::Real; method=:spectral)
    check_dt(dt)
    check_advection_method(method)
    method === :semi_lagrangian && return spatial_semi_lagrangian!(s, dt)
    a = parent(s.fn)
    mul!(a, s.spatial_fft, a)
    f = global_view(s.fn)
    m = s.mesh
    for I in CartesianIndices(f)
        i, j, k, l = Tuple(I)
        f[I] *= cis(-dt * (s.kx[i] * m.x3[k] + s.ky[j] * m.x4[l]))
    end
    mul!(a, s.spatial_ifft, a)
    a .= real.(a) ./ (m.nx1 * m.nx2)
    s
end

"""
    velocity_advection!(s, dt; ex=s.poisson.ex, ey=s.poisson.ey, method=:spectral)

Translate `ft` in `(vx,vy)` with acceleration `-E`, holding positions fixed.
`ft` must first be populated by `transposexv!`. Fields are local `(x,y)`
slabs with exactly the density layout. This operation does not update `fn`.
`method` may be `:spectral` or `:semi_lagrangian`.
"""
function velocity_semi_lagrangian!(s, dt, ex, ey)
    f = global_view(s.ft)
    m = s.mesh
    nvx, nvy = m.nx3, m.nx4
    cvx, cvy = s.interpolation_caches[3:4]
    (cvx === nothing || cvy === nothing) &&
        throw(ArgumentError(
            "semi-Lagrangian transport requires at least 3 points per advected axis"))
    vxinput, vxoutput, vxqueries = Vector{Float64}(undef, nvx + 1),
                                  Vector{Float64}(undef, nvx), Vector{Float64}(undef, nvx)
    vyinput, vyoutput, vyqueries = Vector{Float64}(undef, nvy + 1),
                                  Vector{Float64}(undef, nvy), Vector{Float64}(undef, nvy)
    rx, ry = range_local(s.ft)[1:2]

    for j in axes(f, 2), i in axes(f, 1)
        ii, jj = i - first(rx) + 1, j - first(ry) + 1
        acceleration = dt * real(ex[ii, jj])
        for l in 1:nvy
            for k in 1:nvx
                vxinput[k] = real(f[i, j, k, l])
            end
            periodic_queries!(vxqueries, m.x3, -acceleration, m.x3min, m.x3max - m.x3min)
            cubic_translate_line!(vxoutput, cvx, vxinput, vxqueries)
            for k in 1:nvx
                f[i, j, k, l] = vxoutput[k]
            end
        end
    end

    for j in axes(f, 2), i in axes(f, 1)
        ii, jj = i - first(rx) + 1, j - first(ry) + 1
        acceleration = dt * real(ey[ii, jj])
        for k in 1:nvx
            for l in 1:nvy
                vyinput[l] = real(f[i, j, k, l])
            end
            periodic_queries!(vyqueries, m.x4, -acceleration, m.x4min, m.x4max - m.x4min)
            cubic_translate_line!(vyoutput, cvy, vyinput, vyqueries)
            for l in 1:nvy
                f[i, j, k, l] = vyoutput[l]
            end
        end
    end
    s
end

function velocity_advection!(s::Vlasov, dt::Real; ex=s.poisson.ex, ey=s.poisson.ey,
                             method=:spectral)
    check_dt(dt)
    check_advection_method(method)
    layout_matches = size(ex) == size(ey) == size(s.poisson.density)
    for field in (ex, ey)
        if field isa PencilArray
            layout_matches &= range_local(field) == range_local(s.poisson.density)
        end
    end
    MPI.Allreduce(layout_matches, MPI.LAND, s.comm) ||
        throw(DimensionMismatch("fields must match the local density slab"))
    ex_local = ex isa PencilArray ? parent(ex) : ex
    ey_local = ey isa PencilArray ? parent(ey) : ey
    valid = all(z -> isfinite(z) && iszero(imag(z)), ex_local) &&
            all(z -> isfinite(z) && iszero(imag(z)), ey_local)
    MPI.Allreduce(valid, MPI.LAND, s.comm) ||
        throw(ArgumentError("fields must contain finite real values"))
    method === :semi_lagrangian && return velocity_semi_lagrangian!(s, dt, ex_local, ey_local)
    a = parent(s.ft)
    mul!(a, s.velocity_fft, a)
    f = global_view(s.ft)
    rx, ry = range_local(s.ft)[1:2]
    for I in CartesianIndices(f)
        i, j, k, l = Tuple(I)
        ii, jj = i - first(rx) + 1, j - first(ry) + 1
        f[I] *= cis(dt * (s.kvx[k] * real(ex[ii, jj]) + s.kvy[l] * real(ey[ii, jj])))
    end
    mul!(a, s.velocity_ifft, a)
    a .= real.(a) ./ (s.mesh.nx3 * s.mesh.nx4)
    s
end

"""
    step!(s, dt)

Second-order Strang step: spatial half step, density/Poisson solve at that
intermediate state, full velocity step, spatial half step. On return `fn` is
the final physical distribution; fields still describe the intermediate state.
`diagnostics(s)` refreshes fields at the final time.
"""
function step!(s::Vlasov, dt::Real)
    check_dt(dt)
    spatial_advection!(s, dt / 2)
    transposexv!(s)
    compute_charge!(s)
    poisson!(s.poisson)
    velocity_advection!(s, dt)
    transposevx!(s)
    spatial_advection!(s, dt / 2)
    s.time += dt
    s
end

"""Advance by `nsteps` collective Strang steps of size `dt`."""
function advance!(s::Vlasov, dt::Real, nsteps::Integer)
    check_dt(dt)
    nsteps >= 0 || throw(ArgumentError("nsteps must be nonnegative"))
    for _ in 1:nsteps
        step!(s, dt)
    end
    s
end

"""
    diagnostics(s)

Collective final-time diagnostics (same result on every rank). Refreshes
density and fields, without changing `fn`. Energies and momenta use rectangular
quadrature. `velocity_boundary_ratio` is the maximum absolute distribution on
the first/last velocity planes divided by its maximum absolute value; monitor
it to detect wraparound. It is not a rigorous tail-error bound.
"""
function diagnostics(s::Vlasov)
    transposexv!(s)
    compute_charge!(s)
    poisson!(s.poisson)
    m = s.mesh
    f = global_view(s.fn)
    mass = sum(real, parent(s.fn))
    indices = CartesianIndices(f)
    linear_indices = Base.OneTo(length(f))
    kinetic = sum(linear_indices) do n
        I = indices[n]
        real(f[n]) * (m.x3[I[3]]^2 + m.x4[I[4]]^2) / 2
    end
    px = sum(n -> real(f[n]) * m.x3[indices[n][3]], linear_indices)
    py = sum(n -> real(f[n]) * m.x4[indices[n][4]], linear_indices)
    boundary = peak = 0.0
    minimum_f = Inf
    for I in CartesianIndices(f)
        _, _, k, l = Tuple(I)
        value = real(f[I])
        peak = max(peak, abs(value))
        minimum_f = min(minimum_f, value)
        if k == 1 || k == m.nx3 || l == 1 || l == m.nx4
            boundary = max(boundary, abs(value))
        end
    end
    dv = m.dx1 * m.dx2 * m.dx3 * m.dx4
    mass, kinetic, px, py = MPI.Allreduce([mass, kinetic, px, py], +, s.comm) .* dv
    boundary, peak = MPI.Allreduce([boundary, peak], max, s.comm)
    minimum_f = MPI.Allreduce(minimum_f, min, s.comm)
    electric = MPI.Allreduce(sum(abs2, parent(s.poisson.ex)) +
                            sum(abs2, parent(s.poisson.ey)), +, s.comm) *
               m.dx1 * m.dx2 / 2
    (; time=s.time, mass, kinetic_energy=kinetic, electric_energy=electric,
       total_energy=kinetic + electric, momentum=(px, py), minimum_f,
       velocity_boundary_ratio=peak == 0 ? 0.0 : boundary / peak)
end
