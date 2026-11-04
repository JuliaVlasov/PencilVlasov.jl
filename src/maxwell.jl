export Mesh3V, VlasovMaxwell

"""
    VlasovMaxwell(mesh::Mesh3V; comm=MPI.COMM_WORLD, c=1,
                  background_density=1, neutrality_tol=1e-10)

Distributed 2D3V electron Vlasov-Maxwell solver. The five-dimensional
distribution is `f[x,y,vx,vy,vz]`; all six electromagnetic field components
are evolved by a two-dimensional PSTD discretization. Call `MPI.Init()` first.

The normalized convention is electron charge-to-mass ratio `-1`, unit
permittivity, `mu=1/c^2`, and a uniform immobile positive background.
Velocity transport wraps periodically in all three truncated velocity axes.
"""
mutable struct VlasovMaxwell{A,F,H,SX,IX,TX,TV,P,C}
    mesh::Mesh3V
    comm::MPI.Comm
    background_density::Float64
    neutrality_tol::Float64
    c::Float64
    fn::A
    ft::A
    spatial_fft::SX
    spatial_ifft::IX
    to_velocity::TX
    to_spatial::TV
    field_plan::P
    E::NTuple{3,F}
    B::NTuple{3,F}
    J::NTuple{3,F}
    rho::F
    E_hat::NTuple{3,H}
    B_hat::NTuple{3,H}
    J_hat::NTuple{3,H}
    rho_hat::H
    interpolation_caches::C
    kx::Vector{Float64}
    ky::Vector{Float64}
    time::Float64
end

function VlasovMaxwell(mesh::Mesh3V; comm=MPI.COMM_WORLD, c=1.0,
                       background_density=1.0, neutrality_tol=1e-10)
    check_mpi()
    isfinite(c) && c > 0 || throw(ArgumentError("c must be finite and positive"))
    isfinite(background_density) && background_density > 0 ||
        throw(ArgumentError("background_density must be finite and positive"))
    isfinite(neutrality_tol) && neutrality_tol >= 0 ||
        throw(ArgumentError("neutrality_tol must be finite and nonnegative"))
    nranks = MPI.Comm_size(comm)
    nranks <= min(mesh.nx, mesh.ny, mesh.nvz) ||
        throw(ArgumentError("2D3V slabs support at most min(nx, ny, nvz) ranks"))

    topology = MPITopology(comm, (nranks,))
    px = Pencil(topology, size(mesh), (5,))
    pv = Pencil(px; decomp_dims=(2,))
    fn = PencilArray{ComplexF64}(undef, px)
    ft = PencilArray{ComplexF64}(undef, pv)
    spatial_fft = plan_fft!(parent(fn), (1, 2); flags=FFTW.ESTIMATE)
    spatial_ifft = plan_bfft!(parent(fn), (1, 2); flags=FFTW.ESTIMATE)
    field_pencil = Pencil(topology, (mesh.nx, mesh.ny), (2,))
    field_plan = PencilFFTPlan(field_pencil, Transforms.FFT(); permute_dims=Val(false))
    input = allocate_input(field_plan, Val(10))
    output = allocate_output(field_plan, Val(10))
    E, B, J = (input[1], input[2], input[3]), (input[4], input[5], input[6]),
              (input[7], input[8], input[9])
    rho = input[10]
    E_hat = (output[1], output[2], output[3])
    B_hat = (output[4], output[5], output[6])
    J_hat = (output[7], output[8], output[9])
    rho_hat = output[10]
    range_local(rho) == range_local(ft)[1:2] ||
        error("Maxwell fields and velocity-complete phase-space layout do not match")
    to_velocity = PencilArrays.Transpositions.Transposition(ft, fn)
    to_spatial = PencilArrays.Transpositions.Transposition(fn, ft)
    periodic_cache(axis, upper) = FastInterpolations.CubicSplineCache(
        vcat(axis, upper); bc=FastInterpolations.PeriodicBC())
    caches = (periodic_cache(mesh.vx, mesh.vxmax),
              periodic_cache(mesh.vy, mesh.vymax),
              periodic_cache(mesh.vz, mesh.vzmax))
    foreach(a -> fill!(a, 0), (fn, ft, E..., B..., J..., rho,
                               E_hat..., B_hat..., J_hat..., rho_hat))
    VlasovMaxwell(mesh, comm, Float64(background_density), Float64(neutrality_tol),
                  Float64(c), fn, ft, spatial_fft, spatial_ifft, to_velocity,
                  to_spatial, field_plan, E, B, J, rho, E_hat, B_hat, J_hat,
                  rho_hat, caches,
                  wavenumbers(mesh.nx, mesh.xmin, mesh.xmax; derivative=true),
                  wavenumbers(mesh.ny, mesh.ymin, mesh.ymax; derivative=true), 0.0)
end

"""Redistribute the 5D distribution to the layout with complete velocity axes."""
function transposexv!(s::VlasovMaxwell)
    transpose!(s.to_velocity)
    s
end

"""Redistribute the 5D distribution to the spatial-FFT layout."""
function transposevx!(s::VlasovMaxwell)
    transpose!(s.to_spatial)
    s
end

"""
    initialize!(s::VlasovMaxwell, f0; normalize=false, magnetic=(0,0,0))

Initialize `f0(x,y,vx,vy,vz)`, require periodic neutrality, and project the
initial electric field onto Gauss's law using the PSTD spectral derivative.
The magnetic field is initialized to the supplied spatially uniform triple.
"""
function initialize!(s::VlasovMaxwell, f0; normalize=false, magnetic=(0.0, 0.0, 0.0))
    length(magnetic) == 3 && all(isfinite, magnetic) ||
        throw(ArgumentError("magnetic must contain three finite components"))
    m = s.mesh
    f = global_view(s.fn)
    valid = true
    for I in CartesianIndices(f)
        i, j, k, l, q = Tuple(I)
        value = f0(m.x[i], m.y[j], m.vx[k], m.vy[l], m.vz[q])
        if value isa Real && isfinite(value)
            f[I] = value
        else
            valid = false
        end
    end
    MPI.Allreduce(valid, MPI.LAND, s.comm) ||
        throw(ArgumentError("f0 must return finite real values"))
    if normalize
        mass = MPI.Allreduce(sum(real, parent(s.fn)), +, s.comm) *
               m.dvx * m.dvy * m.dvz * m.dx * m.dy
        isfinite(mass) && mass > 0 ||
            throw(ArgumentError("normalization requires finite positive mass"))
        parent(s.fn) .*= s.background_density * m.nx * m.ny * m.dx * m.dy / mass
    end
    s.time = 0.0
    for i in 1:3
        fill!(s.B[i], magnetic[i])
    end
    transposexv!(s)
    compute_maxwell_moments!(s)
    mean_charge = MPI.Allreduce(sum(real, parent(s.rho)), +, s.comm) / (m.nx * m.ny)
    abs(mean_charge) <= s.neutrality_tol * s.background_density ||
        throw(ArgumentError("non-neutral initial density: mean charge=$mean_charge"))
    project_electric_field!(s)
    transposevx!(s)
    s
end

function compute_maxwell_moments!(s::VlasovMaxwell)
    f = parent(s.ft)
    rho = parent(s.rho)
    currents = map(parent, s.J)
    fill!(rho, s.background_density)
    foreach(a -> fill!(a, 0), currents)
    m = s.mesh
    ranges = range_local(s.ft)
    dv = m.dvx * m.dvy * m.dvz
    for q in axes(f, 5), l in axes(f, 4), k in axes(f, 3), j in axes(f, 2), i in axes(f, 1)
        value = real(f[i, j, k, l, q]) * dv
        vx = m.vx[first(ranges[3]) + k - 1]
        vy = m.vy[first(ranges[4]) + l - 1]
        vz = m.vz[first(ranges[5]) + q - 1]
        rho[i, j] -= value
        currents[1][i, j] += vx * value
        currents[2][i, j] += vy * value
        currents[3][i, j] += vz * value
    end
    s
end

function project_electric_field!(s::VlasovMaxwell)
    mul!(s.rho_hat, s.field_plan, s.rho)
    rho_hat = global_view(s.rho_hat)
    ex_hat, ey_hat = global_view(s.E_hat[1]), global_view(s.E_hat[2])
    fill!(s.E_hat[3], 0)
    for I in CartesianIndices(rho_hat)
        i, j = Tuple(I)
        k2 = s.kx[i]^2 + s.ky[j]^2
        if iszero(k2)
            ex_hat[I] = ey_hat[I] = 0
        else
            ex_hat[I] = -im * s.kx[i] / k2 * rho_hat[I]
            ey_hat[I] = -im * s.ky[j] / k2 * rho_hat[I]
        end
    end
    for i in 1:3
        ldiv!(s.E[i], s.field_plan, s.E_hat[i])
        parent(s.E[i]) .= real.(parent(s.E[i]))
    end
    s
end

function spatial_advection!(s::VlasovMaxwell, dt::Real; method=:spectral)
    check_dt(dt)
    check_advection_method(method)
    method === :spectral ||
        throw(ArgumentError("VlasovMaxwell spatial transport currently requires method=:spectral"))
    a = parent(s.fn)
    mul!(a, s.spatial_fft, a)
    f = global_view(s.fn)
    m = s.mesh
    for I in CartesianIndices(f)
        i, j, k, l, q = Tuple(I)
        f[I] *= cis(-dt * (s.kx[i] * m.vx[k] + s.ky[j] * m.vy[l]))
    end
    mul!(a, s.spatial_ifft, a)
    a .= real.(a) ./ (m.nx * m.ny)
    s
end

function velocity_kick_x!(s, dt)
    f, m = parent(s.ft), s.mesh
    ex, by, bz = parent(s.E[1]), parent(s.B[2]), parent(s.B[3])
    n = m.nvx
    input, output, queries = Vector{Float64}(undef, n + 1),
                             Vector{Float64}(undef, n), Vector{Float64}(undef, n)
    for j in axes(f, 2), i in axes(f, 1), q in axes(f, 5), l in axes(f, 4)
        acceleration = -real(ex[i, j]) - m.vy[l] * real(bz[i, j]) +
                       m.vz[q] * real(by[i, j])
        for k in 1:n
            input[k] = real(f[i, j, k, l, q])
        end
        periodic_queries!(queries, m.vx, dt * acceleration, m.vxmin, m.vxmax - m.vxmin)
        cubic_translate_line!(output, s.interpolation_caches[1], input, queries)
        for k in 1:n
            f[i, j, k, l, q] = output[k]
        end
    end
end

function velocity_kick_y!(s, dt)
    f, m = parent(s.ft), s.mesh
    ey, bx, bz = parent(s.E[2]), parent(s.B[1]), parent(s.B[3])
    n = m.nvy
    input, output, queries = Vector{Float64}(undef, n + 1),
                             Vector{Float64}(undef, n), Vector{Float64}(undef, n)
    for j in axes(f, 2), i in axes(f, 1), q in axes(f, 5), k in axes(f, 3)
        acceleration = -real(ey[i, j]) - m.vz[q] * real(bx[i, j]) +
                       m.vx[k] * real(bz[i, j])
        for l in 1:n
            input[l] = real(f[i, j, k, l, q])
        end
        periodic_queries!(queries, m.vy, dt * acceleration, m.vymin, m.vymax - m.vymin)
        cubic_translate_line!(output, s.interpolation_caches[2], input, queries)
        for l in 1:n
            f[i, j, k, l, q] = output[l]
        end
    end
end

function velocity_kick_z!(s, dt)
    f, m = parent(s.ft), s.mesh
    ez, bx, by = parent(s.E[3]), parent(s.B[1]), parent(s.B[2])
    n = m.nvz
    input, output, queries = Vector{Float64}(undef, n + 1),
                             Vector{Float64}(undef, n), Vector{Float64}(undef, n)
    for j in axes(f, 2), i in axes(f, 1), l in axes(f, 4), k in axes(f, 3)
        acceleration = -real(ez[i, j]) - m.vx[k] * real(by[i, j]) +
                       m.vy[l] * real(bx[i, j])
        for q in 1:n
            input[q] = real(f[i, j, k, l, q])
        end
        periodic_queries!(queries, m.vz, dt * acceleration, m.vzmin, m.vzmax - m.vzmin)
        cubic_translate_line!(output, s.interpolation_caches[3], input, queries)
        for q in 1:n
            f[i, j, k, l, q] = output[q]
        end
    end
end

function velocity_advection!(s::VlasovMaxwell, dt::Real; method=:semi_lagrangian)
    check_dt(dt)
    check_advection_method(method)
    method === :semi_lagrangian ||
        throw(ArgumentError("VlasovMaxwell velocity transport requires method=:semi_lagrangian"))
    velocity_kick_x!(s, dt / 2)
    velocity_kick_y!(s, dt / 2)
    velocity_kick_z!(s, dt)
    velocity_kick_y!(s, dt / 2)
    velocity_kick_x!(s, dt / 2)
    s
end

@inline function maxwell_rhs(u, current, kx, ky, c)
    ex, ey, ez, bx, by, bz = u
    jx, jy, jz = current
    (im * c^2 * ky * bz + jx,
     -im * c^2 * kx * bz + jy,
     im * c^2 * (kx * by - ky * bx) + jz,
     -im * ky * ez,
     im * kx * ez,
     -im * (kx * ey - ky * ex))
end

function maxwell_fields_step!(s::VlasovMaxwell, dt)
    for i in 1:3
        mul!(s.E_hat[i], s.field_plan, s.E[i])
        mul!(s.B_hat[i], s.field_plan, s.B[i])
        mul!(s.J_hat[i], s.field_plan, s.J[i])
    end
    ehat, bhat, jhat = map(a -> global_view.(a), (s.E_hat, s.B_hat, s.J_hat))
    for I in CartesianIndices(ehat[1])
        i, j = Tuple(I)
        u = (ehat[1][I], ehat[2][I], ehat[3][I],
             bhat[1][I], bhat[2][I], bhat[3][I])
        current = (jhat[1][I], jhat[2][I], jhat[3][I])
        r1 = maxwell_rhs(u, current, s.kx[i], s.ky[j], s.c)
        u2 = ntuple(q -> u[q] + (dt / 2) * r1[q], 6)
        r2 = maxwell_rhs(u2, current, s.kx[i], s.ky[j], s.c)
        u3 = ntuple(q -> u[q] + (dt / 2) * r2[q], 6)
        r3 = maxwell_rhs(u3, current, s.kx[i], s.ky[j], s.c)
        u4 = ntuple(q -> u[q] + dt * r3[q], 6)
        r4 = maxwell_rhs(u4, current, s.kx[i], s.ky[j], s.c)
        updated = ntuple(q -> u[q] + (dt / 6) *
                         (r1[q] + 2r2[q] + 2r3[q] + r4[q]), 6)
        for q in 1:3
            ehat[q][I] = updated[q]
            bhat[q][I] = updated[q + 3]
        end
    end
    for i in 1:3
        ldiv!(s.E[i], s.field_plan, s.E_hat[i])
        ldiv!(s.B[i], s.field_plan, s.B_hat[i])
        parent(s.E[i]) .= real.(parent(s.E[i]))
        parent(s.B[i]) .= real.(parent(s.B[i]))
    end
    s
end

"""
    step!(s::VlasovMaxwell, dt)

Second-order symmetric Vlasov-Maxwell split: a Vlasov half-step, Maxwell PSTD
RK4 update with the midpoint particle current, then a Vlasov half-step. Each
Vlasov half-step is itself spatial-half / velocity-full / spatial-half. The
Maxwell stage uses normalized `c`, unit
permittivity and electron current `-integral(v*f)`. This is not a
charge-conserving discrete current scheme: monitor Gauss residuals in
`diagnostics(s)`; exact Gauss-law preservation is not claimed.
"""
function step!(s::VlasovMaxwell, dt::Real)
    check_dt(dt)
    spatial_advection!(s, dt / 4)
    transposexv!(s)
    velocity_advection!(s, dt / 2)
    transposevx!(s)
    spatial_advection!(s, dt / 4)
    transposexv!(s)
    compute_maxwell_moments!(s)
    maxwell_fields_step!(s, dt)
    transposevx!(s)
    spatial_advection!(s, dt / 4)
    transposexv!(s)
    velocity_advection!(s, dt / 2)
    transposevx!(s)
    spatial_advection!(s, dt / 4)
    s.time += dt
    s
end

function advance!(s::VlasovMaxwell, dt::Real, nsteps::Integer)
    check_dt(dt)
    nsteps >= 0 || throw(ArgumentError("nsteps must be nonnegative"))
    for _ in 1:nsteps
        step!(s, dt)
    end
    s
end

function diagnostics(s::VlasovMaxwell)
    transposexv!(s)
    compute_maxwell_moments!(s)
    m = s.mesh
    f = parent(s.ft)
    ranges = range_local(s.ft)
    kinetic_local = 0.0
    dv = m.dvx * m.dvy * m.dvz
    for q in axes(f, 5), l in axes(f, 4), k in axes(f, 3), j in axes(f, 2), i in axes(f, 1)
        vx = m.vx[first(ranges[3]) + k - 1]
        vy = m.vy[first(ranges[4]) + l - 1]
        vz = m.vz[first(ranges[5]) + q - 1]
        kinetic_local += real(f[i, j, k, l, q]) * (vx^2 + vy^2 + vz^2) / 2 * dv
    end
    mul!(s.rho_hat, s.field_plan, s.rho)
    rho_hat = global_view(s.rho_hat)
    for i in 1:3
        mul!(s.E_hat[i], s.field_plan, s.E[i])
    end
    ex_hat, ey_hat = global_view(s.E_hat[1]), global_view(s.E_hat[2])
    gauss_error = 0.0
    for I in CartesianIndices(rho_hat)
        i, j = Tuple(I)
        gauss_error = max(gauss_error, abs(im * (s.kx[i] * ex_hat[I] +
                                                s.ky[j] * ey_hat[I]) - rho_hat[I]))
    end
    gauss_error = MPI.Allreduce(gauss_error, max, s.comm) / (s.mesh.nx * s.mesh.ny)
    mass = MPI.Allreduce(sum(s.background_density .- real.(parent(s.rho))), +, s.comm) *
           m.dx * m.dy
    kinetic = MPI.Allreduce(kinetic_local, +, s.comm) * m.dx * m.dy
    electric = sum(sum(abs2, parent(a)) for a in s.E)
    magnetic = sum(sum(abs2, parent(a)) for a in s.B)
    field_energy = MPI.Allreduce(electric + s.c^2 * magnetic, +, s.comm) * m.dx * m.dy / 2
    (time=s.time, mass, kinetic_energy=kinetic, field_energy,
     total_energy=kinetic + field_energy, gauss_residual=gauss_error)
end
