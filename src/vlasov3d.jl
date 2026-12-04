export Mesh3D3V, Vlasov3D3V

"""
    Mesh3D3V(sizes; bounds)

Endpoint-excluding periodic mesh in `(x,y,z,vx,vy,vz)`. Velocity boundaries
must be sufficiently far into the tails for periodic interpolation.
"""
struct Mesh3D3V
    sizes::NTuple{6,Int}
    bounds::NTuple{6,Tuple{Float64,Float64}}
    axes::NTuple{6,Vector{Float64}}
    spacing::NTuple{6,Float64}
end

function Mesh3D3V(sizes::NTuple{6,<:Integer}; bounds)
    all(n -> n >= 3, sizes) ||
        throw(ArgumentError("each axis requires at least three points for cubic interpolation"))
    length(bounds) == 6 || throw(ArgumentError("six pairs of bounds are required"))
    all(b -> length(b) == 2 && all(isfinite, b) && b[1] < b[2], bounds) ||
        throw(ArgumentError("bounds must be finite increasing pairs"))
    dims = ntuple(i -> Int(sizes[i]), 6)
    box = ntuple(i -> (Float64(bounds[i][1]), Float64(bounds[i][2])), 6)
    spacing = ntuple(i -> (box[i][2] - box[i][1]) / dims[i], 6)
    axes = ntuple(i -> [box[i][1] + (j - 1) * spacing[i] for j in 1:dims[i]], 6)
    Mesh3D3V(dims, box, axes, spacing)
end

Base.size(m::Mesh3D3V) = m.sizes

struct Poisson3D{P,A,B}
    mesh::Mesh3D3V
    comm::MPI.Comm
    background::Float64
    plan::P
    density::A
    charge::A
    electric::NTuple{3,A}
    charge_hat::B
    electric_hat::NTuple{3,B}
    k::NTuple{3,Vector{Float64}}
    dk::NTuple{3,Vector{Float64}}
end

function Poisson3D(m::Mesh3D3V, topology; comm, background)
    isfinite(background) && background > 0 ||
        throw(ArgumentError("background must be finite and positive"))
    p = Pencil(topology, m.sizes[1:3], (3,))
    plan = PencilFFTPlan(p, Transforms.FFT(); permute_dims=Val(false))
    density, charge, ex, ey, ez = allocate_input(plan, Val(5))
    rhohat, exhat, eyhat, ezhat = allocate_output(plan, Val(4))
    k = ntuple(i -> wavenumbers(m.sizes[i], m.bounds[i]...), 3)
    dk = ntuple(i -> wavenumbers(m.sizes[i], m.bounds[i]...; derivative=true), 3)
    Poisson3D(m, comm, Float64(background), plan, density, charge,
              (ex, ey, ez), rhohat, (exhat, eyhat, ezhat), k, dk)
end

function poisson!(p::Poisson3D)
    n = parent(p.density)
    MPI.Allreduce(all(z -> isfinite(z) && iszero(imag(z)), n), MPI.LAND, p.comm) ||
        throw(ArgumentError("density must contain finite real values"))
    mean_density = MPI.Allreduce(sum(real, n), +, p.comm) / prod(p.mesh.sizes[1:3])
    abs(mean_density - p.background) <= 1e-10 * p.background ||
        throw(ArgumentError("non-neutral density: mean=$mean_density, background=$(p.background)"))
    parent(p.charge) .= p.background .- real.(n)
    mul!(p.charge_hat, p.plan, p.charge)
    rho = global_view(p.charge_hat)
    ehat = map(global_view, p.electric_hat)
    for I in CartesianIndices(rho)
        i, j, k = Tuple(I)
        k2 = p.k[1][i]^2 + p.k[2][j]^2 + p.k[3][k]^2
        if i == 1 && j == 1 && k == 1
            for a in 1:3
                ehat[a][I] = 0
            end
        else
            for a in 1:3
                ehat[a][I] = -im * p.dk[a][I[a]] * rho[I] / k2
            end
        end
    end
    for a in 1:3
        ldiv!(p.electric[a], p.plan, p.electric_hat[a])
        parent(p.electric[a]) .= real.(parent(p.electric[a]))
    end
    p
end

"""
    Vlasov3D3V(mesh; comm=MPI.COMM_WORLD, background_density=1)

Distributed 6D electron Vlasov-Poisson solver. MPI must already be initialized.
The spatial-transport slab is distributed in `vz` and the velocity-transport
slab in `z`. Each slab keeps all three axes of the corresponding transport
local. The 3D fields are distributed in `z`. At most
`min(nx, ny, nz, nvz)` ranks are supported by the phase-space/FFT slabs.
"""
mutable struct Vlasov3D3V{A,P,T,C}
    mesh::Mesh3D3V
    comm::MPI.Comm
    fn::A
    ft::A
    poisson::P
    to_velocity::T
    to_spatial::T
    caches::C
    time::Float64
end

function Vlasov3D3V(m::Mesh3D3V; comm=MPI.COMM_WORLD, background_density=1.0)
    check_mpi()
    MPI.Comm_size(comm) <= min(m.sizes[1], m.sizes[2], m.sizes[3], m.sizes[6]) ||
        throw(ArgumentError("too many ranks for 3D phase-space/Poisson slabs"))
    topology = MPITopology(comm, (MPI.Comm_size(comm),))
    px = Pencil(topology, m.sizes, (6,))
    pv = Pencil(px; decomp_dims=(3,))
    fn = PencilArray{Float64}(undef, px)
    ft = PencilArray{Float64}(undef, pv)
    p = Poisson3D(m, topology; comm, background=background_density)
    range_local(p.density) == range_local(ft)[1:3] ||
        error("density and phase-space field layouts do not match")
    tx = PencilArrays.Transpositions.Transposition(ft, fn)
    tv = PencilArrays.Transpositions.Transposition(fn, ft)
    caches = ntuple(i -> FastInterpolations.CubicSplineCache(
        vcat(m.axes[i], m.bounds[i][2]); bc=FastInterpolations.PeriodicBC()), 6)
    fill!(fn, 0)
    fill!(ft, 0)
    Vlasov3D3V(m, comm, fn, ft, p, tx, tv, caches, 0.0)
end

function initialize!(s::Vlasov3D3V, f0)
    f = global_view(s.fn)
    valid = true
    for I in CartesianIndices(f)
        value = f0(ntuple(a -> s.mesh.axes[a][I[a]], 6)...)
        if value isa Real && isfinite(value)
            f[I] = value
        else
            valid = false
        end
    end
    MPI.Allreduce(valid, MPI.LAND, s.comm) ||
        throw(ArgumentError("f0 must return finite real values"))
    s.time = 0
    s
end

transposexv!(s::Vlasov3D3V) = (transpose!(s.to_velocity); s)
transposevx!(s::Vlasov3D3V) = (transpose!(s.to_spatial); s)

function compute_charge!(s::Vlasov3D3V)
    f, n = parent(s.ft), parent(s.poisson.density)
    fill!(n, 0)
    dv = prod(s.mesh.spacing[4:6])
    for l in axes(f, 6), k in axes(f, 5), j in axes(f, 4),
        z in axes(f, 3), y in axes(f, 2), x in axes(f, 1)
        n[x, y, z] += f[x, y, z, j, k, l] * dv
    end
    s.poisson.density
end

function transport3d_axis!(s::Vlasov3D3V, axis, dt, spatial)
    f = global_view(spatial ? s.fn : s.ft)
    m = s.mesh
    n = m.sizes[axis]
    input, output, queries = Vector{Float64}(undef, n + 1),
                             Vector{Float64}(undef, n), Vector{Float64}(undef, n)
    ranges = ntuple(a -> a == axis ? (1:1) : axes(f, a), 6)
    field = spatial ? nothing : global_view(s.poisson.electric[axis - 3])
    for I in CartesianIndices(ranges)
        displacement = spatial ? dt * m.axes[axis + 3][I[axis + 3]] :
                       -dt * real(field[I[1], I[2], I[3]])
        for i in 1:n
            idx = CartesianIndex(ntuple(a -> a == axis ? i : I[a], 6))
            input[i] = f[idx]
        end
        periodic_queries!(queries, m.axes[axis], displacement, m.bounds[axis][1],
                          m.bounds[axis][2] - m.bounds[axis][1])
        cubic_translate_line!(output, s.caches[axis], input, queries)
        for i in 1:n
            idx = CartesianIndex(ntuple(a -> a == axis ? i : I[a], 6))
            f[idx] = output[i]
        end
    end
    s
end

"""Apply a 3D position half-step, midpoint field solve, velocity step, position half-step."""
function step!(s::Vlasov3D3V, dt::Real)
    check_dt(dt)
    for a in 1:3
        transport3d_axis!(s, a, dt / 2, true)
    end
    transposexv!(s)
    compute_charge!(s)
    poisson!(s.poisson)
    for a in 4:6
        transport3d_axis!(s, a, dt, false)
    end
    transposevx!(s)
    for a in 1:3
        transport3d_axis!(s, a, dt / 2, true)
    end
    s.time += dt
    s
end

function advance!(s::Vlasov3D3V, dt::Real, nsteps::Integer)
    check_dt(dt)
    nsteps >= 0 || throw(ArgumentError("nsteps must be nonnegative"))
    for _ in 1:nsteps
        step!(s, dt)
    end
    s
end

"""Collectively refresh the 3D fields and return mass, energy, and velocity-tail diagnostics."""
function diagnostics(s::Vlasov3D3V)
    transposexv!(s)
    compute_charge!(s)
    poisson!(s.poisson)
    m = s.mesh
    f = global_view(s.fn)
    mass = sum(parent(s.fn))
    kinetic = peak = boundary = 0.0
    minf = Inf
    for I in CartesianIndices(f)
        v2 = sum(a -> m.axes[a][I[a]]^2, 4:6)
        value = f[I]
        kinetic += value * v2 / 2
        peak = max(peak, abs(value))
        minf = min(minf, value)
        if any(a -> I[a] == 1 || I[a] == m.sizes[a], 4:6)
            boundary = max(boundary, abs(value))
        end
    end
    mass, kinetic = MPI.Allreduce([mass, kinetic], +, s.comm) .* prod(m.spacing)
    peak, boundary = MPI.Allreduce([peak, boundary], max, s.comm)
    minf = MPI.Allreduce(minf, min, s.comm)
    local_energy = sum(a -> sum(abs2, parent(a)), s.poisson.electric)
    electric = MPI.Allreduce(local_energy, +, s.comm) * prod(m.spacing[1:3]) / 2
    (; time=s.time, mass, kinetic_energy=kinetic, electric_energy=electric,
       total_energy=kinetic + electric, minimum_f=minf,
       velocity_boundary_ratio=peak == 0 ? 0.0 : boundary / peak)
end
