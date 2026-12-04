export PoissonSolver, poisson!

"""
    PoissonSolver(mesh; comm=MPI.COMM_WORLD, background_density=1, neutrality_tol=1e-10)

Reusable distributed 2D Poisson workspace. MPI must already be initialized.
`density`, `ex`, and `ey` use physical `(x, y)` indices, distributed in `y`.
`poisson!(solver)` solves `-laplacian(phi) = background_density - density`,
with `E = -gradient(phi)`. Non-neutral input is rejected, not silently corrected.
"""
struct PoissonSolver{P,A,B}
    mesh::Mesh
    comm::MPI.Comm
    background_density::Float64
    neutrality_tol::Float64
    plan::P
    density::A
    charge::A
    ex::A
    ey::A
    charge_hat::B
    ex_hat::B
    ey_hat::B
    kx::Vector{Float64}
    ky::Vector{Float64}
    dxk::Vector{Float64}
    dyk::Vector{Float64}
end

function check_mpi()
    MPI.Initialized() && !MPI.Finalized() ||
        throw(ArgumentError("call MPI.Init() before constructing a solver"))
end

function PoissonSolver(mesh::Mesh; comm=MPI.COMM_WORLD, kwargs...)
    check_mpi()
    topology = MPITopology(comm, (MPI.Comm_size(comm),))
    PoissonSolver(mesh, topology; comm=comm, kwargs...)
end

function PoissonSolver(mesh::Mesh, topology; comm=MPI.COMM_WORLD,
                       background_density=1.0, neutrality_tol=1e-10)
    isfinite(background_density) && background_density > 0 ||
        throw(ArgumentError("background_density must be finite and positive"))
    isfinite(neutrality_tol) && neutrality_tol >= 0 ||
        throw(ArgumentError("neutrality_tol must be finite and nonnegative"))
    MPI.Comm_size(comm) <= min(mesh.nx1, mesh.nx2) ||
        throw(ArgumentError("Poisson slabs require at most min(nx, ny) ranks"))
    pen = Pencil(topology, (mesh.nx1, mesh.nx2), (2,))
    plan = PencilFFTPlan(pen, Transforms.FFT(); permute_dims=Val(false))
    density, charge, ex, ey = allocate_input(plan, Val(4))
    charge_hat, ex_hat, ey_hat = allocate_output(plan, Val(3))
    for a in (density, charge, ex, ey, charge_hat, ex_hat, ey_hat)
        fill!(a, 0)
    end
    kx = wavenumbers(mesh.nx1, mesh.x1min, mesh.x1max)
    ky = wavenumbers(mesh.nx2, mesh.x2min, mesh.x2max)
    dxk = wavenumbers(mesh.nx1, mesh.x1min, mesh.x1max; derivative=true)
    dyk = wavenumbers(mesh.nx2, mesh.x2min, mesh.x2max; derivative=true)
    PoissonSolver(mesh, comm, Float64(background_density), Float64(neutrality_tol),
                  plan, density, charge, ex, ey, charge_hat, ex_hat, ey_hat,
                  kx, ky, dxk, dyk)
end

function poisson!(p::PoissonSolver)
    n = parent(p.density)
    valid = MPI.Allreduce(all(z -> isfinite(z) && iszero(imag(z)), n), MPI.LAND, p.comm)
    valid || throw(ArgumentError("density must contain finite real values"))
    mean_density = MPI.Allreduce(sum(real, n), +, p.comm) /
                   (p.mesh.nx1 * p.mesh.nx2)
    abs(mean_density - p.background_density) <=
        p.neutrality_tol * p.background_density ||
        throw(ArgumentError("non-neutral density: mean=$mean_density, background=$(p.background_density)"))
    parent(p.charge) .= p.background_density .- real.(n)
    mul!(p.charge_hat, p.plan, p.charge)
    rho = global_view(p.charge_hat)
    ex, ey = global_view(p.ex_hat), global_view(p.ey_hat)
    for I in CartesianIndices(rho)
        i, j = Tuple(I)
        k2 = p.kx[i]^2 + p.ky[j]^2
        if i == 1 && j == 1
            rho[I] = 0
            ex[I] = ey[I] = 0
        else
            ex[I] = -im * p.dxk[i] / k2 * rho[I]
            ey[I] = -im * p.dyk[j] / k2 * rho[I]
        end
    end
    ldiv!(p.ex, p.plan, p.ex_hat)
    ldiv!(p.ey, p.plan, p.ey_hat)
    parent(p.ex) .= real.(parent(p.ex))
    parent(p.ey) .= real.(parent(p.ey))
    p
end

"""
    poisson!(ex, ey, mesh, charge)

Serial convenience interface for `-laplacian(phi) = charge`, `E = -gradient(phi)`.
Destroys `charge`. The charge must have zero mean; the potential's zero mode
and even-grid Nyquist derivatives are set to zero.
"""
function poisson!(ex::Matrix{ComplexF64}, ey::Matrix{ComplexF64},
                  mesh::Mesh, charge::Matrix{ComplexF64})
    dims = (mesh.nx1, mesh.nx2)
    size(ex) == size(ey) == size(charge) == dims ||
        throw(DimensionMismatch("field and charge sizes must be $dims"))
    all(z -> isfinite(z) && iszero(imag(z)), charge) ||
        throw(ArgumentError("charge must contain finite real values"))
    abs(sum(charge) / length(charge)) <= 1e-10 ||
        throw(ArgumentError("periodic Poisson charge must have zero mean"))
    kx = wavenumbers(mesh.nx1, mesh.x1min, mesh.x1max)
    ky = wavenumbers(mesh.nx2, mesh.x2min, mesh.x2max)
    dxk = wavenumbers(mesh.nx1, mesh.x1min, mesh.x1max; derivative=true)
    dyk = wavenumbers(mesh.nx2, mesh.x2min, mesh.x2max; derivative=true)
    fft!(charge)
    for j in axes(charge, 2), i in axes(charge, 1)
        k2 = kx[i]^2 + ky[j]^2
        if i == 1 && j == 1
            charge[i, j] = 0
            ex[i, j] = ey[i, j] = 0
        else
            ex[i, j] = -im * dxk[i] / k2 * charge[i, j]
            ey[i, j] = -im * dyk[j] / k2 * charge[i, j]
        end
    end
    ifft!(ex)
    ifft!(ey)
    ex .= real.(ex)
    ey .= real.(ey)
    nothing
end
