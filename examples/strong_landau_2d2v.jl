using PencilVlasov
using MPI

const STRONG_LANDAU_K = 0.5
const STRONG_LANDAU_ALPHA = 0.5
const STRONG_LANDAU_LENGTH = 4π
const STRONG_LANDAU_VMAX = 10.0
const STRONG_LANDAU_DT = 1 / 16
const STRONG_LANDAU_FINAL_TIME = 50.0

"""Strong 2D Landau initial distribution from Section 4.3 of arXiv:2301.05581."""
strong_landau_initial(x, y, vx, vy) =
    exp(-(vx^2 + vy^2) / 2) *
    (1 + STRONG_LANDAU_ALPHA *
     (cos(STRONG_LANDAU_K * x) + cos(STRONG_LANDAU_K * y))) / (2π)

"""Mean density of the stated initial condition under this mesh's velocity quadrature."""
strong_landau_background(mesh::Mesh) =
    sum(exp(-(vx^2 + vy^2) / 2) / (2π) for vx in mesh.x3, vy in mesh.x4) *
    mesh.dx3 * mesh.dx4

function strong_landau_step!(s, dt)
    spatial_advection!(s, dt / 2; method=:semi_lagrangian)
    transposexv!(s)
    compute_charge!(s)
    poisson!(s.poisson)
    velocity_advection!(s, dt; method=:semi_lagrangian)
    transposevx!(s)
    spatial_advection!(s, dt / 2; method=:semi_lagrangian)
    s.time += dt
    s
end

function parse_strong_landau_args(args)
    options = Dict{String,String}(
        "--nx" => "32",
        "--nv" => "128",
        "--dt" => string(STRONG_LANDAU_DT),
        "--final-time" => string(STRONG_LANDAU_FINAL_TIME),
        "--output" => "strong_landau_2d2v.csv",
    )
    iseven(length(args)) || throw(ArgumentError(
        "options must be --nx N --nv N --dt DT --final-time T --output FILE"))
    for i in 1:2:length(args)
        key, value = args[i], args[i + 1]
        haskey(options, key) || throw(ArgumentError("unknown option: $key"))
        options[key] = value
    end
    nx, nv = parse.(Int, (options["--nx"], options["--nv"]))
    dt, final_time = parse.(Float64, (options["--dt"], options["--final-time"]))
    nx >= 4 && nv >= 4 || throw(ArgumentError("nx and nv must be at least 4"))
    isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be finite and positive"))
    isfinite(final_time) && final_time > 0 ||
        throw(ArgumentError("final-time must be finite and positive"))
    nsteps = round(Int, final_time / dt)
    isapprox(nsteps * dt, final_time; rtol=8eps(Float64), atol=8eps(Float64)) ||
        throw(ArgumentError("final-time must be an integer multiple of dt"))
    (; nx, nv, dt, final_time, nsteps, output=options["--output"])
end

function run_strong_landau(args=ARGS; comm=MPI.COMM_WORLD)
    config = parse_strong_landau_args(args)
    MPI.Initialized() || MPI.Init()
    mesh = Mesh(config.nx, config.nx, config.nv, config.nv;
                x=(0, STRONG_LANDAU_LENGTH), y=(0, STRONG_LANDAU_LENGTH),
                vx=(-STRONG_LANDAU_VMAX, STRONG_LANDAU_VMAX),
                vy=(-STRONG_LANDAU_VMAX, STRONG_LANDAU_VMAX))
    background = strong_landau_background(mesh)
    solver = Vlasov(mesh; comm, background_density=background)
    initialize!(solver, strong_landau_initial)

    rank = MPI.Comm_rank(comm)
    rows = rank == 0 ? Vector{NTuple{5,Float64}}() : nothing
    initial = diagnostics(solver)
    rank == 0 && push!(rows, (initial.time, initial.electric_energy, initial.mass,
                              initial.total_energy, initial.velocity_boundary_ratio))
    for step in 1:config.nsteps
        strong_landau_step!(solver, config.dt)
        d = diagnostics(solver)
        if rank == 0
            push!(rows, (d.time, d.electric_energy, d.mass, d.total_energy,
                         d.velocity_boundary_ratio))
            if step % max(1, config.nsteps ÷ 20) == 0
                @info("Strong Landau damping", step=step, time=d.time,
                      electric_energy=d.electric_energy,
                      velocity_boundary_ratio=d.velocity_boundary_ratio)
            end
        end
    end
    if rank == 0
        open(config.output, "w") do io
            println(io, "time,electric_energy,mass,total_energy,velocity_boundary_ratio")
            for row in rows
                println(io, join(row, ','))
            end
        end
        println("Benchmark: strong Landau damping, 2D2V cubic semi-Lagrangian (not NuFI)")
        println("Nx=Ny=$(config.nx), Nvx=Nvy=$(config.nv), " *
                "dt=$(config.dt), T=$(config.final_time)")
        println("velocity box=[-$STRONG_LANDAU_VMAX,$STRONG_LANDAU_VMAX]^2; " *
                "discrete neutralizing background=$background")
        println("electric energy is 1/2 integral (Ex^2 + Ey^2) dx dy")
        println("CSV written to $(abspath(config.output))")
    end
    final = diagnostics(solver)
    MPI.Finalize()
    final
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_strong_landau()
end
