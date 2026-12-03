using PencilVlasov
using MPI

const TWO_STREAM_K = 0.2
const TWO_STREAM_ALPHA = 1e-3
const TWO_STREAM_V0 = 2.4
const TWO_STREAM_LENGTH = 2π / TWO_STREAM_K
const TWO_STREAM_VMAX = 10.0

# The paper orders the velocity coordinates as (u,v,w), with streams in v.
function two_stream_initial(x, y, z, u, v, w)
    velocity = (exp(-(v - TWO_STREAM_V0)^2 / 2) +
                exp(-(v + TWO_STREAM_V0)^2 / 2)) *
               exp(-(u^2 + w^2) / 2) / (2 * (2π)^(3 / 2))
    velocity * (1 + TWO_STREAM_ALPHA *
                (cos(TWO_STREAM_K * x) + cos(TWO_STREAM_K * y) +
                 cos(TWO_STREAM_K * z)))
end

function two_stream_background(mesh::Mesh3D3V)
    vgrid = mesh.axes[4:6]
    sum(two_stream_initial(0, 0, 0, u, v, w) for u in vgrid[1],
        v in vgrid[2], w in vgrid[3]) *
        prod(mesh.spacing[4:6]) / (1 + 3TWO_STREAM_ALPHA)
end

function two_stream_options(args)
    options = Dict("--nx" => "8", "--nv" => "16", "--dt" => "0.0625",
                   "--final-time" => "50", "--output" => "two_stream_3d3v.csv")
    iseven(length(args)) || throw(ArgumentError("options require values"))
    for i in 1:2:length(args)
        haskey(options, args[i]) || throw(ArgumentError("unknown option: $(args[i])"))
        options[args[i]] = args[i + 1]
    end
    nx, nv = parse.(Int, (options["--nx"], options["--nv"]))
    dt, final_time = parse.(Float64, (options["--dt"], options["--final-time"]))
    nx >= 3 && nv >= 3 || throw(ArgumentError("nx and nv must be at least 3"))
    isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be finite and positive"))
    isfinite(final_time) && final_time > 0 ||
        throw(ArgumentError("final time must be finite and positive"))
    nsteps = round(Int, final_time / dt)
    nsteps >= 1 && isapprox(nsteps * dt, final_time; rtol=8eps(), atol=8eps()) ||
        throw(ArgumentError("final time must be a positive integer multiple of dt"))
    (; nx, nv, dt, final_time, nsteps, output=options["--output"])
end

function run_two_stream(args=ARGS; comm=MPI.COMM_WORLD)
    options = two_stream_options(args)
    owns_mpi = !MPI.Initialized()
    owns_mpi && MPI.Init()
    L, vmax = TWO_STREAM_LENGTH, TWO_STREAM_VMAX
    mesh = Mesh3D3V((options.nx, options.nx, options.nx,
                     options.nv, options.nv, options.nv);
                    bounds=((0, L), (0, L), (0, L),
                            (-vmax, vmax), (-vmax, vmax), (-vmax, vmax)))
    background = two_stream_background(mesh)
    solver = Vlasov3D3V(mesh; comm, background_density=background)
    initialize!(solver, two_stream_initial)
    rank = MPI.Comm_rank(comm)
    rows = rank == 0 ? Vector{NTuple{6,Float64}}() : nothing
    for step in 0:options.nsteps
        step > 0 && step!(solver, options.dt)
        d = diagnostics(solver)
        if rank == 0
            push!(rows, (d.time, d.electric_energy, d.mass, d.total_energy,
                         d.minimum_f, d.velocity_boundary_ratio))
            if step % max(1, options.nsteps ÷ 20) == 0
                @info("3D two-stream instability", step=step, time=d.time,
                      electric_energy=d.electric_energy,
                      velocity_boundary_ratio=d.velocity_boundary_ratio)
            end
        end
    end
    if rank == 0
        open(options.output, "w") do io
            println(io, "time,electric_energy,mass,total_energy,minimum_f,velocity_boundary_ratio")
            for row in rows
                println(io, join(row, ','))
            end
        end
        println("3D3V two-stream: cubic semi-Lagrangian, not NuFI; L=$L")
        println("nx=$(options.nx), nv=$(options.nv), dt=$(options.dt), T=$(options.final_time)")
        println("discrete neutralizing background=$background; CSV: $(abspath(options.output))")
    end
    owns_mpi && MPI.Finalize()
    nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_two_stream()
end
