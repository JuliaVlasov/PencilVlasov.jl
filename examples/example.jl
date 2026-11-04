using PencilVlasov
using MPI
include("energy_plot.jl")

MPI.Init()
comm = MPI.COMM_WORLD
mesh = Mesh(24, 20, 40, 36; vx=(-7, 7), vy=(-7, 7))
solver = Vlasov(mesh; comm=comm)

f0(x, y, vx, vy) =
    (1 + 0.01cos(x / 2) * cos(y / 2)) * exp(-(vx^2 + vy^2) / 2) / (2π)

# Explicit normalization removes the tiny velocity-quadrature neutrality error.
initialize!(solver, f0; normalize=true)
initial = diagnostics(solver)
rank = MPI.Comm_rank(comm)
times = Float64[]
electric_energies = Float64[]
nsteps = 100
dt = 0.05
if rank == 0
    println("time,mass,kinetic_energy,electric_energy,total_energy,velocity_boundary_ratio")
end
for step in 0:nsteps
    step == 0 || step!(solver, dt)
    d = diagnostics(solver)
    if rank == 0
        push!(times, d.time)
        push!(electric_energies, d.electric_energy)
        println(join((d.time, d.mass, d.kinetic_energy, d.electric_energy,
                      d.total_energy, d.velocity_boundary_ratio), ','))
        if d.velocity_boundary_ratio > 1e-6
            @warn "Velocity tails are reaching the periodic boundary; enlarge the velocity domain."
        end
    end
end
final = diagnostics(solver)
if rank == 0
    prefix = joinpath(@__DIR__, "landau_damping")
    csv_path = prefix * "_electric_energy.csv"
    svg_path = prefix * "_electric_energy.svg"
    open(csv_path, "w") do io
        println(io, "time,electric_energy")
        for (t, energy) in zip(times, electric_energies)
            println(io, "$t,$energy")
        end
    end
    write_electric_energy_plot(svg_path, times, electric_energies)
    println("Electric-energy history: $csv_path")
    println("Electric-energy plot: $svg_path")
    println("Relative mass drift: ", (final.mass - initial.mass) / initial.mass)
    println("Relative energy drift: ",
            (final.total_energy - initial.total_energy) / initial.total_energy)
end
MPI.Finalize()
