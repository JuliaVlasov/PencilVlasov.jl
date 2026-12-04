using PencilVlasov
using MPI
using Plots
using DispersionRelations

MPI.Init()
comm = MPI.COMM_WORLD
mesh = Mesh(32, 32, 64, 64; vx=(-7, 7), vy=(-7, 7))
solver = Vlasov(mesh; comm=comm)

f0(x, y, vx, vy) =
    (1 + 0.01cos(x / 2) * cos(y / 2)) * exp(-(vx^2 + vy^2) / 2) / (2π)

# Explicit normalization removes the tiny velocity-quadrature neutrality error.
initialize!(solver, f0; normalize=true)
initial = diagnostics(solver)
rank = MPI.Comm_rank(comm)
times = Float64[]
electric_energies = Float64[]
nsteps = 1000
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
    println("Relative mass drift: ", (final.mass - initial.mass) / initial.mass)
    println("Relative energy drift: ",
            (final.total_energy - initial.total_energy) / initial.total_energy)
    plot(times, electric_energies; label = "|E|²", yaxis = :log)
    line, ω, = fit_complex_frequency(times, electric_energies)
    plot!(times, line, yaxis = :log, label = "$(imag(ω/2))")
    title!("α = 0.01, k = 0.5")
    png("results_vlasov_poisson")
end

MPI.Finalize()
