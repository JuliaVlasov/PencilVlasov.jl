using PencilVlasov
using MPI

MPI.Init()
comm = MPI.COMM_WORLD
mesh = Mesh(24, 20, 40, 36; vx=(-7, 7), vy=(-7, 7))
solver = Vlasov(mesh; comm=comm)

f0(x, y, vx, vy) =
    (1 + 0.01cos(x / 2) * cos(y / 2)) * exp(-(vx^2 + vy^2) / 2) / (2π)

# Explicit normalization removes the tiny velocity-quadrature neutrality error.
initialize!(solver, f0; normalize=true)
initial = diagnostics(solver)
if MPI.Comm_rank(comm) == 0
    println("time,mass,kinetic_energy,electric_energy,total_energy,velocity_boundary_ratio")
end
for output in 0:10
    output == 0 || advance!(solver, 0.05, 10)
    d = diagnostics(solver)
    if MPI.Comm_rank(comm) == 0
        println(join((d.time, d.mass, d.kinetic_energy, d.electric_energy,
                      d.total_energy, d.velocity_boundary_ratio), ','))
        if d.velocity_boundary_ratio > 1e-6
            @warn "Velocity tails are reaching the periodic boundary; enlarge the velocity domain."
        end
    end
end
final = diagnostics(solver)
if MPI.Comm_rank(comm) == 0
    println("Relative mass drift: ", (final.mass - initial.mass) / initial.mass)
    println("Relative energy drift: ",
            (final.total_energy - initial.total_energy) / initial.total_energy)
end
MPI.Finalize()
