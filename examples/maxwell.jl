using PencilVlasov
using MPI

MPI.Init()

mesh = Mesh3V(12, 10, 16, 16, 16; vx=(-6, 6), vy=(-6, 6), vz=(-6, 6))
solver = VlasovMaxwell(mesh; c=1)
f0(x, y, vx, vy, vz) =
    (1 + 0.01cos(x / 2) * cos(y / 2)) *
    exp(-(vx^2 + vy^2 + vz^2) / 2) / (2π)^(3 / 2)
initialize!(solver, f0; normalize=true)
advance!(solver, 0.002, 10)
result = diagnostics(solver)
MPI.Comm_rank(MPI.COMM_WORLD) == 0 && println(result)

MPI.Finalize()
