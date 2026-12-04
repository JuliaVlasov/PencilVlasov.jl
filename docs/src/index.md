# PencilVlasov.jl

A distributed 2D2V Vlasov-Poisson and full-field 2D3V Vlasov-Maxwell package.
The Maxwell solver uses PSTD fields and cubic-spline semi-Lagrangian velocity
transport. See the
[README](https://github.com/JuliaVlasov/PencilVlasov.jl#readme) for the numerical
method, MPI launch commands, slab decomposition limits, and resolution guidance.

```julia
using PencilVlasov, MPI
MPI.Init()
mesh = Mesh(24, 20, 40, 36; vx=(-7, 7), vy=(-7, 7))
s = Vlasov(mesh)
initialize!(s, (x, y, v, w) ->
    (1 + 0.01cos(x/2)*cos(y/2))*exp(-(v*v+w*w)/2)/(2pi);
    normalize=true)
advance!(s, 0.05, 20)
d = diagnostics(s)  # call collectively, including on ranks not printing
MPI.Comm_rank(MPI.COMM_WORLD) == 0 && println(d)
MPI.Finalize()
```

The canonical physical distribution is `s.fn`, indexed in `(x,y,vx,vy)` order.
The MPI rank count must not exceed `min(nx, ny, nvy)`. All velocity and spatial
boundaries are periodic; make velocity tails negligible. The field solver
rejects non-neutral data. `normalize=true` explicitly normalizes initial mass.

## API

```@autodocs
Modules = [PencilVlasov]
```
