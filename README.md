# PencilVlasov.jl

A Fourier-spectral, MPI-parallel Vlasov-Poisson **2D2V** solver using
[PencilArrays.jl](https://github.com/jipolanco/PencilArrays.jl) for phase-space
redistribution and [PencilFFTs.jl](https://github.com/jipolanco/PencilFFTs.jl)
for the distributed 2D field solve.

The electron sign convention is

```text
df/dt + vx df/dx + vy df/dy - Ex df/dvx - Ey df/dvy = 0
-laplacian(phi) = background_density - n
E = -gradient(phi),    n = integral f dvx dvy
```

The distribution always lives on a **4D `(x,y,vx,vy)` grid**. There is no full
4D Fourier transform: each transport step transforms just its two advected
axes, holding the other two in physical space. Spatial shifts multiply by
`exp(-im*dt*(kx*vx + ky*vy))`; velocity shifts multiply by
`exp(+im*dt*(eta_x*Ex + eta_y*Ey))`.

## Run

Initialize MPI explicitly; the package does not own MPI's lifecycle.

```julia
using PencilVlasov, MPI
MPI.Init()

mesh = Mesh(24, 20, 40, 36; x=(0, 4pi), y=(0, 4pi),
            vx=(-7, 7), vy=(-7, 7))
s = Vlasov(mesh; comm=MPI.COMM_WORLD)
f0(x, y, vx, vy) = (1 + 0.01cos(x/2)*cos(y/2)) *
                    exp(-(vx^2 + vy^2)/2) / (2pi)
initialize!(s, f0; normalize=true)
advance!(s, 0.05, 20)
d = diagnostics(s)  # collective; refreshes fields at the final time
MPI.Comm_rank(MPI.COMM_WORLD) == 0 && println(d)

MPI.Finalize()
```

`normalize=true` explicitly rescales the initial total mass to the uniform
background. Without it, the discretely integrated initial condition must
already be neutral. `background_density` (default `1`) and the relative
`neutrality_tol` (default `1e-10`) are configurable on `Vlasov` and
`PoissonSolver`; a non-neutral Poisson solve throws an error. The residual
roundoff-sized mean charge is removed by setting the Fourier zero mode to zero.

Restore dependencies and run the small Landau-damping example:

The checked-in lockfile targets Julia **1.8.2**; the serial and MPI tests were
validated with that runtime and its pinned PencilArrays 0.17.9 / PencilFFTs
0.14.2 APIs. On substantially newer Julia runtimes, the old transitive
dependencies may require `Pkg.update()` within the existing compatibility
bounds before they can load.

```sh
julia --startup-file=no --project -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project examples/example.jl
```

The example samples electric energy after every `dt=0.05` step through `t=5`.
It prints each sample as CSV and, on rank 0 only, writes
`examples/landau_damping_electric_energy.csv` and the dependency-free SVG plot
`examples/landau_damping_electric_energy.svg`. The SVG uses a logarithmic
vertical axis and plots the domain-integrated electrostatic energy
`1/2 integral (Ex^2 + Ey^2) dx dy`. Open the SVG in a browser or image viewer;
the CSV can also be plotted with any preferred tool. Only rank 0 writes these
files; every MPI rank still participates in each collective diagnostic.

For MPI, use the launcher belonging to MPI.jl's configured MPI library:

```sh
julia --startup-file=no --project -e \
  'using MPI; run(`$(mpiexec()) -n 4 $(Base.julia_cmd()) --threads=1 --startup-file=no --project examples/example.jl`)'
```

All initialization, stepping, density/field solves and diagnostics must be
called on **every rank**, in the same order, with the same mesh and time steps.
Print or write rank-local output only after collective operations return.

## Numerical method and layout

Each Strang step performs:

1. Spatial transport for `dt/2`.
2. Redistribution to velocity-complete pencils, density integration, and Poisson.
3. Velocity transport for `dt` with this intermediate field (density is
   invariant during velocity transport).
4. Redistribution back and spatial transport for `dt/2`.

`s.fn` is the canonical, physical distribution on return. `s.ft` and fields
are workspaces and may describe the intermediate state until refreshed;
`diagnostics(s)` refreshes density and fields without modifying `fn`.

The implementation uses a **one-dimensional MPI slab topology** shared by
both phase-space pencils and the field plan:

| Workspace | Global logical axes | Distributed axis | Complete transform axes |
|---|---|---|---|
| `s.fn` | `(x,y,vx,vy)` | `vy` | `x,y` |
| `s.ft` | `(x,y,vx,vy)` | `y` | `vx,vy` |
| `s.poisson.density`, `ex`, `ey` | `(x,y)` | `y` | PencilFFTs handles redistribution |

This deliberate initial layout supports **up to `min(nx, ny, nvy)` ranks**,
including uneven rectangular partitions. The `nx` bound comes from the
Poisson FFT's output slab. It avoids an incompatible assumption that a 2D
process grid over phase space can directly serve a 2D PencilFFTs transform
(which accepts only one decomposed axis). No distribution or 2D field is
gathered or replicated. Spatial and velocity FFTW plans and PencilArrays
transposition workspaces are reused; the field plan uses the same topology
and verifies that its input ranges match the spatial cells of `ft`.
Transport remains a batched local FFT, not a local replacement for MPI
redistribution.

The arrays use complex storage for reusable in-place FFTs but contain real
physical data outside transforms. `parent(s.fn)` accesses local storage;
`global_view(s.fn)` from PencilArrays exposes local data indexed by global
coordinates. Both phase-space pencils retain `(x,y,vx,vy)` logical order:
`transposexv!` and `transposevx!` redistribute, not reorder those axes.
`compute_charge!` retains its historical name but computes particle **density**,
not the Poisson right-hand side `background_density - n`.

## Resolution and conventions

All four uniform grids are periodic and exclude the upper endpoint.
Truncated velocity grids therefore require negligible boundary tails; periodic
velocity transport is not an absorbing or outflow boundary condition.
`diagnostics` reports mass, kinetic/electric/total energy, momentum, minimum
distribution value, and `velocity_boundary_ratio`. The latter samples the
first and last velocity planes relative to the distribution peak; it is a
warning indicator, not a rigorous tail-error estimate. Enlarge the domain
and refine velocity resolution independently when checking physical results.
Spectral transport does not enforce positivity.

Wave numbers include the physical `2pi/domain_length` factor. For **even**
grids, the unpaired Nyquist wave number is set to zero for transport and
field derivatives. That mode is frozen in its own transport direction;
this makes each shift real-preserving and reversible rather than discarding
an imaginary Nyquist component after interpolation. Poisson denominators
still use the true wave-number squares; only the origin is a zero
denominator. Resolve the solution well below Nyquist (or use odd grids).

Strang splitting is second-order in time for resolved smooth data; energy is
not conserved exactly. Mass is conserved to floating-point accuracy.
Spatial/velocity resolution, velocity truncation, and time-step convergence
must all be checked.

## Tests

The same suite runs on one, two, or four ranks:

```sh
julia --startup-file=no --project test/runtests.jl
julia --startup-file=no --project -e \
  'using MPI; run(`$(mpiexec()) -n 4 $(Base.julia_cmd()) --threads=1 --startup-file=no --project test/runtests.jl`)'
```

It checks analytic Poisson modes (including coordinate-axis modes),
neutrality/zero-mode handling, analytic spatial and velocity translations,
real-preserving Nyquist behavior, uneven redistribution and FFT round trips,
homogeneous equilibrium, mass/energy diagnostics, one-rank versus distributed
nonlinear evolution, and fixed-final-time second-order refinement.
