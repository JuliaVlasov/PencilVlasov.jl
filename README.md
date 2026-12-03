# PencilVlasov.jl

**Disclaimer:** This work was developed with AI assistance as an experiment to
assess the feasibility of translating an existing Fortran code into Julia and
implementing previously published numerical methods. It does not claim new
numerical methods. The code has been checked and reviewed, but issues may remain.
Please report any bugs or unexpected results through
[GitHub issues](https://github.com/JuliaVlasov/PencilVlasov.jl/issues).

MPI-parallel electrostatic **2D2V Vlasov-Poisson** and electromagnetic
**2D3V Vlasov-Maxwell** solvers using
[PencilArrays.jl](https://github.com/jipolanco/PencilArrays.jl) for phase-space
redistribution and [PencilFFTs.jl](https://github.com/jipolanco/PencilFFTs.jl)
for the distributed 2D field solve.

PencilVlasov.jl is a Julia version of the original Fortran
[bsl_vm_2d2v_cart_spectral](https://github.com/selalib/bsl_vm_2d2v_cart_spectral)
repository, which uses the [Selalib library](https://github.com/selalib/selalib).
That Fortran code was used for the paper:

> N. Crouseilles, P. Navaro, E. Sonnendrücker, “Charge conserving grid based
> methods for the Vlasov-Maxwell equations,” *Comptes Rendus de Mécanique*
> (Theoretical and Numerical Approaches for Vlasov-Maxwell Equations), **342**,
> 636–646 (2014).

The full-field 2D3V solver in this package is an extension, not a reproduction
of the paper's charge-conserving scheme; its discrete Gauss law is not
guaranteed to remain exact.

The electron sign convention is

```text
df/dt + vx df/dx + vy df/dy - Ex df/dvx - Ey df/dvy = 0
-laplacian(phi) = background_density - n
E = -gradient(phi),    n = integral f dvx dvy
```

The electrostatic distribution lives on a **4D `(x,y,vx,vy)` grid**. There is
no full 4D Fourier transform: the spectral method transforms only its two
advected axes, holding the other two in physical space. By default, spatial shifts multiply by
`exp(-im*dt*(kx*vx + ky*vy))`; velocity shifts multiply by
`exp(+im*dt*(eta_x*Ex + eta_y*Ey))`.

The separate `VlasovMaxwell` solver uses a **5D `(x,y,vx,vy,vz)` grid** and
evolves all six components of `E` and `B`. Its PSTD field solver is documented
below; the supplied Fortran reference (`vm4d_spectral_charge.F90` and
`sll_vlasov4d_spectral.F90`) instead couples 2D2V kinematics to TE-polarized
`(Ex,Ey,Bz)` fields. The new solver is a genuine 2D3V extension, not a direct
translation of that reduced field model.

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

The package now requires Julia **1.10 or newer** because the selectable
FastInterpolations-based transport method depends on that runtime. PencilArrays
and PencilFFTs remain within their existing compatibility bounds.

```sh
julia --startup-file=no --project -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project examples/example.jl
```

The example samples electric energy after every `dt=0.05` step through `t=5`.
It prints each sample as CSV and, on rank 0 only, writes
`examples/landau_damping_electric_energy.csv` with columns `time` and
`electric_energy`; the latter is the domain-integrated electrostatic energy
`1/2 integral (Ex^2 + Ey^2) dx dy`. Only rank 0 writes the CSV; every MPI rank
still participates in each collective diagnostic.

For MPI, use the launcher belonging to MPI.jl's configured MPI library:

```sh
julia --startup-file=no --project -e \
  'using MPI; run(`$(mpiexec()) -n 4 $(Base.julia_cmd()) --threads=1 --startup-file=no --project examples/example.jl`)'
```

All initialization, stepping, density/field solves and diagnostics must be
called on **every rank**, in the same order, with the same mesh and time steps.
Print or write rank-local output only after collective operations return.

### Strong Landau damping 2D2V benchmark

Run `julia --startup-file=no --project examples/strong_landau_2d2v.jl` to use
the benchmark setup from Section 4.3 of Kirchhart and Wilhelm,
["The Numerical Flow Iteration for the Vlasov-Poisson equation"](https://arxiv.org/abs/2301.05581).
The initial condition is
`f0 = exp(-(vx^2 + vy^2)/2) * (1 + 0.5*(cos(x/2) + cos(y/2))) / (2pi)`,
on periodic `[0,4pi)^2` in space and `[-10,10]^2` in velocity. The default mesh
is `32x32x128x128`, the lowest resolution in the paper's electric-energy
comparison; paper resolutions are `(Nx,Nv) = (32,128), (64,256), (128,512)`.
The timestep is `1/16` and the run ends at `t=50`. For its relative-error
figure, the paper uses a reference with `(Nx,Nv)=(256,1024)` and `dt=1/32`.
The script writes the paper's plotted observable,
`1/2 integral (Ex^2 + Ey^2) dx dy`, to a CSV at
every step, along with mass, total energy, and a velocity-boundary-tail
indicator. Change resolution, duration, output path, or timestep with
`--nx`, `--nv`, `--final-time`, `--output`, and `--dt`; for example, use
`--nx 8 --nv 16 --final-time 1` for a quick smoke test. Only rank 0 writes the
CSV, while all ranks participate in the computation and diagnostics.

For two MPI ranks:

```sh
julia --startup-file=no --project -e 'using MPI; run(`$(mpiexec()) -n 2 $(Base.julia_cmd()) --threads=1 --startup-file=no --project examples/strong_landau_2d2v.jl --nx 8 --nv 16 --final-time 1 --output /tmp/strong_landau_2d2v.csv`)'
```

### Three-dimensional two-stream benchmark

`examples/two_stream_3d3v.jl` implements the Section 4.4 setup of
[Kirchhart and Wilhelm](https://arxiv.org/abs/2301.05581), using the 6D
distribution `f(x,y,z,u,v,w)`. The streams are in the **second** velocity
coordinate `v` as printed in the paper:

```text
f0 = (exp(-(v-2.4)^2/2) + exp(-(v+2.4)^2/2))
     * exp(-(u^2+w^2)/2) / (2*(2pi)^(3/2))
     * (1 + 0.001*(cos(0.2x) + cos(0.2y) + cos(0.2z)))
```

The periodic spatial domain is `[0,10π)^3`, with velocity axes `[-10,10)`.
The neutralizing background is the discrete velocity integral of the stated
initial condition, with no rescaling of `f`.

Defaults are the paper's lowest mesh, `8^3 x 16^3`, `dt=1/16`, and `T=50`.
Use `--nx 16 --nv 32` or `--nx 32 --nv 64` for the other paper resolutions;
`--final-time`, `--dt`, and `--output` are also configurable. Rank 0 writes
the field energy `1/2 integral |E|^2 dx dy` at every step, alongside mass,
total energy, minimum distribution, and a velocity-tail indicator.

```sh
julia --startup-file=no --project examples/two_stream_3d3v.jl --nx 4 --nv 8 --final-time 0.125 --output /tmp/two_stream.csv
julia --startup-file=no --project -e 'using MPI; run(`$(mpiexec()) -n 2 $(Base.julia_cmd()) --threads=1 --startup-file=no --project examples/two_stream_3d3v.jl --nx 4 --nv 8 --final-time 0.125 --output /tmp/two_stream_mpi.csv`)'
```

The solver uses periodic FastInterpolations cubic-spline transport, Strang
splitting, and a distributed PencilFFTs 3D Poisson solve; **it is not NuFI**.
The 6D distribution is redistributed by PencilArrays between a `vz`-distributed
spatial-transport slab and a `z`-distributed velocity-transport slab. Fields
are distributed in `z`; neither the distribution nor the full field is gathered.
The slab topology supports at most `min(nx,ny,nz,nvz)` ranks. It keeps two
real-valued 6D arrays: the paper's largest `32^3 x 64^3` grid needs at least
137.4 GB (128 GiB) for those arrays alone, before communication and field
workspaces. Runtime and memory are substantial even at lower resolutions.
This full-grid method does not share NuFI's positivity or conservation
guarantees; cubic interpolation may become negative and finite periodic
velocity wrapping requires monitoring boundary tails. Initial velocity
quadrature can have significant error on coarse meshes.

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

## 2D2V resolution and conventions

All four 2D2V uniform grids are periodic and exclude the upper endpoint.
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

## 2D3V Vlasov-Maxwell

`Mesh3V` and `VlasovMaxwell` provide a separate electromagnetic model, leaving
the 2D2V Poisson solver and its API intact. It uses spectral spatial
translation, cubic semi-Lagrangian translation along velocity axes, and a
symmetric composition of the three velocity kicks for the electron Lorentz
force. A two-dimensional PSTD discretization advances the complete field
triples:

```julia
mesh = Mesh3V(12, 10, 16, 16, 16; vx=(-6, 6), vy=(-6, 6), vz=(-6, 6))
vm = VlasovMaxwell(mesh; c=1)
f0(x, y, vx, vy, vz) =
    (1 + 0.01cos(x / 2) * cos(y / 2)) *
    exp(-(vx^2 + vy^2 + vz^2) / 2) / (2π)^(3 / 2)
initialize!(vm, f0; normalize=true)
advance!(vm, 0.002, 10; velocity_method=:semi_lagrangian_2d)
d = diagnostics(vm)  # collective; includes the Gauss-law residual
```

The standalone sample is `julia --startup-file=no --project examples/maxwell.jl`.

### VALIS-style spectral flux-current example

Run `julia --startup-file=no --project examples/valis_style.jl` for a
**non-relativistic TE analogue**, carrying a passive `vz` profile in the existing
5D solver with only `Ex`, `Ey`, and `Bz` active. It follows the user's corrected
VALIS steps and the timing in the original Fortran
`vm4d_spectral_charge.F90`: spectral `x/2, y/2`, coupled 2D cubic velocity
transport for `dt`, then spectral `y/2, x/2`.
The transport rates are `dx/dt=vx`, `dy/dt=vy`, `dvx/dt=-Ex-vy*Bz`,
and `dvy/dt=-Ey+vx*Bz`; `vz` is unchanged. The existing kinetic-energy
diagnostic includes the passive `vz` contribution.
Initialization computes charge and solves Poisson for `E^0`, then initializes
`B^(-1/2)` by a backward half-step of Faraday's law from `B^0`. Each step
recomputes ordinary particle currents from `f^n`, advances Faraday from
`B^(n-1/2)` to `B^(n+1/2)`, and uses their average `B^n` for a half-step
Ampere predictor to `E^(n+1/2)`. Velocity transport uses that predicted E and
the staggered `B^(n+1/2)`, as in the Fortran. The two flux currents along each
spatial direction are averaged, E is restored to `E^n`, and a full-step
Ampere corrector uses the averaged currents and `B^(n+1/2)`.
These choices are explicit in `vm4d_spectral_charge.F90:67-87, 131-150`;
`sll_vlasov4d_spectral_charge.F90:300-312` selects the fields for velocity
transport. Field and rotation signs follow this package's documented electron
convention, rather than copying the opposite Fortran rotation sign.
Fields use staggered PSTD Faraday/Ampere updates, not the general solver's RK4
composition; choose a wave-CFL-sized timestep (`c*max|k|*dt < 2` for vacuum).

For each spectral spatial stage of duration `tau`, the particle flux multiplier
is `(1-exp(-im*k*v*tau))/(im*k*tau)`, with analytic zero-mode limit `v`.
It enforces spectral continuity without the extra `ik` in the original comment.
The electron charge current is minus the stored particle flux. Spatial shifts
and fields share the real-preserving, frozen even-grid Nyquist convention.
After velocity transport, this example **adds local density rescaling**
`f *= n_before/n_after` in each spatial cell. This correction is not in the
Fortran: it removes interpolation-induced density changes so Gauss's law
remains at roundoff, given initially compatible charge, without repeated
Poisson projection. Vacuum cells are set
to zero; nonvacuum cells with unresolved/nonpositive final density are rejected
collectively rather than divided by a tiny number. It does not make cubic
interpolation positivity- or energy-preserving.

The inspiration is N. J. Sircombe and T. D. Arber,
["VALIS: A split-conservative scheme for the relativistic 2D Vlasov-Maxwell
system"](https://doi.org/10.1016/j.jcp.2009.03.029), *Journal of Computational
Physics* **228**, 4773-4788 (2009). This example is **not VALIS**: it does not
reproduce relativistic momenta/velocities or conservative PPM transport.
Periodic velocity tails and interpolation errors must still be monitored.
`Bz` is stored at a half-time: the standard energy diagnostic combines this
staggered B with integer-time E and f, not a time-centered conserved energy.
All ranks participate in stepping and diagnostics; only rank 0 prints results.
For two ranks:

```sh
julia --startup-file=no --project -e 'using MPI; run(`$(mpiexec()) -n 2 $(Base.julia_cmd()) --threads=1 --startup-file=no --project examples/valis_style.jl`)'
```

#### Three-shear rotation without density rescaling

Select `velocity_advection!(vm, dt; method=:semi_lagrangian_shear)`, or pass
`velocity_method=:semi_lagrangian_shear` to `step!`/`advance!`. Electric half
kicks surround three periodic 1D cubic-spline pullbacks in `vy, vx, vy`.
For `theta=Bz*dt`, their departure-point coefficients are
`-tan(theta/2), sin(theta), -tan(theta/2)` respectively, giving the electron
backward rotation `R(-theta)`. This is an exact rotation factorization before
interpolation, not the small-angle directional Lorentz split.
Full turns are reduced modulo `2pi`; remaining rotations are subdivided into
angles no larger than `pi/2`, avoiding the tangent singularity at odd `pi`.
Negative/zero fields and timesteps use the same formula.

Each periodic uniform-grid cubic translation preserves its discrete line sum
to roundoff, so this method preserves each spatial cell's velocity sum
**without rescaling**. It still introduces interpolation error and is not
positivity- or energy-preserving. Wrapping intermediate shears on a finite
velocity torus is not globally identical to rotation on the plane: negligible
tails throughout the intermediate shear stages are necessary. The `Bx`, `By`,
and `Ez` residual terms retain the same symmetric 1D kick splitting used by
the 2D interpolation method, with second-order splitting error for combined
fields.

The VALIS-style example keeps corrected 2D interpolation as its default.
Run its uncorrected three-shear alternative with:

```sh
julia --startup-file=no --project examples/valis_style.jl semi_lagrangian_shear
```

In code, use
`valis_style_step!(solver, dt, workspace; velocity_method=:semi_lagrangian_shear)`.
That branch skips both density measurement for correction and the correction
itself; no normalization or extra Poisson projection is performed.
On one and two ranks, the 100-step magnetic test has a maximum Gauss residual
of `2.01e-14` without correction; the standalone 100-step sample accumulates
`1.08e-13`. Per-cell velocity sums in the rotation tests agree to approximately
`1.01e-14` relative error. These are accumulated floating-point errors, not an
exact-arithmetic or positivity guarantee.

### Classic moment-current scheme example

Run `julia --startup-file=no --project examples/classic_scheme.jl` for the
non-relativistic TE **classic** scheme from the `VA_CLASSIC` branch of
`vm4d_spectral_charge.F90:152-177`. It shares the VALIS-style example's
Poisson initialization, backward half-step initialization of B, staggered
Faraday update, and half-step Ampere predictor. It saves the ordinary moment
current `J^n`, then applies spectral `x/2, y/2`, full-step 2D cubic velocity
advection with `E^(n+1/2), B^(n+1/2)`, and spectral `y/2, x/2`.
After transport, it recomputes the ordinary moment current `J^(n+1)`, restores
`E^n`, and performs the full-step Ampere corrector with
`0.5*(J^n + J^(n+1))` and `B^(n+1/2)`. The spatial flux-current calculations
shown in the original loop are omitted here because the classic corrector
does not use them. **No density rescaling or repeated Poisson projection is
applied**: exact charge conservation is not expected.

The script runs the classic and VALIS-style examples on the same initial
distribution (`12x10x16x16x8`, `dt=0.002`, 100 steps), printing their Gauss
residuals every ten steps on rank 0. On one and two MPI ranks the maximum
residuals were **3.71e-11 for classic** versus **4.06e-15 for VALIS-style**.
The comparison reflects both the different currents and the added velocity
density correction in VALIS-style, not the current choice alone.
Both examples use non-relativistic velocities with passive `vz`, not the
paper's relativistic momenta or PPM transport; the same CFL, periodic-tail,
and staggered-energy caveats apply. To run on two ranks:

```sh
julia --startup-file=no --project -e 'using MPI; run(`$(mpiexec()) -n 2 $(Base.julia_cmd()) --threads=1 --startup-file=no --project examples/classic_scheme.jl`)'
```

The 5D distribution is never transformed as a whole. Its canonical pencil is
distributed in `vz` and keeps complete `(x,y)` planes for spatial advection;
the staging pencil is distributed in `y` and keeps complete `(vx,vy,vz)`
velocity volumes for moments and velocity transport. The six fields and
moments use the same spatial slabs, and PencilFFTs handles the distributed
2D transforms. This slab topology supports at most `min(nx, ny, nvz)` ranks.

In normalized units, `q/m=-1`, permittivity is one, `mu=1/c^2`, and a uniform
immobile positive background supplies the neutralizing charge. The stored
`J` components are the particle momentum moments `integral(v*f) dv`; Ampere's
equation uses their positive sign because the electron charge current is `-J`.
The Vlasov acceleration is `-(E + v cross B)`. Maxwell's equations are
advanced by classical RK4 in Fourier space, with the current frozen at the
midpoint of the symmetric Vlasov split. The explicit field update requires a
wave-CFL-sized timestep (for vacuum modes, `c*|k|*dt <= 2sqrt(2)` is the RK4
stability bound on the imaginary axis).

In this convention, `div(E) = background_density - n`,
`dE/dt = c^2 curl(B) + integral(v*f) dv`, and `dB/dt = -curl(E)`.

The mesh is periodic in space and all three velocity coordinates. Velocity
domains must contain negligible boundary tails. This initial coupled solver
does **not** use the charge-conserving flux-current scheme from the Fortran
reference: semi-Lagrangian velocity interpolation and midpoint moment coupling
do not exactly preserve the discrete continuity equation. Gauss's law is
projected at initialization, then its residual is reported by diagnostics but
is not guaranteed to remain zero. `B` is initialized to zero unless a uniform
triple is supplied with `magnetic=(Bx,By,Bz)`. All ranks must call initialization,
stepping, and diagnostics collectively in matching order.

For magnetic rotation in the `(vx,vy)` plane, select
`velocity_advection!(vm, dt; method=:semi_lagrangian_2d)`. It traces the frozen
`(Ex,Ey,Bz)` characteristic with a symmetric half-electric-kick / exact-rotation /
half-electric-kick map, second-order in time for combined fields, and evaluates
a genuine periodic 2D cubic spline in `(vx,vy)` for each spatial point and `vz`
slice. The rotation direction and electric kicks follow the documented electron
convention `dv/dt = -(E + v cross B)`; the original Fortran 2D2V formula uses
the opposite rotation sign. The `Bx`, `By`, and `Ez` terms remain in a symmetric
composition of 1D velocity kicks; the default `:semi_lagrangian` method remains
the original fully split update. The 2D interpolation is rank-local after the
existing velocity-layout redistribution, but cubic interpolation is not exactly
mass-preserving and periodic velocity boundaries still represent a truncated,
wrapped domain.
`step!` and `advance!` accept the same choice through the `velocity_method`
keyword.

## Transport methods

Both `spatial_advection!` and `velocity_advection!` accept
`method=:spectral` (the default) or `method=:semi_lagrangian`. The latter
performs dimension-by-dimension periodic cubic-spline interpolation through
FastInterpolations.jl, using the same backward characteristics and endpoint-
excluding uniform grids as the spectral method:

```julia
spatial_advection!(s, 0.05; method=:semi_lagrangian)
transposexv!(s)
velocity_advection!(s, 0.05; method=:semi_lagrangian)
transposevx!(s)
```

The semi-Lagrangian interpolator requires at least three points on each
advected axis. It is periodic in all four dimensions, including truncated
velocity dimensions; it is not positivity-preserving and may have small
interpolation errors. `step!` continues to use the spectral default.

## Tests

The same suite runs on one, two, or four ranks:

```sh
julia --startup-file=no --project test/runtests.jl
julia --startup-file=no --project -e \
  'using MPI; run(`$(mpiexec()) -n 4 $(Base.julia_cmd()) --threads=1 --startup-file=no --project test/runtests.jl`)'
```

It checks analytic Poisson modes (including coordinate-axis modes),
neutrality/zero-mode handling, analytic spatial and velocity translations,
semi-Lagrangian cubic translations and default method selection,
real-preserving Nyquist behavior, uneven redistribution and FFT round trips,
homogeneous equilibrium, mass/energy diagnostics, one-rank versus distributed
nonlinear evolution, and fixed-final-time second-order refinement.
The Maxwell tests additionally cover the PSTD vacuum-wave signs, initial
Gauss projection, constant-electric-field Lorentz transport, and MPI
rank-independent evolution.
