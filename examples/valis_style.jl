using PencilVlasov
using PencilArrays
using MPI
using FFTW
using LinearAlgebra: mul!, ldiv!, transpose!

# Non-relativistic TE version of the user's VALIS/Fortran flux-current schedule.
# Not relativistic VALIS/PPM. vz is passive; Ez=Bx=By=Jz=0.
# Unlike the Fortran, local density rescaling corrects velocity interpolation.

function valis_faraday!(s, dt)
    for i in 1:2
        mul!(s.E_hat[i], s.field_plan, s.E[i])
    end
    mul!(s.B_hat[3], s.field_plan, s.B[3])
    ex, ey, bz = global_view(s.E_hat[1]), global_view(s.E_hat[2]), global_view(s.B_hat[3])
    for I in CartesianIndices(bz)
        i, j = Tuple(I)
        bz[I] -= dt * im * (s.kx[i] * ey[I] - s.ky[j] * ex[I])
    end
    ldiv!(s.B[3], s.field_plan, s.B_hat[3])
    parent(s.B[3]) .= real.(parent(s.B[3]))
    s
end

function valis_ampere!(s, dt)
    mul!(s.B_hat[3], s.field_plan, s.B[3])
    for i in 1:2
        mul!(s.E_hat[i], s.field_plan, s.E[i])
        mul!(s.J_hat[i], s.field_plan, s.J[i])
    end
    ex, ey = global_view(s.E_hat[1]), global_view(s.E_hat[2])
    bz, jx, jy = global_view(s.B_hat[3]), global_view(s.J_hat[1]), global_view(s.J_hat[2])
    for I in CartesianIndices(ex)
        i, j = Tuple(I)
        ex[I] += dt * (im * s.c^2 * s.ky[j] * bz[I] + jx[I])
        ey[I] += dt * (-im * s.c^2 * s.kx[i] * bz[I] + jy[I])
    end
    for i in 1:2
        ldiv!(s.E[i], s.field_plan, s.E_hat[i])
        parent(s.E[i]) .= real.(parent(s.E[i]))
    end
    s
end

"""Create reusable transport buffers and initialize B^(-1/2) from B^0."""
function valis_workspace(s, dt)
    isfinite(dt) && dt > 0 || throw(ArgumentError("VALIS dt must be finite and positive"))
    inactive = maximum(maximum(abs, parent(a)) for a in (s.E[3], s.B[1], s.B[2]))
    MPI.Allreduce(inactive, max, s.comm) == 0 ||
        throw(ArgumentError("VALIS-style TE evolution requires Ez=Bx=By=0"))
    flux_x, flux_v = similar(s.fn), similar(s.ft)
    w = (solver=s, dt=Float64(dt), flux_x, flux_v,
         flux_transpose=PencilArrays.Transpositions.Transposition(flux_v, flux_x),
         fft=ntuple(i -> plan_fft!(parent(s.fn), (i,); flags=FFTW.ESTIMATE), 2),
         ifft=ntuple(i -> plan_bfft!(parent(s.fn), (i,); flags=FFTW.ESTIMATE), 2),
         old_e=map(a -> copy(parent(a)), s.E[1:2]),
         old_b=copy(parent(s.B[3])), half_b=copy(parent(s.B[3])),
         first_j=map(a -> similar(parent(a)), s.J[1:2]),
         density=zeros(size(parent(s.rho))), factors=zeros(size(parent(s.rho))))
    valis_faraday!(s, -dt / 2)
    w
end

# (1-exp(-im*k*v*tau))/(im*k*tau), with its analytic k*tau -> 0 limit.
valis_flux_factor(k, v, tau) = v * cis(-k * v * tau / 2) * sinc(k * v * tau / (2π))

"""Spectral directional shift, optionally computing its particle flux current."""
function valis_spatial_axis!(s, tau, axis, w; compute_flux=true)
    axis in (1, 2) || throw(ArgumentError("spatial axis must be 1 or 2"))
    PencilVlasov.check_dt(tau)
    a, m = parent(s.fn), s.mesh
    mul!(a, w.fft[axis], a)
    f, flux = global_view(s.fn), global_view(w.flux_x)
    waves = axis == 1 ? s.kx : s.ky
    for I in CartesianIndices(f)
        i, j, k, l, _ = Tuple(I)
        wave = waves[axis == 1 ? i : j]
        velocity = axis == 1 ? m.vx[k] : m.vy[l]
        if compute_flux
            flux[I] = f[I] * valis_flux_factor(wave, velocity, tau)
        end
        f[I] *= cis(-wave * velocity * tau)
    end
    mul!(a, w.ifft[axis], a)
    n = axis == 1 ? m.nx : m.ny
    a .= real.(a) ./ n
    compute_flux || return s
    mul!(parent(w.flux_x), w.ifft[axis], parent(w.flux_x))
    parent(w.flux_x) .= real.(parent(w.flux_x)) ./ n
    transpose!(w.flux_transpose)
    fv, current = parent(w.flux_v), parent(s.J[axis])
    fill!(current, 0)
    dv = m.dvx * m.dvy * m.dvz
    for q in axes(fv, 5), l in axes(fv, 4), k in axes(fv, 3),
        j in axes(fv, 2), i in axes(fv, 1)
        current[i, j] += real(fv[i, j, k, l, q]) * dv
    end
    s
end

"""Predict E^(n+1/2), retaining B^(n+1/2) for the velocity update."""
function valis_predict_fields!(s, dt, w)
    for i in 1:2
        w.old_e[i] .= parent(s.E[i])
    end
    w.old_b .= parent(s.B[3])
    valis_faraday!(s, dt)
    w.half_b .= parent(s.B[3])
    parent(s.B[3]) .= (w.old_b .+ w.half_b) ./ 2
    valis_ampere!(s, dt / 2)
    parent(s.B[3]) .= w.half_b
    s
end

function valis_density!(out, s)
    f, m = parent(s.ft), s.mesh
    fill!(out, 0)
    dv = m.dvx * m.dvy * m.dvz
    for q in axes(f, 5), l in axes(f, 4), k in axes(f, 3),
        j in axes(f, 2), i in axes(f, 1)
        out[i, j] += real(f[i, j, k, l, q]) * dv
    end
    out
end

"""Preserve each cell's pre-velocity density; reject unsafe nonvacuum rescaling."""
function valis_rescale_density!(s, before, factors)
    f, m = parent(s.ft), s.mesh
    dv = m.dvx * m.dvy * m.dvz
    valid = true
    for j in axes(f, 2), i in axes(f, 1)
        cell = view(f, i, j, :, :, :)
        after, magnitude = sum(real, cell) * dv, sum(abs, cell) * dv
        target = before[i, j]
        safe = isfinite(target) && target >= 0 && isfinite(after) && isfinite(magnitude) &&
               (iszero(target) || after > 64eps(Float64) * max(target, magnitude))
        valid &= safe
        factors[i, j] = safe && !iszero(target) ? target / after : 0.0
        valid &= isfinite(factors[i, j])
    end
    MPI.Allreduce(valid, MPI.LAND, s.comm) ||
        throw(ArgumentError("velocity density rescaling requires finite nonnegative initial density and a resolved positive final density in nonvacuum cells"))
    for j in axes(f, 2), i in axes(f, 1)
        view(f, i, j, :, :, :) .*= factors[i, j]
    end
    s
end

"""
    valis_style_step!(s, dt, workspace; velocity_method=:semi_lagrangian_2d)

Follow vm4d_spectral_charge.F90: moments at n; Faraday dt to B^(n+1/2);
Ampere dt/2 using B^n; x/2 and y/2 with flux currents; joint velocity dt using
E^(n+1/2), B^(n+1/2); density rescaling; y/2, x/2; restore E^n and correct it
with averaged flux currents and B^(n+1/2). No Poisson projection after setup.
Call collectively, using the fixed dt passed to valis_workspace.
Select :semi_lagrangian_shear for three 1D velocity shears WITHOUT density
rescaling; the default 2D interpolator retains its density correction.
"""
function valis_style_step!(s, dt, w; velocity_method=:semi_lagrangian_2d)
    s === w.solver && dt == w.dt ||
        throw(ArgumentError("VALIS workspace belongs to a specific solver and fixed dt"))
    velocity_method in (:semi_lagrangian_2d, :semi_lagrangian_shear) ||
        throw(ArgumentError("VALIS velocity_method must be :semi_lagrangian_2d or :semi_lagrangian_shear"))
    transposexv!(s)
    PencilVlasov.compute_maxwell_moments!(s)
    fill!(s.J[3], 0)
    transposevx!(s)
    valis_predict_fields!(s, dt, w)
    valis_spatial_axis!(s, dt / 2, 1, w)
    w.first_j[1] .= parent(s.J[1])
    valis_spatial_axis!(s, dt / 2, 2, w)
    w.first_j[2] .= parent(s.J[2])
    transposexv!(s)
    if velocity_method === :semi_lagrangian_2d
        valis_density!(w.density, s)
    end
    velocity_advection!(s, dt; method=velocity_method)
    if velocity_method === :semi_lagrangian_2d
        valis_rescale_density!(s, w.density, w.factors)
    end
    transposevx!(s)
    valis_spatial_axis!(s, dt / 2, 2, w)
    valis_spatial_axis!(s, dt / 2, 1, w)
    for i in 1:2
        parent(s.J[i]) .= (w.first_j[i] .+ parent(s.J[i])) ./ 2
        parent(s.E[i]) .= w.old_e[i]
    end
    valis_ampere!(s, dt)
    s.time += dt
    s
end

function run_valis_style_example(; velocity_method=:semi_lagrangian_2d)
    MPI.Initialized() || MPI.Init()
    mesh = Mesh3V(12, 10, 16, 16, 8; vx=(-6, 6), vy=(-6, 6), vz=(-6, 6))
    solver = VlasovMaxwell(mesh)
    f0(x, y, vx, vy, vz) = (1 + 0.01cos(x / 2) * cos(y / 2)) *
        exp(-(vx^2 + vy^2) / 2) * cos(π * vz / 12)^2
    initialize!(solver, f0; normalize=true)
    dt = 0.002
    w = valis_workspace(solver, dt)
    initial = diagnostics(solver)
    max_gauss = initial.gauss_residual
    for _ in 1:100
        valis_style_step!(solver, dt, w; velocity_method)
        max_gauss = max(max_gauss, diagnostics(solver).gauss_residual)
    end
    final = diagnostics(solver)
    if MPI.Comm_rank(solver.comm) == 0
        println("Non-relativistic VALIS-style TE: staggered PSTD, spectral flux currents")
        println(velocity_method === :semi_lagrangian_shear ?
                "Three-shear 1D cubic velocity transport WITHOUT density rescaling" :
                "2D cubic velocity transport with local density rescaling")
        println("initial = ", initial)
        println("final = ", final)
        println("maximum Gauss residual over 100 steps = ", max_gauss)
        println("Bz is stored at the staggered half-time; diagnostic energy includes passive vz.")
    end
    MPI.Finalize()
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || throw(ArgumentError("usage: valis_style.jl [semi_lagrangian_2d|semi_lagrangian_shear]"))
    run_valis_style_example(; velocity_method=isempty(ARGS) ?
                            :semi_lagrangian_2d : Symbol(only(ARGS)))
end
