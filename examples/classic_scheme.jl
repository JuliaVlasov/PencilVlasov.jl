# Reuse the staggered TE field, workspace, and spectral transport helpers.
if !isdefined(@__MODULE__, :valis_style_step!)
    include(joinpath(@__DIR__, "valis_style.jl"))
end

"""
    classic_step!(s, dt, workspace)

Non-relativistic TE VA_CLASSIC schedule from vm4d_spectral_charge.F90:65-127,
152-177. Predict E^(n+1/2) with the moment current J^n and averaged B^n.
Apply spectral x/2,y/2, joint cubic velocity dt, spectral y/2,x/2 using
E^(n+1/2), B^(n+1/2). Recompute J^(n+1) and correct E from E^n with
(J^n+J^(n+1))/2 and B^(n+1/2). No flux currents or density rescaling.
This is not charge-conserving. Use the fixed dt of valis_workspace.
"""
function classic_step!(s, dt, w)
    s === w.solver && dt == w.dt ||
        throw(ArgumentError("classic workspace belongs to a specific solver and fixed dt"))
    transposexv!(s)
    PencilVlasov.compute_maxwell_moments!(s)
    fill!(s.J[3], 0)
    for i in 1:2
        w.first_j[i] .= parent(s.J[i])
    end
    transposevx!(s)
    valis_predict_fields!(s, dt, w)
    valis_spatial_axis!(s, dt / 2, 1, w; compute_flux=false)
    valis_spatial_axis!(s, dt / 2, 2, w; compute_flux=false)
    transposexv!(s)
    velocity_advection!(s, dt; method=:semi_lagrangian_2d)
    transposevx!(s)
    valis_spatial_axis!(s, dt / 2, 2, w; compute_flux=false)
    valis_spatial_axis!(s, dt / 2, 1, w; compute_flux=false)
    transposexv!(s)
    PencilVlasov.compute_maxwell_moments!(s)
    fill!(s.J[3], 0)
    transposevx!(s)
    for i in 1:2
        parent(s.J[i]) .= (w.first_j[i] .+ parent(s.J[i])) ./ 2
        parent(s.E[i]) .= w.old_e[i]
    end
    valis_ampere!(s, dt)
    s.time += dt
    s
end

function run_classic_example()
    MPI.Initialized() || MPI.Init()
    mesh = Mesh3V(12, 10, 16, 16, 8; vx=(-6, 6), vy=(-6, 6), vz=(-6, 6))
    f0(x, y, vx, vy, vz) = (1 + 0.01cos(x / 2) * cos(y / 2)) *
        exp(-(vx^2 + vy^2) / 2) * cos(π * vz / 12)^2
    dt, nsteps = 0.002, 100
    classic, valis = VlasovMaxwell(mesh), VlasovMaxwell(mesh)
    initialize!(classic, f0; normalize=true)
    initialize!(valis, f0; normalize=true)
    wc, wv = valis_workspace(classic, dt), valis_workspace(valis, dt)
    initial = diagnostics(classic)
    max_classic, max_valis = initial.gauss_residual, diagnostics(valis).gauss_residual
    if MPI.Comm_rank(classic.comm) == 0
        println("Non-relativistic TE classic scheme: moment-current predictor/corrector")
        println("No flux currents or density rescaling; B is staggered, vz is passive.")
        println("initial = ", initial)
        println("time,classic_gauss_residual,valis_style_gauss_residual")
    end
    for step in 1:nsteps
        classic_step!(classic, dt, wc)
        valis_style_step!(valis, dt, wv)
        dc, dv = diagnostics(classic), diagnostics(valis)
        max_classic = max(max_classic, dc.gauss_residual)
        max_valis = max(max_valis, dv.gauss_residual)
        if MPI.Comm_rank(classic.comm) == 0 && step % 10 == 0
            println(dc.time, ",", dc.gauss_residual, ",", dv.gauss_residual)
        end
    end
    final = diagnostics(classic)
    if MPI.Comm_rank(classic.comm) == 0
        println("final classic = ", final)
        println("maximum Gauss residuals over ", nsteps,
                " steps: classic=", max_classic, ", VALIS-style=", max_valis)
        println("Energy combines staggered B with integer-time E,f and includes passive vz.")
    end
    MPI.Finalize()
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_classic_example()
end
