include(joinpath(@__DIR__, "..", "examples", "valis_style.jl"))

@testset "Non-relativistic VALIS-style flux-current example" begin
    mesh = Mesh3V(8, 9, 12, 12, 8)
    dt = 0.01
    staggered = VlasovMaxwell(mesh)
    ey, bz = global_view(staggered.E[2]), global_view(staggered.B[3])
    for I in CartesianIndices(ey)
        i, _ = Tuple(I)
        ey[I] = cos(mesh.x[i] / 2)
        bz[I] = 0.2
    end
    wb = valis_workspace(staggered, dt)
    error = 0.0
    for I in CartesianIndices(bz)
        i, _ = Tuple(I)
        error = max(error, abs(bz[I] - (0.2 - dt / 4 * sin(mesh.x[i] / 2))))
    end
    @test global_max(error) < 1e-15
    valis_faraday!(staggered, dt)
    error = 0.0
    for I in CartesianIndices(bz)
        i, _ = Tuple(I)
        error = max(error, abs(bz[I] - (0.2 + dt / 4 * sin(mesh.x[i] / 2))))
    end
    @test global_max(error) < 1e-15
    fill!(staggered.B[3], 0.2) # Average B^n in this analytic case.
    fill!(staggered.J[1], 0.3)
    fill!(staggered.J[2], -0.1)
    original_ey = copy(parent(staggered.E[2]))
    valis_ampere!(staggered, dt / 2)
    @test global_max(maximum(abs.(parent(staggered.E[1]) .- 0.3dt / 2))) < 1e-15
    @test global_max(maximum(abs.(parent(staggered.E[2]) .- original_ey .+ 0.1dt / 2))) < 1e-15

    translated = VlasovMaxwell(mesh)
    w = valis_workspace(translated, dt)
    f = global_view(translated.fn)
    mode(x, y) = 1 + 0.1cos(x / 2) + 0.08sin(y / 2)
    for I in CartesianIndices(f)
        i, j, _, _, _ = Tuple(I)
        f[I] = mode(mesh.x[i], mesh.y[j])
    end
    for (axis, tau) in ((1, 0.02), (2, 0.03))
        transposexv!(translated)
        before = valis_density!(copy(w.density), translated)
        transposevx!(translated)
        valis_spatial_axis!(translated, tau, axis, w)
        transposexv!(translated)
        after = valis_density!(copy(w.density), translated)
        transposevx!(translated)
        parent(translated.rho) .= after .- before
        mul!(translated.rho_hat, translated.field_plan, translated.rho)
        mul!(translated.J_hat[axis], translated.field_plan, translated.J[axis])
        difference, current = global_view(translated.rho_hat), global_view(translated.J_hat[axis])
        waves = axis == 1 ? translated.kx : translated.ky
        error = 0.0
        for I in CartesianIndices(difference)
            i, j = Tuple(I)
            error = max(error, abs(difference[I] +
                im * tau * waves[axis == 1 ? i : j] * current[I]))
        end
        scale = mesh.nx * mesh.ny * (mesh.vxmax - mesh.vxmin) *
                (mesh.vymax - mesh.vymin) * (mesh.vzmax - mesh.vzmin)
        @test global_max(error) / scale < 5e-15
    end
    error = 0.0
    for I in CartesianIndices(f)
        i, j, k, l, _ = Tuple(I)
        error = max(error, abs(f[I] -
            mode(mesh.x[i] - 0.02mesh.vx[k], mesh.y[j] - 0.03mesh.vy[l])))
    end
    @test global_max(error) < 3e-15
    @test valis_flux_factor(0.0, 0.7, dt) == 0.7
    @test valis_flux_factor(1.2, 0.7, 0.0) == 0.7
    @test valis_flux_factor(1e-14, -0.7, dt) ≈ -0.7 atol=1e-15

    drifting = VlasovMaxwell(mesh)
    initialize!(drifting, (x, y, vx, vy, vz) ->
        exp(-((vx - 0.4)^2 + (vy + 0.3)^2) / 2) * cos(π * vz / 12)^2;
        normalize=true)
    wd = valis_workspace(drifting, dt)
    transposexv!(drifting)
    PencilVlasov.compute_maxwell_moments!(drifting)
    expected = map(a -> copy(parent(a)), drifting.J[1:2])
    transposevx!(drifting)
    for axis in 1:2
        valis_spatial_axis!(drifting, dt / 2, axis, wd)
        @test global_max(maximum(abs.(parent(drifting.J[axis]) .- expected[axis]))) < 2e-15
    end

    equilibrium(x, y, vx, vy, vz) =
        (exp(-vx^2 / 2) - exp(-18)) * (exp(-vy^2 / 2) - exp(-18)) *
        cos(π * vz / 12)^2
    s = VlasovMaxwell(mesh)
    initialize!(s, equilibrium; normalize=true)
    ws = valis_workspace(s, dt)
    original = copy(parent(s.fn))
    for _ in 1:3
        valis_style_step!(s, dt, ws)
    end
    @test global_max(maximum(abs.(parent(s.fn) .- original))) < 2e-13
    @test s.time ≈ 0.03
    @test global_max(maximum(abs, parent(s.E[3]))) == 0
    @test global_max(maximum(abs, parent(s.B[1]))) == 0
    @test global_max(maximum(abs, parent(s.B[2]))) == 0
    @test_throws ArgumentError valis_style_step!(s, dt / 2, ws)

    # The added velocity correction preserves density, including vacuum cells.
    transposexv!(s)
    valis_density!(ws.density, s)
    parent(s.ft) .*= 1.02
    valis_rescale_density!(s, ws.density, ws.factors)
    corrected = valis_density!(copy(ws.density), s)
    @test global_max(maximum(abs.(corrected .- ws.density))) < 3e-14
    fill!(s.ft, 0)
    fill!(ws.density, 0)
    valis_rescale_density!(s, ws.density, ws.factors)
    @test global_max(maximum(abs, parent(s.ft))) == 0
    fill!(ws.density, 1)
    @test_throws ArgumentError valis_rescale_density!(s, ws.density, ws.factors)
    fill!(s.ft, 1e-300)
    valis_density!(ws.density, s)
    valis_rescale_density!(s, ws.density, ws.factors)
    @test global_max(maximum(abs.(ws.factors .- 1))) < 3e-14

    reference = VlasovMaxwell(mesh; comm=MPI.COMM_SELF)
    distributed = VlasovMaxwell(mesh)
    perturbed(x, y, vx, vy, vz) =
        (1 + 0.04cos(x / 2) * cos(y / 2)) * equilibrium(x, y, vx, vy, vz)
    for solver in (reference, distributed)
        initialize!(solver, perturbed; normalize=true, magnetic=(0, 0, 0.3))
        bz = global_view(solver.B[3])
        for I in CartesianIndices(bz)
            i, j = Tuple(I)
            bz[I] += 0.02sin(mesh.x[i] / 2) * cos(mesh.y[j] / 2)
        end
    end
    wr, wp = valis_workspace(reference, dt), valis_workspace(distributed, dt)
    max_gauss = diagnostics(distributed).gauss_residual
    initial_mass = diagnostics(distributed).mass
    for _ in 1:100
        valis_style_step!(reference, dt, wr)
        valis_style_step!(distributed, dt, wp)
        max_gauss = max(max_gauss, diagnostics(distributed).gauss_residual)
    end
    @test max_gauss < 5e-14
    @test diagnostics(distributed).mass ≈ initial_mass rtol=3e-13
    MPI.Comm_rank(COMM) == 0 && @info "VALIS Gauss conservation over 100 steps" ranks=NRANKS max_gauss
    @test global_max(maximum(abs.(parent(distributed.fn) .-
        view(parent(reference.fn), range_local(distributed.fn)...)))) < 5e-13
    for i in 1:3
        @test global_max(maximum(abs.(parent(distributed.E[i]) .-
            view(parent(reference.E[i]), range_local(distributed.E[i])...)))) < 5e-13
        @test global_max(maximum(abs.(parent(distributed.B[i]) .-
            view(parent(reference.B[i]), range_local(distributed.B[i])...)))) < 5e-13
    end

    for solver in (reference, distributed)
        initialize!(solver, perturbed; normalize=true, magnetic=(0, 0, 0.3))
    end
    wr, wp = valis_workspace(reference, dt), valis_workspace(distributed, dt)
    # Poison correction buffers: the shear route must never use normalization.
    fill!(wr.density, NaN)
    fill!(wp.density, NaN)
    fill!(wr.factors, NaN)
    fill!(wp.factors, NaN)
    max_shear_gauss = diagnostics(distributed).gauss_residual
    for _ in 1:100
        valis_style_step!(reference, dt, wr; velocity_method=:semi_lagrangian_shear)
        valis_style_step!(distributed, dt, wp; velocity_method=:semi_lagrangian_shear)
        max_shear_gauss = max(max_shear_gauss, diagnostics(distributed).gauss_residual)
    end
    @test max_shear_gauss < 5e-14
    @test all(isnan, wp.factors)
    @test global_max(maximum(abs.(parent(distributed.fn) .-
        view(parent(reference.fn), range_local(distributed.fn)...)))) < 5e-13
    for i in 1:3
        @test global_max(maximum(abs.(parent(distributed.E[i]) .-
            view(parent(reference.E[i]), range_local(distributed.E[i])...)))) < 5e-13
    end
    MPI.Comm_rank(COMM) == 0 && @info "Shear VALIS without rescaling, 100 steps" ranks=NRANKS max_shear_gauss
    advance!(reference, 0.001, 1; velocity_method=:semi_lagrangian_shear)
    advance!(distributed, 0.001, 1; velocity_method=:semi_lagrangian_shear)
    @test global_max(maximum(abs.(parent(distributed.fn) .-
        view(parent(reference.fn), range_local(distributed.fn)...)))) < 5e-13
end
