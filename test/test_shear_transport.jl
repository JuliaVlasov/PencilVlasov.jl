@testset "Three-shear velocity transport" begin
    mesh = Mesh3V(4, 5, 48, 52, 4; vx=(-8, 8), vy=(-8, 8), vz=(-2, 2))
    profile(vx, vy) = exp(-((vx - 0.9)^2 + (vy + 0.6)^2) / (2 * 0.8^2))
    s = VlasovMaxwell(mesh)
    transposexv!(s)
    max_density_error = 0.0
    max_rotation_error = 0.0
    function seed!(solver, ex, ey, bz)
        f = global_view(solver.ft)
        for I in CartesianIndices(f)
            i, j, k, l, q = Tuple(I)
            f[I] = (1 + 0.03cos(mesh.x[i]) + 0.02sin(mesh.y[j])) *
                   (1 + 0.04cos(mesh.vz[q])) * profile(mesh.vx[k], mesh.vy[l])
        end
        foreach(a -> fill!(a, 0), (solver.E..., solver.B...))
        fill!(solver.E[1], ex)
        fill!(solver.E[2], ey)
        fill!(solver.B[3], bz)
    end
    for (dt, bz, ex, ey) in ((0.6, 0.8, 0.0, 0.0),
                              (0.3, 0.8, 0.2, -0.15),
                              (-0.4, 0.8, 0.0, 0.0),
                              (0.4, -0.8, 0.0, 0.0),
                              (π, 1.0, 0.0, 0.0),
                              (π + 1e-12, 1.0, 0.0, 0.0),
                              (2π, 1.0, 0.0, 0.0),
                              (0.3, 0.0, 0.2, -0.15),
                              (0.3, 1e-14, 0.2, -0.15),
                              (0.0, 0.8, 0.2, -0.15))
        seed!(s, ex, ey, bz)
        before = dropdims(sum(real.(parent(s.ft)); dims=(3, 4, 5)); dims=(3, 4, 5))
        velocity_advection!(s, dt; method=:semi_lagrangian_shear)
        after = dropdims(sum(real.(parent(s.ft)); dims=(3, 4, 5)); dims=(3, 4, 5))
        density_error = global_max(maximum(abs.(after .- before))) / maximum(before)
        max_density_error = max(max_density_error, density_error)
        @test density_error < 3e-14
        error = 0.0
        f = global_view(s.ft)
        c, sn = cos(bz * dt), sin(bz * dt)
        for I in CartesianIndices(f)
            i, j, k, l, q = Tuple(I)
            vx, vy = mesh.vx[k] + dt / 2 * ex, mesh.vy[l] + dt / 2 * ey
            ux = c * vx + sn * vy + dt / 2 * ex
            uy = -sn * vx + c * vy + dt / 2 * ey
            expected = (1 + 0.03cos(mesh.x[i]) + 0.02sin(mesh.y[j])) *
                       (1 + 0.04cos(mesh.vz[q])) * profile(ux, uy)
            error = max(error, abs(f[I] - expected))
        end
        rotation_error = global_max(error)
        max_rotation_error = max(max_rotation_error, rotation_error)
        @test rotation_error < 2e-3
        if dt == 2π
            @test rotation_error < 2e-12
        end
    end

    seed!(s, 0.1, -0.2, 0.7)
    # Nontrivial periodic data and all residual Lorentz terms preserve each cell.
    f = global_view(s.ft)
    for I in CartesianIndices(f)
        i, j, k, l, q = Tuple(I)
        f[I] = 1 + 0.1cos(mesh.vx[k] + mesh.vy[l]) + 0.03sin(mesh.vz[q] + mesh.x[i])
    end
    fill!(s.B[1], 0.2)
    fill!(s.B[2], -0.15)
    fill!(s.E[3], 0.12)
    before = dropdims(sum(real.(parent(s.ft)); dims=(3, 4, 5)); dims=(3, 4, 5))
    velocity_advection!(s, 0.2; method=:semi_lagrangian_shear)
    after = dropdims(sum(real.(parent(s.ft)); dims=(3, 4, 5)); dims=(3, 4, 5))
    @test global_max(maximum(abs.(after .- before))) / maximum(before) < 3e-14
    MPI.Comm_rank(COMM) == 0 && @info "Shear rotation accuracy and cell density" max_density_error max_rotation_error
end
