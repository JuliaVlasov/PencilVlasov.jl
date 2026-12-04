maxwellian3(vx, vy, vz) = exp(-(vx^2 + vy^2 + vz^2) / 2) / (2π)^(3 / 2)

@testset "Coupled 2D3V Vlasov-Maxwell" begin
    @test_throws ArgumentError Mesh3V(8, 9, 8, 8, 2)
    m = Mesh3V(8, 9, 9, 8, 7; x=(0, 4π), y=(0, 4π),
               vx=(-6, 6), vy=(-5, 5), vz=(-4, 4))
    s = VlasovMaxwell(m)
    initialize!(s, (x, y, vx, vy, vz) ->
        (1 + 0.02cos(x / 2) * cos(y / 2)) * maxwellian3(vx, vy, vz);
        normalize=true)
    initial = diagnostics(s)
    @test initial.time == 0
    @test initial.mass ≈ (4π)^2 rtol=2e-14
    @test initial.kinetic_energy > 0
    @test initial.gauss_residual < 2e-13

    electric = parent(s.E[3])
    xrange = range_local(s.E[3])[1]
    for (local_i, i) in enumerate(xrange)
        electric[local_i, :] .= cos(m.x[i] / 2)
    end

    @testset "Coupled 2D velocity semi-Lagrangian advection" begin
        mesh = Mesh3V(4, 5, 25, 25, 4; vx=(-6, 6), vy=(-6, 6), vz=(-2, 2))
        period = mesh.vxmax - mesh.vxmin
        periodic_gaussian(x, center, width) =
            sum(exp(-((x - center + k * period)^2) / (2width^2)) for k in -1:1)
        profile(vx, vy, vz) = periodic_gaussian(vx, 1.1, 0.9) *
            periodic_gaussian(vy, -0.8, 1.1) * (1 + 0.05cos(2π * (vz + 2) / 4))
        density = sum(profile(vx, vy, vz) for vx in mesh.vx, vy in mesh.vy,
                      vz in mesh.vz) * mesh.dvx * mesh.dvy * mesh.dvz
        solver() = VlasovMaxwell(mesh; background_density=density)

        function initialize_transport!(s; electric=(0.0, 0.0, 0.0),
                                       magnetic=(0.0, 0.0, 0.0))
            initialize!(s, (x, y, vx, vy, vz) -> profile(vx, vy, vz))
            for i in 1:3
                fill!(s.E[i], electric[i])
                fill!(s.B[i], magnetic[i])
            end
            transposexv!(s)
            s
        end
        function characteristic_error(s, dt, electric, bz)
            f = global_view(s.ft)
            err = 0.0
            for I in CartesianIndices(f)
                _, _, k, l, q = Tuple(I)
                theta = bz * dt
                c, sn = cos(theta), sin(theta)
                if abs(theta) < 1e-4
                    theta2 = theta^2
                    a = 1 - theta2 / 6 + theta2^2 / 120
                    b = theta / 2 - theta^3 / 24 + theta^5 / 720
                else
                    a = sin(theta) / theta
                    b = (1 - cos(theta)) / theta
                end
                vxstar = c * mesh.vx[k] + sn * mesh.vy[l] +
                         dt * (a * electric[1] + b * electric[2])
                vystar = -sn * mesh.vx[k] + c * mesh.vy[l] +
                         dt * (-b * electric[1] + a * electric[2])
                vxstar = mesh.vxmin + mod(vxstar - mesh.vxmin, period)
                vystar = mesh.vymin + mod(vystar - mesh.vymin, period)
                err = max(err, abs(f[I] - profile(vxstar, vystar, mesh.vz[q])))
            end
            global_max(err)
        end

        rotation = solver()
        initialize_transport!(rotation; magnetic=(0.0, 0.0, 0.8))
        initial_mass = global_sum(sum(real, parent(rotation.ft)))
        dt = 0.7
        velocity_advection!(rotation, dt; method=:semi_lagrangian_2d)
        rotation_error = characteristic_error(rotation, dt, (0.0, 0.0, 0.0), 0.8)
        @test rotation_error < 2e-3
        final_mass = global_sum(sum(real, parent(rotation.ft)))
        @test abs(final_mass - initial_mass) / initial_mass < 2e-3

        full_turn = solver()
        initialize_transport!(full_turn; magnetic=(0.0, 0.0, 0.8))
        before_turn = copy(parent(full_turn.ft))
        velocity_advection!(full_turn, 2π / 0.8; method=:semi_lagrangian_2d)
        @test global_max(maximum(abs.(parent(full_turn.ft) .- before_turn))) < 2e-12

        electric = (0.35, -0.2, 0.0)
        combined = solver()
        initialize_transport!(combined; electric, magnetic=(0.0, 0.0, 0.8))
        velocity_advection!(combined, 0.31; method=:semi_lagrangian_2d)
        @test characteristic_error(combined, 0.31, electric, 0.8) < 2e-3

        electric_only = solver()
        initialize_transport!(electric_only; electric=(0.35, -0.2, 0.0))
        velocity_advection!(electric_only, 0.31; method=:semi_lagrangian_2d)
        @test characteristic_error(electric_only, 0.31, (0.35, -0.2, 0.0), 0.0) < 2e-3

        coupled = solver()
        split = solver()
        initialize_transport!(coupled; magnetic=(0.0, 0.0, 0.8))
        initialize_transport!(split; magnetic=(0.0, 0.0, 0.8))
        velocity_advection!(coupled, 0.7; method=:semi_lagrangian_2d)
        velocity_advection!(split, 0.7; method=:semi_lagrangian)
        error_2d = characteristic_error(coupled, 0.7, (0.0, 0.0, 0.0), 0.8)
        error_split = characteristic_error(split, 0.7, (0.0, 0.0, 0.0), 0.8)
        @test error_2d < 0.6error_split

        reference = VlasovMaxwell(mesh; comm=MPI.COMM_SELF, background_density=density)
        distributed = solver()
        initialize_transport!(reference; magnetic=(0.0, 0.0, 0.8))
        initialize_transport!(distributed; magnetic=(0.0, 0.0, 0.8))
        velocity_advection!(reference, 0.23; method=:semi_lagrangian_2d)
        velocity_advection!(distributed, 0.23; method=:semi_lagrangian_2d)
        @test global_max(maximum(abs.(parent(distributed.ft) .-
            view(parent(reference.ft), range_local(distributed.ft)...)))) < 2e-13
        @test_throws ArgumentError velocity_advection!(distributed, 0.1; method=:unknown)
    end
    fill!(s.J[1], 0)
    fill!(s.J[2], 0)
    fill!(s.J[3], 0)
    dt = 0.01
    PencilVlasov.maxwell_fields_step!(s, dt)
    for (local_i, i) in enumerate(xrange)
        @test parent(s.E[3])[local_i, 1] ≈ cos(m.x[i] / 2) * cos(dt / 2) atol=2e-10
        @test parent(s.B[2])[local_i, 1] ≈ -sin(m.x[i] / 2) * sin(dt / 2) atol=2e-10
    end
    foreach(a -> fill!(a, 0), (s.E..., s.B...))
    fill!(s.J[1], 0.2)
    foreach(a -> fill!(a, 0), s.J[2:3])
    PencilVlasov.maxwell_fields_step!(s, dt)
    @test maximum(abs.(parent(s.E[1]) .- 0.2dt)) < 2e-12

    velocity_profile(vx, vy, vz) = maxwellian3(vx, vy, vz) *
        (1 + 0.05cos(2π * (vx + 6) / 12) +
         0.04cos(2π * (vy + 5) / 10) +
         0.03cos(2π * (vz + 4) / 8))
    background = sum(velocity_profile(vx, vy, vz) for vx in m.vx,
                     vy in m.vy, vz in m.vz) * m.dvx * m.dvy * m.dvz
    s2 = VlasovMaxwell(m; background_density=background)
    initialize!(s2, (x, y, vx, vy, vz) -> velocity_profile(vx, vy, vz))
    fill!(s2.E[1], 0.2)
    fill!(s2.E[2], -0.1)
    fill!(s2.E[3], 0.15)
    fill!(s2.B[1], 0)
    fill!(s2.B[2], 0)
    fill!(s2.B[3], 0)
    transposexv!(s2)
    velocity_advection!(s2, 0.1)
    f = global_view(s2.ft)
    error = 0.0
    for I in CartesianIndices(f)
        i, j, k, l, q = Tuple(I)
        expected = velocity_profile(m.vx[k] + 0.02, m.vy[l] - 0.01,
                                    m.vz[q] + 0.015)
        error = max(error, abs(f[I] - expected))
    end
    @test global_max(error) < 3e-4

    bmesh = Mesh3V(8, 9, 13, 13, 13; vx=(-6, 6), vy=(-6, 6), vz=(-6, 6))
    mode(vx, vy, vz) = 1 + 0.1cos(2π * (vx + 6) / 12 +
                                  2π * (vy + 6) / 12 +
                                  2π * (vz + 6) / 12)
    s3 = VlasovMaxwell(bmesh; background_density=12^3)
    initialize!(s3, (x, y, vx, vy, vz) -> mode(vx, vy, vz))
    magnetic = (0.2, -0.1, 0.3)
    for i in 1:3
        fill!(s3.E[i], 0)
        fill!(s3.B[i], magnetic[i])
    end
    transposexv!(s3)
    magnetic_dt = 0.04
    velocity_advection!(s3, magnetic_dt)
    theta = sqrt(sum(abs2, magnetic)) * magnetic_dt
    axis = magnetic ./ sqrt(sum(abs2, magnetic))
    f = global_view(s3.ft)
    error = 0.0
    for I in CartesianIndices(f)
        _, _, k, l, q = Tuple(I)
        v = (bmesh.vx[k], bmesh.vy[l], bmesh.vz[q])
        cross = (axis[2] * v[3] - axis[3] * v[2],
                 axis[3] * v[1] - axis[1] * v[3],
                 axis[1] * v[2] - axis[2] * v[1])
        dot = sum(axis .* v)
        foot = ntuple(i -> v[i] * cos(theta) - cross[i] * sin(theta) +
                      axis[i] * dot * (1 - cos(theta)), 3)
        expected = mode(ntuple(i -> bmesh.vxmin +
                               mod(foot[i] - bmesh.vxmin, 12), 3)...)
        error = max(error, abs(f[I] - expected))
    end
    @test global_max(error) < 1e-3

    reference = VlasovMaxwell(m; comm=MPI.COMM_SELF)
    distributed = VlasovMaxwell(m)
    f0(x, y, vx, vy, vz) = (1 + 0.01cos(x / 2) * cos(y / 2)) *
                            maxwellian3(vx, vy, vz)
    initialize!(reference, f0; normalize=true)
    initialize!(distributed, f0; normalize=true)
    advance!(reference, 0.002, 2; velocity_method=:semi_lagrangian_2d)
    advance!(distributed, 0.002, 2; velocity_method=:semi_lagrangian_2d)
    @test global_max(maximum(abs.(parent(distributed.fn) .-
        view(parent(reference.fn), range_local(distributed.fn)...)))) < 5e-13
    @test global_max(maximum(abs.(parent(distributed.E[1]) .-
        view(parent(reference.E[1]), range_local(distributed.E[1])...)))) < 5e-13
    d = diagnostics(distributed)
    @test d.time ≈ 0.004
    @test isfinite(d.gauss_residual)
    @test d.total_energy > 0
end
