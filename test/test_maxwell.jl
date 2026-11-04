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
    advance!(reference, 0.002, 2)
    advance!(distributed, 0.002, 2)
    @test global_max(maximum(abs.(parent(distributed.fn) .-
        view(parent(reference.fn), range_local(distributed.fn)...)))) < 5e-13
    @test global_max(maximum(abs.(parent(distributed.E[1]) .-
        view(parent(reference.E[1]), range_local(distributed.E[1])...)))) < 5e-13
    d = diagnostics(distributed)
    @test d.time ≈ 0.004
    @test isfinite(d.gauss_residual)
    @test d.total_energy > 0
end
