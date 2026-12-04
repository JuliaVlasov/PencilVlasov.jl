@testset "Analytic spatial translations and reversibility" begin
    m = Mesh(9, 11, 10, 13; x=(-0.7, 2π - 0.7), y=(0.2, 4π + 0.2),
             vx=(-3, 4), vy=(-4, 6))
    s = Vlasov(m)
    f0(x, y, v, w) = (1 + 0.2cos(2(x - m.x1min) + (y - m.x2min) / 2)) *
                     (1 + 0.1cos(2π * (v - m.x3min) / 7))
    initialize!(s, f0)
    original = copy(parent(s.fn))
    dt = 0.137
    spatial_advection!(s, dt)
    f = global_view(s.fn)
    error = 0.0
    for I in CartesianIndices(f)
        i, j, k, l = Tuple(I)
        x, y, v, w = m.x1[i], m.x2[j], m.x3[k], m.x4[l]
        error = max(error, abs(f[I] - f0(x - dt * v, y - dt * w, v, w)))
    end
    @test global_max(error) < 3e-15
    spatial_advection!(s, -dt)
    @test global_max(maximum(abs.(parent(s.fn) .- original))) < 3e-15
end

@testset "Analytic velocity translations with spatially varying fields" begin
    m = Mesh(9, 11, 13, 15; vx=(-3, 4), vy=(-4, 6))
    s = Vlasov(m)
    f0(x, y, v, w) = (1 + 0.1cos(x / 2)) *
                     (1 + 0.2cos(4π * (v + 3) / 7 + 2π * (w + 4) / 10))
    initialize!(s, f0)
    original = copy(parent(s.fn))
    ex0(x, y) = 0.3 + 0.2sin(x / 2) * cos(y / 2)
    ey0(x, y) = -0.2 + 0.1cos(x / 2) * sin(y / 2)
    ex, ey = global_view(s.poisson.ex), global_view(s.poisson.ey)
    for I in CartesianIndices(ex)
        i, j = Tuple(I)
        ex[I], ey[I] = ex0(m.x1[i], m.x2[j]), ey0(m.x1[i], m.x2[j])
    end
    dt = 0.21
    transposexv!(s)
    density_before = copy(parent(compute_charge!(s)))
    velocity_advection!(s, dt)
    density_error = global_max(maximum(abs.(parent(compute_charge!(s)) .- density_before)))
    @test density_error / global_max(maximum(abs, density_before)) < 5e-15
    f = global_view(s.ft)
    error = 0.0
    for I in CartesianIndices(f)
        i, j, k, l = Tuple(I)
        x, y, v, w = m.x1[i], m.x2[j], m.x3[k], m.x4[l]
        expected = f0(x, y, v + dt * ex0(x, y), w + dt * ey0(x, y))
        error = max(error, abs(f[I] - expected))
    end
    @test global_max(error) < 3e-15
    velocity_advection!(s, -dt)
    transposevx!(s)
    @test global_max(maximum(abs.(parent(s.fn) .- original))) < 3e-15
    fill!(s.poisson.ex, NaN)
    @test_throws ArgumentError velocity_advection!(s, dt)
end

@testset "Even-grid Nyquist convention" begin
    m = Mesh(8, 10, 12, 14)
    s = Vlasov(m)
    f0(x, y, v, w) = cos(4x / 2) * cos(5y / 2) *
                     cos(6 * 2π * (v + 6) / 12) * cos(7 * 2π * (w + 6) / 12)
    initialize!(s, f0)
    original = copy(parent(s.fn))
    spatial_advection!(s, 0.23)
    transposexv!(s)
    fill!(s.poisson.ex, 0.3)
    fill!(s.poisson.ey, -0.4)
    velocity_advection!(s, 0.17)
    transposevx!(s)
    @test global_max(maximum(abs.(parent(s.fn) .- original))) < 4e-15
    @test maximum(abs, imag.(parent(s.fn))) == 0
    p = s.poisson
    n = global_view(p.density)
    for I in CartesianIndices(n)
        n[I] = 1 + 0.1 * (-1.0)^(I[1] - 1)
    end
    poisson!(p)
    @test global_max(maximum(abs, parent(p.ex))) < 1e-15
    @test global_max(maximum(abs, parent(p.ey))) < 1e-15
end

@testset "Periodic cubic semi-Lagrangian advections" begin
    m = Mesh(17, 19, 13, 15; x=(-0.7, 2π - 0.7), y=(0.2, 2π + 0.2),
             vx=(-3, 4), vy=(-4, 6))
    f0(x, y, v, w) = (1 + 0.2cos(2(x - m.x1min) + y - m.x2min)) *
                     (1 + 0.1cos(2π * (v - m.x3min) / 7 +
                                 2π * (w - m.x4min) / 10))
    dt = 0.137

    s = Vlasov(m)
    initialize!(s, f0)
    spatial_advection!(s, dt; method=:semi_lagrangian)
    f = global_view(s.fn)
    error = 0.0
    for I in CartesianIndices(f)
        i, j, k, l = Tuple(I)
        expected = f0(m.x1[i] - dt * m.x3[k], m.x2[j] - dt * m.x4[l],
                      m.x3[k], m.x4[l])
        error = max(error, abs(f[I] - expected))
    end
    @test global_max(error) < 3e-3

    spectral = Vlasov(m)
    initialize!(spectral, f0)
    explicit_spectral = Vlasov(m)
    initialize!(explicit_spectral, f0)
    spatial_advection!(spectral, dt)
    spatial_advection!(explicit_spectral, dt; method=:spectral)
    @test parent(spectral.fn) == parent(explicit_spectral.fn)
    @test_throws ArgumentError spatial_advection!(s, dt; method=:unknown)

    initialize!(s, f0)
    transposexv!(s)
    fill!(s.poisson.ex, 1.7)
    fill!(s.poisson.ey, -1.2)
    velocity_dt = 1.1
    velocity_advection!(s, velocity_dt; method=:semi_lagrangian)
    f = global_view(s.ft)
    error = 0.0
    for I in CartesianIndices(f)
        i, j, k, l = Tuple(I)
        expected = f0(m.x1[i], m.x2[j], m.x3[k] + velocity_dt * 1.7,
                      m.x4[l] - velocity_dt * 1.2)
        error = max(error, abs(f[I] - expected))
    end
    @test global_max(error) < 3e-3

    default_velocity = Vlasov(m)
    initialize!(default_velocity, f0)
    transposexv!(default_velocity)
    fill!(default_velocity.poisson.ex, 1.7)
    fill!(default_velocity.poisson.ey, -1.2)
    explicit_spectral = Vlasov(m)
    initialize!(explicit_spectral, f0)
    transposexv!(explicit_spectral)
    fill!(explicit_spectral.poisson.ex, 1.7)
    fill!(explicit_spectral.poisson.ey, -1.2)
    velocity_advection!(default_velocity, 0.03)
    velocity_advection!(explicit_spectral, 0.03; method=:spectral)
    @test parent(default_velocity.ft) == parent(explicit_spectral.ft)
    @test_throws ArgumentError velocity_advection!(s, 0.1; method=:unknown)
end
