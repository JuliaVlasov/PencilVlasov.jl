@testset "Distributed Poisson, axis modes and zero mode" begin
    m = Mesh(15, 18, 8, 9; x=(-1, 3π - 1), y=(0.3, 5π + 0.3))
    p = PoissonSolver(m)
    rho = global_view(p.density)
    ex, ey = global_view(p.ex), global_view(p.ey)
    for (mx, my) in ((1, 0), (0, 1), (2, 1))
        kx, ky = 2mx / 3, 2my / 5
        for I in CartesianIndices(rho)
            i, j = Tuple(I)
            theta = kx * (m.x1[i] - m.x1min) + ky * (m.x2[j] - m.x2min)
            rho[I] = 1 - 0.2cos(theta)
        end
        poisson!(p)
        error = 0.0
        for I in CartesianIndices(ex)
            i, j = Tuple(I)
            theta = kx * (m.x1[i] - m.x1min) + ky * (m.x2[j] - m.x2min)
            expected = 0.2sin(theta) / (kx^2 + ky^2)
            error = max(error, abs(ex[I] - kx * expected), abs(ey[I] - ky * expected))
        end
        @test global_max(error) < 2e-15
        @test global_max(maximum(abs.(imag.(parent(p.ex))))) == 0
    end
    fill!(p.density, 1)
    poisson!(p)
    @test global_max(maximum(abs, parent(p.ex))) == 0
    @test global_max(maximum(abs, parent(p.ey))) == 0
    fill!(p.density, 1.01)
    @test_throws ArgumentError poisson!(p)
    fill!(p.density, NaN)
    @test_throws ArgumentError poisson!(p)
    fill!(p.density, 1)
    if MPI.Comm_rank(COMM) == 0
        parent(p.density)[1] = NaN
    end
    @test_throws ArgumentError poisson!(p)
    fill!(p.density, 1 + 1im)
    @test_throws ArgumentError poisson!(p)
end

@testset "Serial charge interface" begin
    m = Mesh(32, 48, 4, 4)
    ex = zeros(ComplexF64, m.nx1, m.nx2)
    ey = similar(ex)
    rho = complex.(-2sin.(m.x1) .* cos.(m.x2'))
    poisson!(ex, ey, m, rho)
    @test maximum(abs.(ex .- cos.(m.x1) .* cos.(m.x2'))) < 4e-15
    @test maximum(abs.(ey .+ sin.(m.x1) .* sin.(m.x2'))) < 4e-15
    fill!(rho, 1)
    @test_throws ArgumentError poisson!(ex, ey, m, rho)
end
