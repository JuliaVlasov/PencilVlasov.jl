include(joinpath(@__DIR__, "..", "examples", "strong_landau_2d2v.jl"))

@testset "Strong Landau benchmark setup" begin
    config = parse_strong_landau_args(String[])
    @test (config.nx, config.nv) == (32, 128)
    @test config.dt == 1 / 16
    @test config.final_time == 50
    @test config.nsteps == 800

    mesh = Mesh(8, 8, 16, 16; x=(0, 4π), y=(0, 4π),
                vx=(-10, 10), vy=(-10, 10))
    @test strong_landau_initial(0, 0, 0, 0) ≈ 1 / π
    @test strong_landau_initial(2π, 2π, 0, 0) == 0
    background = strong_landau_background(mesh)
    solver = Vlasov(mesh; background_density=background)
    initialize!(solver, strong_landau_initial)
    d = diagnostics(solver)
    @test d.mass ≈ (4π)^2 * background rtol=2e-14
    @test isfinite(d.electric_energy) && d.electric_energy > 0
end
