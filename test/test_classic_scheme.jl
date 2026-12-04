include(joinpath(@__DIR__, "..", "examples", "classic_scheme.jl"))

@testset "Classic moment-current TE example" begin
    mesh = Mesh3V(8, 9, 12, 12, 8)
    dt = 0.01
    equilibrium(x, y, vx, vy, vz) =
        (exp(-vx^2 / 2) - exp(-18)) * (exp(-vy^2 / 2) - exp(-18)) *
        cos(π * vz / 12)^2
    s = VlasovMaxwell(mesh)
    initialize!(s, equilibrium; normalize=true)
    w = valis_workspace(s, dt)
    original = copy(parent(s.fn))
    for _ in 1:3
        classic_step!(s, dt, w)
    end
    @test global_max(maximum(abs.(parent(s.fn) .- original))) < 2e-13
    @test s.time ≈ 0.03
    @test_throws ArgumentError classic_step!(s, dt / 2, w)

    reference = VlasovMaxwell(mesh; comm=MPI.COMM_SELF)
    distributed = VlasovMaxwell(mesh)
    perturbed(x, y, vx, vy, vz) =
        (1 + 0.04cos(x / 2) * cos(y / 2)) * equilibrium(x, y, vx, vy, vz)
    for solver in (reference, distributed)
        initialize!(solver, perturbed; normalize=true, magnetic=(0, 0, 0.3))
    end
    wr, wd = valis_workspace(reference, dt), valis_workspace(distributed, dt)
    for _ in 1:5
        classic_step!(reference, dt, wr)
        classic_step!(distributed, dt, wd)
    end
    @test global_max(maximum(abs.(parent(distributed.fn) .-
        view(parent(reference.fn), range_local(distributed.fn)...)))) < 5e-13
    for i in 1:3
        @test global_max(maximum(abs.(parent(distributed.E[i]) .-
            view(parent(reference.E[i]), range_local(distributed.E[i])...)))) < 5e-13
        @test global_max(maximum(abs.(parent(distributed.B[i]) .-
            view(parent(reference.B[i]), range_local(distributed.B[i])...)))) < 5e-13
    end
    @test diagnostics(distributed).gauss_residual > 1e-10
end
