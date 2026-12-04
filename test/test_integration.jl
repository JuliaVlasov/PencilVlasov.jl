maxwellian(x, y, v, w) = exp(-(v^2 + w^2) / 2) / (2π)
perturbed(x, y, v, w) = (1 + 0.1cos(x / 2) * cos(y / 2)) * maxwellian(x, y, v, w)

@testset "Homogeneous equilibrium, conservation and diagnostics" begin
    s = Vlasov(Mesh(8, 9, 32, 31))
    initialize!(s, maxwellian; normalize=true)
    original = copy(parent(s.fn))
    d0 = diagnostics(s)
    advance!(s, 0.1, 3)
    d = diagnostics(s)
    @test d.time ≈ 0.3
    @test global_max(maximum(abs.(parent(s.fn) .- original))) < 2e-15
    @test d.mass ≈ d0.mass rtol=2e-14
    @test d.total_energy ≈ d0.total_energy rtol=2e-14
    @test d.electric_energy < 1e-25
    @test d.velocity_boundary_ratio < 1e-6
    @test d.minimum_f > -1e-15
    @test d.mass ≈ (4π)^2 rtol=2e-14
    @test size_global(compute_charge(s)) == (8, 9)
end

@testset "One-rank versus distributed nonlinear evolution" begin
    m = Mesh(9, 11, 16, 17)
    s = Vlasov(m)
    reference = Vlasov(m; comm=MPI.COMM_SELF)
    initialize!(s, perturbed; normalize=true)
    initialize!(reference, perturbed; normalize=true)
    advance!(s, 0.03, 4)
    advance!(reference, 0.03, 4)
    expected = view(parent(reference.fn), range_local(s.fn)...)
    @test global_max(maximum(abs.(parent(s.fn) .- expected))) < 3e-14
    d, dr = diagnostics(s), diagnostics(reference)
    @test d.mass ≈ dr.mass rtol=3e-14
    @test d.total_energy ≈ dr.total_energy rtol=3e-14
    @test d.momentum[1] ≈ dr.momentum[1] atol=2e-12
    @test d.momentum[2] ≈ dr.momentum[2] atol=2e-12
    expected_ex = view(parent(reference.poisson.ex), range_local(s.poisson.ex)...)
    @test global_max(maximum(abs.(parent(s.poisson.ex) .- expected_ex))) < 1e-14
end

@testset "Fixed-final-time Strang refinement" begin
    m = Mesh(12, 10, 32, 30)
    s = Vlasov(m)
    snapshots = Array{ComplexF64,4}[]
    energies = Float64[]
    initial_energy = initial_mass = 0.0
    for nsteps in (4, 8, 16, 64)
        initialize!(s, perturbed; normalize=true)
        d0 = diagnostics(s)
        initial_energy, initial_mass = d0.total_energy, d0.mass
        advance!(s, 0.4 / nsteps, nsteps)
        push!(snapshots, copy(parent(s.fn)))
        d = diagnostics(s)
        push!(energies, d.total_energy)
        @test d.time ≈ 0.4
        @test d.mass ≈ initial_mass rtol=4e-14
        @test d.velocity_boundary_ratio < 2e-6
    end
    errors = [sqrt(global_sum(sum(abs2, a .- snapshots[end]))) for a in snapshots[1:3]]
    ratios = errors[1:2] ./ errors[2:3]
    if MPI.Comm_rank(COMM) == 0
        @info "Strang refinement" ranks=NRANKS errors=Tuple(errors) ratios=Tuple(ratios)
    end
    @test all(3.5 .< ratios .< 5.5)
    @test abs(energies[end] - initial_energy) / initial_energy < 2e-7
    @test abs(energies[3] - initial_energy) < abs(energies[1] - initial_energy)
end
