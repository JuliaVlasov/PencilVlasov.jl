@testset "Uneven rectangular layouts and FFT round trips" begin
    m = Mesh(7, 9, 10, 11)
    s = Vlasov(m)
    f0(x, y, v, w) = x + 2y + 3v + 4w
    initialize!(s, f0)
    original = copy(parent(s.fn))
    @test size_global(s.fn) == size(m)
    @test range_local(s.fn)[1:3] == (1:7, 1:9, 1:10)
    @test range_local(s.ft)[3:4] == (1:10, 1:11)
    @test range_local(s.ft)[1:2] == range_local(s.poisson.density)
    transposexv!(s)
    f = global_view(s.ft)
    error = 0.0
    for I in CartesianIndices(f)
        i, j, k, l = Tuple(I)
        error = max(error, abs(f[I] - f0(m.x1[i], m.x2[j], m.x3[k], m.x4[l])))
    end
    @test global_max(error) == 0
    transposevx!(s)
    @test parent(s.fn) == original
    spatial_advection!(s, 0)
    @test global_max(maximum(abs.(parent(s.fn) .- original))) < 5e-14
    transposexv!(s)
    velocity_advection!(s, 0)
    transposevx!(s)
    @test global_max(maximum(abs.(parent(s.fn) .- original))) < 8e-14
    p = s.poisson
    for I in CartesianIndices(global_view(p.charge))
        global_view(p.charge)[I] = sin(I[1]) + cos(I[2])
    end
    original_field = copy(parent(p.charge))
    mul!(p.charge_hat, p.plan, p.charge)
    ldiv!(p.charge, p.plan, p.charge_hat)
    @test global_max(maximum(abs.(parent(p.charge) .- original_field))) < 2e-15
end
