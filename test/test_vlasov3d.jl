include(joinpath(@__DIR__, "..", "examples", "two_stream_3d3v.jl"))

@testset "3D3V Vlasov-Poisson" begin
    bounds = ((0, 10π), (0, 10π), (0, 10π),
              (-10, 10), (-10, 10), (-10, 10))
    m = Mesh3D3V((5, 6, 7, 7, 8, 9); bounds)
    background = two_stream_background(m)
    s = Vlasov3D3V(m; background_density=background)
    reference = Vlasov3D3V(m; comm=MPI.COMM_SELF, background_density=background)
    initialize!(s, two_stream_initial)
    initialize!(reference, two_stream_initial)
    original = copy(parent(s.fn))
    transposexv!(s)
    transposevx!(s)
    @test parent(s.fn) == original

    d0 = diagnostics(s)
    @test d0.mass ≈ background * (10π)^3 rtol=2e-13
    field_error = 0.0
    for axis in 1:3
        field = global_view(s.poisson.electric[axis])
        for I in CartesianIndices(field)
            expected = -background * TWO_STREAM_ALPHA / TWO_STREAM_K *
                       sin(TWO_STREAM_K * m.axes[axis][I[axis]])
            field_error = max(field_error, abs(real(field[I]) - expected))
        end
    end
    @test global_max(field_error) < 3e-14
    expected_energy = 3 * (10π)^3 / 4 *
                      (background * TWO_STREAM_ALPHA / TWO_STREAM_K)^2
    @test d0.electric_energy ≈ expected_energy rtol=2e-12

    for _ in 1:3
        step!(s, 1 / 16)
        step!(reference, 1 / 16)
    end
    expected = view(parent(reference.fn), range_local(s.fn)...)
    @test global_max(maximum(abs.(parent(s.fn) .- expected))) < 5e-14
    d = diagnostics(s)
    dr = diagnostics(reference)
    @test d.time == 3 / 16
    @test d.mass ≈ d0.mass rtol=2e-13
    @test d.electric_energy ≈ dr.electric_energy rtol=2e-12

    @test two_stream_initial(0, 0, 0, 0, TWO_STREAM_V0, 0) >
          two_stream_initial(0, 0, 0, TWO_STREAM_V0, 0, 0)
    @test TWO_STREAM_K * TWO_STREAM_LENGTH ≈ 2π
    @test (two_stream_options(String[]).nx, two_stream_options(String[]).nv) == (8, 16)
end

@testset "3D3V periodic spline translations" begin
    m = Mesh3D3V((8, 7, 6, 7, 8, 9);
                 bounds=((0, 2π), (0, 2π), (0, 2π),
                         (0, 2π), (0, 2π), (0, 2π)))
    s = Vlasov3D3V(m)
    for a in 1:3
        initialize!(s, (x, y, z, u, v, w) -> 1 + 0.1cos((x, y, z)[a]))
        PencilVlasov.transport3d_axis!(s, a, 0.04, true)
        f = global_view(s.fn)
        error = maximum(CartesianIndices(f)) do I
            expected = 1 + 0.1cos(m.axes[a][I[a]] - 0.04 * m.axes[a + 3][I[a + 3]])
            abs(f[I] - expected)
        end
        @test global_max(error) < 5e-4
    end
    for a in 1:3
        initialize!(s, (x, y, z, u, v, w) -> 1 + 0.1cos((u, v, w)[a]))
        transposexv!(s)
        fill!(s.poisson.electric[a], 0.3)
        PencilVlasov.transport3d_axis!(s, a + 3, 0.04, false)
        f = global_view(s.ft)
        error = maximum(CartesianIndices(f)) do I
            expected = 1 + 0.1cos(m.axes[a + 3][I[a + 3]] + 0.04 * 0.3)
            abs(f[I] - expected)
        end
        @test global_max(error) < 5e-5
    end
end
