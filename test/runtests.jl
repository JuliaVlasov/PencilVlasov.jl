using PencilVlasov
using PencilArrays
using FFTW
using MPI
using LinearAlgebra: mul!, ldiv!
using Test

MPI.Initialized() || MPI.Init()
const COMM = MPI.COMM_WORLD
const NRANKS = MPI.Comm_size(COMM)
global_max(x) = MPI.Allreduce(x, max, COMM)
global_sum(x) = MPI.Allreduce(x, +, COMM)
include("../examples/energy_plot.jl")

@testset "Electric energy SVG" begin
    mktempdir() do dir
        path = joinpath(dir, "electric-energy.svg")
        write_electric_energy_plot(path, [0.0, 0.5, 1.0], [1e-2, 1e-3, 2e-4])
        svg = read(path, String)
        @test occursin("Landau damping: electric field energy", svg)
        @test occursin("Time (simulation units)", svg)
        @test occursin("Electric field energy", svg)
        @test occursin("logarithmic energy axis", svg)
        @test length(collect(eachmatch(r"<polyline\b", svg))) == 1
        @test_throws ArgumentError write_electric_energy_plot(path, [0.0], [1.0])
        @test_throws ArgumentError write_electric_energy_plot(path, [0.0, 0.0], [1.0, 2.0])
        @test_throws ArgumentError write_electric_energy_plot(path, [0.0, 1.0], [1.0, 0.0])
    end
end

@testset "PencilVlasov ($NRANKS ranks)" begin
    @testset "Mesh and validation" begin
        m = Mesh(7, 9, 10, 11; x=(-1, 5), y=(2, 10), vx=(-3, 5), vy=(-4, 6))
        @test size(m) == (7, 9, 10, 11)
        @test m.x1[1] == -1
        @test m.x1[end] ≈ 5 - m.dx1
        @test_throws ArgumentError Mesh(1, 9, 10, 11)
        @test_throws ArgumentError Mesh(7, 9, 10, 11; vx=(1, -1))
        @test_throws ArgumentError Mesh(7, 9, 10, 11; y=(0, Inf))
        @test_throws ArgumentError Vlasov(m; background_density=0)
        @test_throws ArgumentError Vlasov(m; neutrality_tol=-1)
        s = Vlasov(m)
        @test_throws ArgumentError initialize!(s, (x, y, v, w) -> NaN)
        @test_throws ArgumentError initialize!(s, (x, y, v, w) ->
            w == m.x4[end] ? NaN : 1)
        @test_throws ArgumentError initialize!(s, (x, y, v, w) -> 1im)
        @test_throws ArgumentError initialize!(s, (x, y, v, w) -> -1; normalize=true)
        @test_throws ArgumentError spatial_advection!(s, Inf)
        @test_throws ArgumentError advance!(s, 0.1, -1)
        @test_throws DimensionMismatch velocity_advection!(s, 0.1; ex=zeros(1, 1))
    end
    include("test_pencil_arrays.jl")
    include("test_poisson.jl")
    include("test_transport.jl")
    include("test_integration.jl")
end
