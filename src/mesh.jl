export Mesh

"""

    Mesh(nx, ny, nvx, nvy; x=(0, 4pi), y=(0, 4pi), vx=(-6, 6), vy=(-6, 6))

Periodic, endpoint-excluding uniform grid in `(x, y, vx, vy)`.
The velocity domain must be large enough that the distribution is negligible
at its boundaries.

"""
struct Mesh

    nx1::Int
    nx2::Int
    nx3::Int
    nx4::Int
    x1::Vector{Float64}
    x2::Vector{Float64}
    x3::Vector{Float64}
    x4::Vector{Float64}
    dx1::Float64
    dx2::Float64
    dx3::Float64
    dx4::Float64
    x1min::Float64
    x1max::Float64
    x2min::Float64
    x2max::Float64
    x3min::Float64
    x3max::Float64
    x4min::Float64
    x4max::Float64

    function Mesh(nx1::Integer, nx2::Integer, nx3::Integer, nx4::Integer;
                  x=(0, 4π), y=(0, 4π), vx=(-6, 6), vy=(-6, 6))
        all(n -> n >= 2, (nx1, nx2, nx3, nx4)) ||
            throw(ArgumentError("each mesh dimension must have at least two points"))
        for bounds in (x, y, vx, vy)
            length(bounds) == 2 && all(isfinite, bounds) && bounds[1] < bounds[2] ||
                throw(ArgumentError("domain bounds must be finite increasing pairs"))
        end
        x1min, x1max = Float64.(x)
        x2min, x2max = Float64.(y)
        x3min, x3max = Float64.(vx)
        x4min, x4max = Float64.(vy)

        x1 = LinRange(x1min, x1max, nx1 + 1)[1:end-1] |> collect
        x2 = LinRange(x2min, x2max, nx2 + 1)[1:end-1] |> collect
        x3 = LinRange(x3min, x3max, nx3 + 1)[1:end-1] |> collect
        x4 = LinRange(x4min, x4max, nx4 + 1)[1:end-1] |> collect

        dx1 = (x1max - x1min) / nx1
        dx2 = (x2max - x2min) / nx2
        dx3 = (x3max - x3min) / nx3
        dx4 = (x4max - x4min) / nx4

        new(
            nx1,
            nx2,
            nx3,
            nx4,
            x1,
            x2,
            x3,
            x4,
            dx1,
            dx2,
            dx3,
            dx4,
            x1min,
            x1max,
            x2min,
            x2max,
            x3min,
            x3max,
            x4min,
            x4max,
        )

    end

end

Base.size(m::Mesh) = (m.nx1, m.nx2, m.nx3, m.nx4)

"""
    Mesh3V(nx, ny, nvx, nvy, nvz; x=(0, 4pi), y=(0, 4pi),
           vx=(-6, 6), vy=(-6, 6), vz=(-6, 6))

Periodic, endpoint-excluding uniform grid for a 2D3V Vlasov-Maxwell model.
All three velocity directions are periodic for transport and should be wide
enough that the distribution is negligible at their boundaries.
"""
struct Mesh3V
    nx::Int
    ny::Int
    nvx::Int
    nvy::Int
    nvz::Int
    x::Vector{Float64}
    y::Vector{Float64}
    vx::Vector{Float64}
    vy::Vector{Float64}
    vz::Vector{Float64}
    dx::Float64
    dy::Float64
    dvx::Float64
    dvy::Float64
    dvz::Float64
    xmin::Float64
    xmax::Float64
    ymin::Float64
    ymax::Float64
    vxmin::Float64
    vxmax::Float64
    vymin::Float64
    vymax::Float64
    vzmin::Float64
    vzmax::Float64
    function Mesh3V(nx::Integer, ny::Integer, nvx::Integer, nvy::Integer, nvz::Integer;
                    x=(0, 4π), y=(0, 4π), vx=(-6, 6), vy=(-6, 6), vz=(-6, 6))
        nx >= 2 && ny >= 2 ||
            throw(ArgumentError("spatial mesh dimensions must have at least two points"))
        all(n -> n >= 3, (nvx, nvy, nvz)) ||
            throw(ArgumentError("semi-Lagrangian velocity dimensions must have at least three points"))
        for bounds in (x, y, vx, vy, vz)
            length(bounds) == 2 && all(isfinite, bounds) && bounds[1] < bounds[2] ||
                throw(ArgumentError("domain bounds must be finite increasing pairs"))
        end
        xmin, xmax = Float64.(x)
        ymin, ymax = Float64.(y)
        vxmin, vxmax = Float64.(vx)
        vymin, vymax = Float64.(vy)
        vzmin, vzmax = Float64.(vz)
        grid(lo, hi, n) = collect(LinRange(lo, hi, n + 1)[1:end-1])
        new(nx, ny, nvx, nvy, nvz, grid(xmin, xmax, nx), grid(ymin, ymax, ny),
            grid(vxmin, vxmax, nvx), grid(vymin, vymax, nvy), grid(vzmin, vzmax, nvz),
            (xmax - xmin) / nx, (ymax - ymin) / ny,
            (vxmax - vxmin) / nvx, (vymax - vymin) / nvy, (vzmax - vzmin) / nvz,
            xmin, xmax, ymin, ymax, vxmin, vxmax, vymin, vymax, vzmin, vzmax)
    end
end

Base.size(m::Mesh3V) = (m.nx, m.ny, m.nvx, m.nvy, m.nvz)

function wavenumbers(n, lo, hi; derivative=false)
    k = collect(fftfreq(n, 2π * n / (hi - lo)))
    # Freeze the unpaired even-grid Nyquist mode to preserve Hermitian symmetry.
    derivative && iseven(n) && (k[n ÷ 2 + 1] = 0)
    k
end
