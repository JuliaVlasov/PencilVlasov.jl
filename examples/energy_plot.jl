function write_electric_energy_plot(path, times, energies)
    length(times) == length(energies) >= 2 ||
        throw(ArgumentError("provide at least two matching time and energy samples"))
    all(isfinite, times) && all(diff(times) .> 0) ||
        throw(ArgumentError("sample times must be finite and strictly increasing"))
    all(e -> isfinite(e) && e > 0, energies) ||
        throw(ArgumentError("electric energies must be finite and positive for a log plot"))

    width, height = 900, 560
    left, right, top, bottom = 105, 855, 70, 465
    xlo, xhi = first(times), last(times)
    loglo = floor(Int, log10(minimum(energies)))
    loghi = ceil(Int, log10(maximum(energies)))
    loghi == loglo && (loghi += 1)
    xpixel(t) = left + (t - xlo) / (xhi - xlo) * (right - left)
    ypixel(e) = bottom - (log10(e) - loglo) / (loghi - loglo) * (bottom - top)
    point_string(t, e) = "$(round(xpixel(t); digits=2)),$(round(ypixel(e); digits=2))"
    points = join(point_string.(times, energies), " ")

    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$width" height="$height" viewBox="0 0 $width $height">""")
        println(io, """<rect width="100%" height="100%" fill="white"/>""")
        println(io, """<text x="$(width ÷ 2)" y="32" text-anchor="middle" font-family="sans-serif" font-size="21" font-weight="bold">Landau damping: electric field energy</text>""")
        println(io, """<text x="$(width ÷ 2)" y="54" text-anchor="middle" font-family="sans-serif" font-size="13" fill="#555">2D periodic electrostatic field; logarithmic energy axis</text>""")

        for exponent in loglo:loghi
            y = ypixel(10.0^exponent)
            println(io, """<line x1="$left" y1="$y" x2="$right" y2="$y" stroke="#dddddd"/>""")
            println(io, """<text x="$(left - 12)" y="$(y + 5)" text-anchor="end" font-family="sans-serif" font-size="13">10^$exponent</text>""")
        end
        for tick in range(xlo, xhi; length=6)
            x = xpixel(tick)
            label = round(tick; digits=2)
            println(io, """<line x1="$x" y1="$top" x2="$x" y2="$bottom" stroke="#eeeeee"/>""")
            println(io, """<text x="$x" y="$(bottom + 24)" text-anchor="middle" font-family="sans-serif" font-size="13">$label</text>""")
        end

        println(io, """<line x1="$left" y1="$bottom" x2="$right" y2="$bottom" stroke="#222" stroke-width="1.5"/>""")
        println(io, """<line x1="$left" y1="$top" x2="$left" y2="$bottom" stroke="#222" stroke-width="1.5"/>""")
        println(io, """<polyline fill="none" stroke="#1769aa" stroke-width="2.5" stroke-linejoin="round" stroke-linecap="round" points="$points"/>""")
        println(io, """<text x="$(width ÷ 2)" y="$(height - 24)" text-anchor="middle" font-family="sans-serif" font-size="16">Time (simulation units)</text>""")
        println(io, """<text x="25" y="$(height ÷ 2)" text-anchor="middle" font-family="sans-serif" font-size="16" transform="rotate(-90 25 $(height ÷ 2))">Electric field energy, 1/2 integral |E|^2 dx dy</text>""")
        println(io, "</svg>")
    end
    path
end
