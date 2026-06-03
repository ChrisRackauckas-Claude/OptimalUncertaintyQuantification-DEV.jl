module WindPathPlanning

using GeometryBasics
using Makie, GLMakie, CairoMakie

"""
    circ(p0, θ0, r, θ)

Return the point reached from `p0` after following one circular path segment
with initial heading `θ0`, signed turn radius `r`, and turn angle `θ`.
"""
function circ(p0, θ0, r, θ)
    return Point2f(
        p0[1] + r * (sin(θ0 + θ) - sin(θ0)),
        p0[2] + r * (-cos(θ0 + θ) + cos(θ0))
    )
end

"""
    line(p0, θ0, s)

Return the point reached from `p0` after moving a straight-line distance `s`
along heading `θ0`.
"""
function line(p0, θ0, s)
    return Point2f(p0 + s * [cos(θ0), sin(θ0)])
end

"""
    circ_center(p, r, θ)

Return the center of the turn circle tangent to point `p` with signed radius
`r` and path heading `θ`.
"""
function circ_center(p, r, θ)
    return Point2f(
        p[1] - r * sin(θ),
        p[2] + r * cos(θ)
    )
end

"""
    endpoint(r, Δθ, p0, θ0)

Apply the existing circular-segment recursion and return the endpoint reached
from `p0` and `θ0` after the supplied radii and heading changes.
"""
function endpoint(r, Δθ, p0, θ0)
    N = length(r)
    p = fill(p0, N + 1)
    θ = vcat(θ0, θ0 .+ cumsum(Δθ))
    for i in 1:N
        p[i+1] = circ(p[i], θ[i], r[i], Δθ[i])
    end
    return p[end]
end

"""
    curve_lazy(s, r, Δs, p0, θ0)

Evaluate the existing lazy path construction at arc length `s` by truncating
the segment list and returning the endpoint of that partial curve.
"""
function curve_lazy(s, r, Δs, p0, θ0)
    Δθ = Δs ./ r
    cs = vcat(0, cumsum(Δs))
    ix = findfirst(s .<= cs) - 1
    Δθi = (s - cs[ix]) / r[ix]
    Δθ_sub = vcat(Δθ[1:ix-1], Δθi)
    r_sub = @view r[1:ix]
    return endpoint(r_sub, Δθ_sub, p0, θ0)
end

"""
    curve_semilazy(s, r, Δs, p0, θ0)

Evaluate the existing semi-lazy path construction at arc length `s` after
precomputing all segment junctions and headings.
"""
function curve_semilazy(s, r, Δs, p0, θ0)
    N = length(r)
    Δθ = Δs ./ r
    cs = vcat(0, cumsum(Δs))
    θ = vcat(θ0, θ0 .+ cumsum(Δθ))

    p = fill(p0, N + 1)
    for i in 1:N
        p[i+1] = circ(p[i], θ[i], r[i], Δθ[i])
    end

    ix = findfirst(s .<= cs) - 1
    Δθi = (s - cs[ix]) / r[ix]
    return circ(p[ix], θ[ix], r[ix], Δθi)
end

"""
    junctions(r, Δs, p0, θ0)

Return the path junction points for each piecewise circular segment, preserving
the original straight-segment handling for `Inf` radii.
"""
function junctions(r, Δs, p0, θ0)
    N = length(r)
    Δθ = Δs ./ r
    θ = vcat(θ0, θ0 .+ cumsum(Δθ))

    p = fill(p0, N + 1)
    for i in 1:N
        if r[i] == Inf
            p[i+1] = line(p[i], θ[i], Δs[i])
        else
            p[i+1] = circ(p[i], θ[i], r[i], Δθ[i])
        end
    end

    return p
end

"""
    point_on_curve(r, cs, θ, p, s)

Return the point on one active segment at arc length `s`, using the original
straight-line branch when the segment radius is `Inf`.
"""
function point_on_curve(r, cs, θ, p, s)
    if r == Inf
        Δsi = s - cs
        return line(p, θ, Δsi)
    else
        Δθi = (s - cs) / r
        return circ(p, θ, r, Δθi)
    end
end

"""
    heading_on_curve(r, cs, θ, p, s)

Return the heading on one active segment at arc length `s`, preserving constant
heading for straight-line `Inf` radius segments.
"""
function heading_on_curve(r, cs, θ, p, s)
    if r == Inf
        return θ
    else
        Δθi = (s - cs) / r
        return θ + Δθi
    end
end

"""
    generate_general(r, Δs, p0, θ0, fun; r_term=1.0)

Precompute path junctions and headings, then return the existing callback that
evaluates `fun` on the active segment or terminal loiter segment.
"""
function generate_general(r, Δs, p0, θ0, fun; r_term=1.0)
    p = junctions(r, Δs, p0, θ0)
    Δθ = Δs ./ r
    cs = vcat(0, cumsum(Δs))
    θ = vcat(θ0, θ0 .+ cumsum(Δθ))

    # return a callback where user specifies distance along curve and callback returns the function value associated with that length
    return s -> begin
        if s < cs[end]
            ix = findfirst(s .< cs) - 1
            return fun(r[ix], cs[ix], θ[ix], p[ix], s)
        else  # terminal turn circle
            return fun(r_term, cs[end], θ[end], p[end], s)
        end
    end
end

"""
    generate_curve(r, Δs, p0, θ0; r_term=1.0)

Return the existing path-position callback for a piecewise circular path and
terminal loiter radius `r_term`.
"""
function generate_curve(r, Δs, p0, θ0; r_term=1.0)
    return generate_general(r, Δs, p0, θ0, point_on_curve; r_term=r_term)
end

"""
    generate_heading(r, Δs, p0, θ0; r_term=1.0)

Return the existing path-heading callback for a piecewise circular path and
terminal loiter radius `r_term`.
"""
function generate_heading(r, Δs, p0, θ0; r_term=1.0)
    return generate_general(r, Δs, p0, θ0, heading_on_curve; r_term=r_term)
end

"""
    generate_speed(r, Δs, p0, θ0, v̄, w̄, θw; r_term=1.0)

Return the existing ground-speed callback along the generated path for aircraft
airspeed `v̄`, wind speed `w̄`, and wind direction `θw`.
"""
function generate_speed(r, Δs, p0, θ0, v̄, w̄, θw; r_term=1.0)
    θ_of_s = generate_heading(r, Δs, p0, θ0; r_term=r_term)
    return s -> begin
        θ = θ_of_s(s)
        return w̄ * cos(θw - θ) + √(v̄^2 - w̄^2 * sin(θw - θ)^2)
    end
end

"""
    plot_piecewise_circular_curve(r, Δs, p0, θ0)

Plot the existing piecewise circular path construction, including junctions,
turn centers, finite-radius arcs, straight segments, and radius connectors.
"""
function plot_piecewise_circular_curve(r, Δs, p0, θ0)
    N = length(r)
    Δθ = Δs ./ r
    θ = vcat(θ0, θ0 .+ cumsum(Δθ))
    p = junctions(r, Δs, p0, θ0)
    centers = map(zip(p[1:end-1], r, θ[1:end-1])) do (p, r, θ)
        if r !== Inf
            circ_center(p, r, θ)
        else
            p
        end
    end


    f, a, plt = scatter(p; color=:black, axis=(; aspect=DataAspect()))
    scatter!(centers; color=:red, markersize=3)
    for i in 1:N
        if r[i] !== Inf
            arc!(centers[i], r[i], θ[i] - π / 2, θ[i+1] - π / 2; color=:black, linewidth=1.0)
        else
            lines!([p[i], p[i+1]]; color=:black, linewidth=0.5)
        end
        lines!([p[i], centers[i]]; color=:red, linewidth=0.1)
    end

    return f
end

"""
    show_or_save(fname, fig; save=false)

Use the existing display-or-save helper for generated figures, activating
CairoMakie when saving and GLMakie when returning an interactive figure.
"""
function show_or_save(fname, fig; save=false)
    if save
        CairoMakie.activate!()
        save(fname, fig)
    else
        GLMakie.activate!()
        fig
    end
end

"""
    notebooksdir(args...)

Return a path under the package-local `notebooks` directory, replacing the old
Dr. Watson `projectdir("notebooks", ...)` lookup.
"""
notebooksdir(args...) = normpath(joinpath(@__DIR__, "..", "notebooks", args...))

export circ, line, circ_center, junctions
export curve_lazy, curve_semilazy
export generate_curve, generate_heading, generate_speed
export plot_piecewise_circular_curve
export show_or_save, notebooksdir

end # module WindPathPlanning
