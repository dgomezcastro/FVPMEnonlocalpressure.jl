using JLD2, Plots, LaTeXStrings, PrettyNumbers, Printf, Measures

simulation_name = "no-comparison"
data = load("figures/$simulation_name.jld2")

s, m, L, h, τ = data["s"], data["m"], data["L"], data["h"], data["tau"]
xs, ys, ts = data["xs"], data["ys"], data["ts"]
ρ1s, ρ2s = data["rho1"], data["rho2"]

# Caption data
τstring = sprint(io -> pretty_number(io, τ, backend=Val(:latex)))
hstring = sprint(io -> pretty_number(io, h, backend=Val(:latex)))
caption = "\$s=$s, m=$m, \\Omega = (-$L,$L)^2, h = $hstring, \\tau=$τstring\$"
open("figures/$simulation_name.tex", "w") do file
    write(file, caption)
end

j0 = argmin(abs.(ys))  # index of y = 0

ts_to_plot = [0.0, 1.0, 2.0, 5.0]
ns_to_plot = [argmin(abs.(ts .- t)) for t in ts_to_plot]

fonts = (guidefontsize=20, tickfontsize=15, legendfontsize=16)
# Colours of the surface plots: red where ρ₁ > ρ₂, blue where ρ₁ < ρ₂. The value Δ gets the
# colour of RdBu at sign(Δ)|Δ/a|^γ, with a = max|Δ|. With γ < 1, small values of Δ already
# get strong colours and are visible (e.g. 1% of the maximum gets 25% of the colour).
# GR colours a surface linearly over its z-range (ignoring clims), so the colour map is
# built for the z-range of each figure.
γ = 0.3
function colour_map(zlims, a; base=cgrad(:RdBu, rev=true))
    return cgrad([get(base, (sign(v) * (abs(v) / a)^γ + 1) / 2)
                  for v in range(zlims..., length=257)])
end

# Make the 3D plots larger. GR fits the whole bounding sphere of the 3D box in the plot
# area, which leaves empty space around the box. Plots.jl has no option for this, so we
# override its (one-line) `gr_set_projectiontype`, called right after `GR.setspace3d`, to
# replace GR's default orthographic projection, (-√3, √3)² in each direction, by one zoomed
# in by `zoom_3d` and moved down by `shift_3d` (so that the plot moves up).
zoom_3d = 1.3
shift_3d = 0.15
@eval Plots function gr_set_projectiontype(sp)
    GR.setprojectiontype(gr_projections[sp[:projection_type]])
    if isautop(sp) || isortho(sp)
        r = sqrt(3) / $zoom_3d
        GR.setorthographicprojection(-r, r, -r * (1 + $shift_3d), r * (1 - $shift_3d),
            -4sqrt(3), 4sqrt(3))
    end
end

# Bring the axis labels of the 3D plots closer to the axes. Plots.jl moves each label away
# from the midpoint of its axis by the size of the tick labels plus the height of the label
# itself, with no option to change it. This is a copy of `Plots.gr_label_axis_3d` in which
# that offset is multiplied by `label_offset_3d[letter]` (the original corresponds to 1). The
# z label is already close to its tick labels, so it is left as it is.
label_offset_3d = Dict(:x => 0.6, :y => 0.6, :z => 1.0)
@eval Plots function gr_label_axis_3d(sp, letter)
    ax = sp[get_attr_symbol(letter, :axis)]
    Plots.get_guide(ax) == "" && return
    letters = axes_letters(sp, letter)
    (amin, amax), (namin, namax), (famin, famax) = map(l -> axis_limits(sp, l), letters)
    n0, n1 = letter === :y ? (namax, namin) : (namin, namax)
    GR.savestate()
    gr_set_font(guidefont(ax), sp,
        halign=(:left, :hcenter, :right)[sign(ax[:rotation]) + 2],
        valign=ax[:mirror] ? :bottom : :top,
        rotation=ax[:rotation])
    ag = 0.5(amin + amax)
    ng = ax[:mirror] ? n1 : n0
    fg = ax[:mirror] ? famax : famin
    x, y = gr_w3tondc(sort_3d_axes(ag, ng, fg, letter)...)
    if letter in (:x, :y)
        h = gr_axis_height(sp, ax)
        x_offset = letter === :x ? -h : h
        y_offset = -h
    else
        x_offset = -0.03 - gr_axis_width(sp, ax)
        y_offset = 0
    end
    letter === :z && GR.setcharup(-1, 0)
    sgn = (ax[:mirror] ? -1 : 1) * $label_offset_3d[letter]
    gr_text(x + sgn * x_offset, y + sgn * y_offset, Plots.get_guide(ax))
    GR.restorestate()
end

# Tick step in {1, 2, 5} × 10^k giving about `target` intervals in an interval of length ℓ
function nice_step(ℓ; target=4)
    p = 10.0^floor(log10(ℓ / target))
    return p * first(filter(c -> c * p >= ℓ / target, [1, 2, 5, 10]))
end

# Round ticks printed with a fixed number of decimals, so that the tick labels
# (and hence the margins and axis labels) are the same in every figure and frame
fmt = v -> @sprintf("%.2f", v)

function snapshot(n)
    ρ1 = ρ1s[:, :, n]
    ρ2 = ρ2s[:, :, n]
    Δ = ρ1 - ρ2
    a = maximum(abs.(Δ))
    # z-range: the range of Δ with a small margin (not symmetric, Δ is mostly negative)
    zpad = 0.03 * (maximum(Δ) - minimum(Δ))
    zlims = (minimum(Δ) - zpad, maximum(Δ) + zpad)
    ylims = (0, 1.1 * maximum(ρ2[:, j0]))
    dz = nice_step(zlims[2] - zlims[1]; target=5)
    dy = nice_step(ylims[2])
    zticks = (ceil(zlims[1] / dz)*dz):dz:zlims[2]
    yticks = 0:dy:ylims[2]
    p1 = surface(xs, ys, Δ';
        c=colour_map(zlims, a), colorbar=false,
        xlabel=L"x", ylabel=L"y", zlabel=L"\rho_1 - \rho_2",
        xlims=(-L, L), ylims=(-L, L), zlims, zticks, zformatter=fmt,
        xticks=((-L):L:L), yticks=((-L):L:L),
        camera=(30, 25), fonts...)
    p2 = plot(; xlabel=L"x", xlims=(-L, L), ylims, yticks, yformatter=fmt,
        legend=:topright, fonts...)
    plot!(p2, xs, ρ2[:, j0], label=L"\rho_2(t,x,0)", linewidth=2)
    plot!(p2, xs, ρ1[:, j0], label=L"\rho_1(t,x,0)", linewidth=2)
    return plot(p1, p2; layout=grid(1, 2, widths=[0.48, 0.52]), size=(1000, 400),
        left_margin=4mm, bottom_margin=5mm, top_margin=1mm, right_margin=6mm)
end

for (t, n) in zip(ts_to_plot, ns_to_plot)
    savefig(snapshot(n), "figures/$simulation_name-t=$(round(ts[n], digits=3)).pdf")
end
