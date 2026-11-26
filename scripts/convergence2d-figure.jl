using JLD2, Plots, LaTeXStrings, ColorSchemes, Printf, PrettyNumbers
# ss = [0.999, 0.875, 0.75, 0.625, 0.5, 0.375, 0.25, 0.125, 0.05]
ss = [0.999, 0.75, 0.5, 0.25, 0.05]

simulation_name = "convergence-d=2"

data = load("figures/convergence-d=2-s=$(ss[1]).jld2")
T = data["T"]
L = data["L"]
τ = data["tau"]
τstring = sprint(io -> pretty_number(io, τ, backend=Val(:latex)))
title = "\$m=2, \\Omega = (-$L,$L)^2, T=$T, \\tau=$τstring\$"
open("figures/$simulation_name.tex", "w") do file
    write(file, title)
end

size = (600, 400)
# p1 = plot(xscale=:log10,
#     yscale=:log10, xlabel=L"h",
#     ylabel=latexstring("\$L^1_{x,t}\$ absolute error"),
#     titlefontsize=18,
#     guidefontsize=18,
#     tickfontsize=16,
#     legendfontsize=16,
#     legend=:bottomright, size=size)
p2 = plot(xscale=:log10,
    yscale=:log10, xlabel=L"h",
    ylabel=latexstring("\$L^1_{x,t}\$ relative error"),
    titlefontsize=18,
    guidefontsize=18,
    tickfontsize=16,
    legendfontsize=16,
    legend=:bottomright, size=size)
# p3 = plot(xscale=:log10,
#     yscale=:log10, xlabel=L"h",
#     ylabel=latexstring("\$L^1_x\$ absolute error at \$t=T\$"),
#     titlefontsize=18,
#     guidefontsize=18,
#     tickfontsize=16,
#     legendfontsize=16,
#     legend=:bottomright, size=size)
p4 = plot(xscale=:log10,
    yscale=:log10, xlabel=L"h",
    ylabel=latexstring("\$L^1_x\$ relative error at \$t=T\$"),
    titlefontsize=18,
    guidefontsize=18,
    tickfontsize=16,
    legendfontsize=16,
    legend=:bottomright, size=size)


colors = cgrad(:viridis)

# Make the legend markers and lines look like those in the plot (GR backend).
# In the legend, GR multiplies the line width by legendfontsize / 8, and the marker size
# and stroke by 0.8 * legendfontsize / (markersize + 0.5 * markerstrokewidth), and then
# caps the marker size (≈ 2.44 here, smaller than the default 4). The legend entries are
# therefore drawn by invisible series with compensated attributes, and the cap is raised
# so that legend circles have the default size 4.
legendfontsize = 16
legend_linewidth = 8 / legendfontsize                        # → legend line width 1
legend_markerstrokewidth = 4 / (0.8 * legendfontsize - 0.5)  # → legend stroke width 1
Plots.gr_legend_marker_to_line_factor[] = 2.0 * 4 / 2.44     # → legend marker size 4

M = length(ss)
colors = cgrad(:viridis)
for (i, s) in enumerate(ss)
    data = load("figures/convergence-d=2-s=$s.jld2")
    hs = data["hs"]
    errs = data["errs"]
    τ = data["tau"]

    L1errs_spacetime = [errs[i][1] for i in eachindex(errs)]
    L1errs_spacetime_rel_errors = [errs[i][1] / errs[i][2] for i in eachindex(errs)]
    L1errs_finaltime = [errs[i][3] for i in eachindex(errs)]
    L1errs_finaltime_relative = [errs[i][3]/errs[i][4] for i in eachindex(errs)]

    # Colour determined by s (not by its index), so that it is the same in d=1 and d=2
    color = get(colors, 1 - s)

    @show τ

    # Observed convergence rate r from the last two refinements, so that err ≈ C h^r.
    # Relative errors share the rate of the corresponding absolute errors.
    rate(e) = log2(e[end] / e[end-1]) / log2(hs[end] / hs[end-1])
    r_spacetime = rate(L1errs_spacetime)
    r_finaltime = rate(L1errs_finaltime)

    for (p, e, r) in (# (p1, L1errs_spacetime, r_spacetime),
        (p2, L1errs_spacetime_rel_errors, r_spacetime),
        # (p3, L1errs_finaltime, r_finaltime),
        (p4, L1errs_finaltime_relative, r_finaltime))
        # Data (solid, markers) and fitted C h^r (dashed) share a single legend entry
        # Fixed number of decimals so that all labels have the same width and the r's align
        label = latexstring(@sprintf("\$s=%.3f,\\; r=%.2f\$", s, r))
        plot!(p, hs, e, marker=:circle, label="", color=color)
        # Invisible series carrying the legend entry, with the corrected marker stroke
        plot!(p, [NaN], [NaN], marker=:circle, markerstrokewidth=legend_markerstrokewidth,
            linewidth=legend_linewidth, label=label, color=color)
        c = e[end] / hs[end]^r
        plot!(p, hs, c * hs .^ r, label="", color=color, line=:dash)
    end

end
ylims!(p2, 10^-(3.5), 10^(-0.25))
ylims!(p4, 10^-(3.5), 10^(-0.25))


# savefig(p1, "figures/convergence-d=2-abserr-spacetime.pdf")
savefig(p2, "figures/convergence-d=2-relerr-spacetime.pdf")
# savefig(p3, "figures/convergence-d=2-abserr-finaltime.pdf")
savefig(p4, "figures/convergence-d=2-relerr-finaltime.pdf")