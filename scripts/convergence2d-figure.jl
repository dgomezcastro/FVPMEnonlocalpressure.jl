using JLD2, Plots, LaTeXStrings, ColorSchemes, PrettyNumbers
# ss = [0.999, 0.875, 0.75, 0.625, 0.5, 0.375, 0.25, 0.125, 0.05]
ss = [0.999, 0.75, 0.5, 0.25, 0.05]

data = load("figures/convergence-d=2-s=$(ss[1]).jld2")
T = data["T"]
L = data["L"]
τ = data["tau"]
τstring = sprint(io -> pretty_number(io, τ, backend=Val(:latex)))
title = latexstring("\$m=2, \\Omega = (-$L,$L)^2, T=$T\$\n\$\\tau=$τstring\$")
size = (600, 600)
p1 = plot(xscale=:log10,
    yscale=:log10, xlabel=L"h",
    ylabel=latexstring("\$L^1 ((0,T) \\times \\Omega)\$ absolute error"),
    title=title,
    titlefontsize=18,
    guidefontsize=18,
    tickfontsize=16,
    legendfontsize=12,
    legend=:bottomright, size=size)
p2 = plot(xscale=:log10,
    yscale=:log10, xlabel=L"h",
    ylabel=latexstring("\$L^1 ((0,T) \\times \\Omega)\$ relative error"),
    title=title,
    titlefontsize=18,
    guidefontsize=18,
    tickfontsize=16,
    legendfontsize=12,
    legend=:bottomright, size=size)
p3 = plot(xscale=:log10,
    yscale=:log10, xlabel=L"h",
    ylabel=latexstring("\$||\\rho_h(T) - \\rho(T)||_{L^\\infty(\\Omega)}\$"),
    title=title,
    titlefontsize=18,
    guidefontsize=18,
    tickfontsize=16,
    legendfontsize=12,
    legend=:bottomright, size=size)
p3 = plot(xscale=:log10,
    yscale=:log10, xlabel=L"h",
    ylabel=latexstring("\$||\\rho_h(T) - \\rho(T)||_{L^1(\\Omega)}\$ "),
    title=title,
    titlefontsize=18,
    guidefontsize=18,
    tickfontsize=16,
    legendfontsize=12,
    legend=:bottomright, size=size)
p4 = plot(xscale=:log10,
    yscale=:log10, xlabel=L"h",
    ylabel=latexstring("\$||\\rho_h(T) - \\rho(T)||_{L^1(\\Omega)} / ||\\rho(T)||_{L^1(\\Omega)} \$"),
    title=title,
    titlefontsize=18,
    guidefontsize=18,
    tickfontsize=16,
    legendfontsize=12,
    legend=:bottomright, size=size)

colors = cgrad(:viridis)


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

    color = get(colors, i / M)

    @show τ

    # L1 space-time absolute error
    plot!(p1, hs, L1errs_spacetime, marker=:circle, label=latexstring("\$s=$s\$"), color=color)

    a = log2(L1errs_spacetime[end] / L1errs_spacetime[end-1]) / log2(hs[end] / hs[end-1])
    c = L1errs_spacetime[end] / hs[end]^a
    plot!(p1, hs, c * hs .^ a, label=latexstring("C h^{$(round(a,digits=2))}"), color=color, line=:dash)

    # L1 space-time relative error
    plot!(p2, hs, L1errs_spacetime_rel_errors, marker=:circle, label=latexstring("\$s=$s\$"), color=color)

    c = L1errs_spacetime_rel_errors[end] / hs[end]^a
    plot!(p2, hs, c * hs .^ a, label=latexstring("C h^{$(round(a,digits=2))}"), color=color, line=:dash)

    # L1 space at t=T abs error
    plot!(p3, hs, L1errs_finaltime, marker=:circle, label=label=latexstring("\$s=$s\$"), color=color)

    a = log2(L1errs_finaltime[end] / L1errs_finaltime[end-1]) / log2(hs[end] / hs[end-1])
    c = L1errs_finaltime[end] / hs[end]^a
    plot!(p3, hs, c * hs .^ a, label=latexstring("C h^{$(round(a,digits=2))}"), color=color, line=:dash)

    # L1 space at t=T relative error
    plot!(p4, hs, L1errs_finaltime_relative, marker=:circle, label=latexstring("\$s=$s\$"), color=color)

    c = L1errs_finaltime_relative[end] / hs[end]^a
    plot!(p4, hs, c * hs .^ a, label=latexstring("C h^{$(round(a,digits=2))}"), color=color, line=:dash)

end
savefig(p1, "figures/convergence-d=2-abserr-spacetime.pdf")
savefig(p2, "figures/convergence-d=2-relerr-spacetime.pdf")
savefig(p3, "figures/convergence-d=2-abserr-finaltime.pdf")
savefig(p4, "figures/convergence-d=2-relerr-finaltime.pdf")