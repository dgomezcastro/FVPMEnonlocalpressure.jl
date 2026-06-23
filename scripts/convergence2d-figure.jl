using JLD2, Plots, LaTeXStrings, ColorSchemes

data = load("figures/convergence-d=2-s=0.5.jld2")
T = data["T"]
L = data["L"]
plot(xscale=:log10,
    yscale=:log10, xlabel=L"h",
    ylabel=latexstring("\$L^1 ((0,T) \\times \\Omega)\$ error"),
    title=latexstring("m=2, \\Omega = (-$L,$L)^2, T=$T"),
    legend=:outerright, size=(800, 600))
colors = cgrad(:viridis)


ss = [0.999, 0.875, 0.75, 0.625, 0.5, 0.375, 0.25, 0.125, 0.05]
M = length(ss)
colors = cgrad(:viridis)
for (i, s) in enumerate(ss)
    data = load("figures/convergence-d=2-s=$s.jld2")
    hs = data["hs"]
    errs = data["errs"]
    τ = data["tau"]

    color = get(colors, i / M)


    @show τ

    plot!(hs, errs, marker=:circle, label=latexstring("Experiment \n \$s=$s, \\tau=$τ\$"), color=color)

    a = log2(errs[end] / errs[end-1]) / log2(hs[end] / hs[end-1])
    c = errs[end] / hs[end]^a
    plot!(hs, c * hs .^ a, label=latexstring("C h^{$(round(a,digits=2))}"), color=color, line=:dash)

end
savefig("figures/convergence-d=2.pdf")