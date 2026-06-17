using JLD2, Plots, LaTeXStrings

s = 0.5
data = load("figures/convergence-s=$s.jld2")
hs = data["hs"]
errs = data["errs"]
T = data["T"]
L = data["L"]
τ = data["tau"]

@show τ

plot(xscale=:log2,
    yscale=:log2, xlabel=L"h",
    ylabel=latexstring("\$L^1 ((0,T) \\times \\Omega)\$ error"),
    title=latexstring("T=$T, \\Omega = (-$L,$L)^2"))
plot!(hs, errs, marker=:circle, label=latexstring("Experiment \$s=$s, \\tau=$τ\$"))

a = log2(errs[end] / errs[end-1]) / log2(hs[end] / hs[end-1])
c = errs[end] / hs[end]^a
plot!(hs, c * hs .^ a, label=latexstring("C h^{$(round(a,digits=2))}"))

savefig("figures/convergence.pdf")