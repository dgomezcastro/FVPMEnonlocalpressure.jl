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

ts_to_plot = filter(t -> t <= ts[end], [0.0, 1.0, 2.0, 3.0, 4.0, 5.0])
ns_to_plot = [argmin(abs.(ts .- t)) for t in ts_to_plot]

fonts = (guidefontsize=20, tickfontsize=15, legendfontsize=16)

# Tick step in {1, 2, 5} × 10^k giving about `target` intervals in [0, hi]
function nice_step(hi; target=4)
    p = 10.0^floor(log10(hi / target))
    return p * first(filter(c -> c * p >= hi / target, [1, 2, 5, 10]))
end

# Round ticks printed with a fixed number of decimals, so that the tick labels
# (and hence the margins and axis labels) are the same in every figure and frame
fmt = v -> @sprintf("%.2f", v)

function snapshot(n)
    ρ1 = ρ1s[:, :, n]
    ρ2 = ρ2s[:, :, n]
    Δ = ρ1 - ρ2
    a = maximum(abs.(Δ))  # colours centred at 0: red where ρ₁ > ρ₂, blue where ρ₁ < ρ₂
    zlims = (-1.05a, 1.05a)
    ylims = (0, 1.1 * maximum(ρ2[:, j0]))
    dz = nice_step(zlims[2])
    dy = nice_step(ylims[2])
    zticks = (k = floor(zlims[2] / dz); (-k*dz):dz:(k*dz))
    yticks = 0:dy:ylims[2]
    p1 = surface(xs, ys, Δ';
        c=cgrad(:RdBu, rev=true), clims=(-a, a), colorbar=false,
        xlabel=L"x", ylabel=L"y", zlabel=L"\rho_1 - \rho_2",
        xlims=(-L, L), ylims=(-L, L), zlims, zticks, zformatter=fmt,
        xticks=-L:L:L, yticks=-L:L:L,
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

# Animation (the time is shown in the title since a movie has no caption)
anim = @animate for n in eachindex(ts)
    plot(snapshot(n), plot_title=@sprintf("t = %.3f", ts[n]), plot_titlefontsize=14)
end
mp4(anim, "figures/$simulation_name.mp4")
