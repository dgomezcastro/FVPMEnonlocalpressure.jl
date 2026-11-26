import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, PrettyNumbers, Measures
using LinearAlgebra

# Ω is the Peloponnese with a hole at Lake Stymfalia: `is_in_peloponnese` is the indicator
# function of this shape scaled to fit in [-1, 1]² (see peloponnese.jl)
include("peloponnese.jl")

L = 3.0
R = 0.9 * L  # Ω fits in [-R, R]²
is_in_Omega(x) = is_in_peloponnese(x / R)
h = L*2^-7
N = ceil(Int64, L / h)

# Times to plot (multiples of 0.25). The simulation stops at the last one.
# At t = 0.5 the waves from the two sources are still separate; at t = 1.25 they have merged
# and they are closing around the lake. At t = 2 the solution covers almost all of Ω.
ts_to_plot = [0.5, 1.25]
T = maximum(ts_to_plot)
τ = 0.25 / ceil(0.25 / h)  # the largest time step τ ≤ h for which the multiples of 0.25 are multiples of τ
Nt = round(Int64, T / τ)

s = 0.5
m = 2.0

# Source term: A_f times the characteristic function of the union of the balls of radius r_f
# centred at the points of x_fs. The first ball is in the eastern peninsula. The second one is
# at the base of the south-western peninsula and it is contained in Ω (its distance to the
# coast is 0.04; further south the peninsula is too narrow for a ball of this radius).
x_fs = [[1.9, 0.4], [-1.15, -0.85]]
r_f = 0.3
A_f = 200
f = x -> A_f * any(norm(x - x_f) < r_f for x_f in x_fs)

ρ0 = x -> 0.0
# ρ0 = x -> 1.0

simulation_name = "complicated-example"

# Description of the experiment, for the caption of the figures
τstring = sprint(io -> pretty_number(io, τ, backend=Val(:latex)))
hstring = sprint(io -> pretty_number(io, h, backend=Val(:latex)))
description = """
Solution of \$\\partial_t \\rho = \\nabla \\cdot ( \\rho^{m-1} \\nabla (-\\Delta)^{-s} \\rho ) + f\$ in \$\\Omega\$ with \$\\rho_0 = 0\$.
The domain \$\\Omega \\subset (-$R, $R)^2\$ has the shape of the Peloponnese (coastline from Natural Earth) with an elliptical hole at Lake Stymfalia.
The source is \$f = $A_f \\chi_B\$, where \$\\chi_B\$ is the characteristic function of the union \$B\$ of the balls of radius \$$r_f\$ centred at $(join(["\$($(x_f[1]), $(x_f[2]))\$" for x_f in x_fs], " and ")) (dashed lines).
It is incorporated by Strang splitting: each time step consists of half a step of \$\\partial_t \\rho = f\$ (solved exactly), a full step of the scheme without source, and another half step of \$\\partial_t \\rho = f\$.
Parameters: \$s=$s, m=$m, h = $hstring, \\tau=$τstring\$.
"""
open("figures/$simulation_name.tex", "w") do file
    write(file, description)
end

problem = FVPMEnonlocalpressure.initialize_problem2d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=ρ0, problem=problem)
fs = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=f, problem=problem)  # f at the points of Ω, zero outside

# bump(x, x0, r) = max(r^2 - norm(x - x0)^2, 0.0) / r^2
# ρ0(x) = bump(x, [1.0, 0.0], 0.5) + bump(x, [-1.0, 0.0], 0.5)

ts = τ * (0:Nt)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, 1, problem.h, M)[1] for i = 1:M]
ys = xs

# One time step of ∂ₜρ = (equation without source) + f by Strang splitting: half a step of
# ∂ₜρ = f (solved exactly), a full step of the equation without source, and half a step of ∂ₜρ = f
function iterate(ρ)
    ρ = ρ + τ / 2 * fs
    ρ = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)
    return ρ + τ / 2 * fs
end

indexes_to_plot = [argmin(i -> abs(ts[i] - t), eachindex(ts)) for t in ts_to_plot]

# The boundary of Ω (the coastline and the lake) and of the support of f
θs = range(0, 2π, length=200)
coastline = R * peloponnese_coastline[[1:end; 1], :]
lake = [R * (stymfalia_centre[k] + stymfalia_semiaxes[k] * g(θ)) for θ in θs, (k, g) in enumerate((cos, sin))]
supports_f = [[x_f[k] + r_f * g(θ) for θ in θs, (k, g) in enumerate((cos, sin))] for x_f in x_fs]

# The same colours in all the figures: viridis at (ρ/ρmax)^γ, where ρmax is the maximum of ρ
# over the times to plot (computed after the simulation). With γ < 1 the small values of ρ are
# more visible: ρ is much smaller in the waves that spread from the sources than at the sources.
γ = 0.3
colour_map = cgrad([get(cgrad(:viridis), v^γ) for v in range(0, 1, length=257)])

# Plots.jl draws the title of the colour bar at a fixed distance from the plot, where it
# overlaps the tick labels of the colour bar. A thinner colour bar, closer to the plot, avoids it.
Plots.gr_cbar_offsets[] = (0.005, 0.07)
Plots.gr_cbar_width[] = 0.02

# Top view of ρ in Ω (white outside of Ω), with the boundary of Ω in black and the boundary
# of the support of f dashed. The time is not shown: it goes in the name of the file.
is_to_plot = findall(x -> abs(x) <= L, xs)  # the grid is larger than [-L, L]²
function snapshot(ρ)
    zs = [problem.in_Omega[i, j] ? ρ[i, j] : NaN for i in is_to_plot, j in is_to_plot]
    p = heatmap(xs[is_to_plot], ys[is_to_plot], zs';
        c=colour_map, clims=(0, ρmax), colorbar_title=L"\rho(t,x,y)",
        aspect_ratio=:equal, xlims=(-L, L), ylims=(-L, L), xlabel=L"x", ylabel=L"y",
        guidefontsize=20, tickfontsize=15, colorbar_tickfontsize=15, colorbar_titlefontsize=20,
        size=(700, 560), left_margin=2mm, right_margin=6mm)
    plot!(p, coastline[:, 1], coastline[:, 2]; color=:black, lw=1, label=false)
    plot!(p, lake[:, 1], lake[:, 2]; color=:black, lw=1, label=false)
    for support_f in supports_f
        plot!(p, support_f[:, 1], support_f[:, 2]; color=:black, lw=1.5, linestyle=:dash, label=false)
    end
    return p
end

println("Solving")
progress = Progress(length(ts))

snapshots = Dict{Int64,Matrix{Float64}}()  # ρ at the times to plot
for (i, t) in enumerate(ts)
    global ρ
    if i in indexes_to_plot
        snapshots[i] = copy(ρ)
    end
    if i < length(ts)
        ρ = iterate(ρ)
    end

    next!(progress)
end

ρmax = maximum(maximum, values(snapshots))
for i in indexes_to_plot
    p = snapshot(snapshots[i])
    display(p)
    savefig(p, "figures/$simulation_name-t=$(round(ts[i],digits=2)).pdf")
end
