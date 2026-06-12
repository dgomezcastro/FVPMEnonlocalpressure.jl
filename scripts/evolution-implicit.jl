import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra

# simulation_name = "driftdiffusion-saturation-square"
# include("cases/$simulation_name.jl")

# ENV["JULIA_DEBUG"] = all

L = 2.0
is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)
h = 2^-3
N = ceil(Int64, L / h)

ρ0 = x -> max(0.75^2 - x[1]^2 - x[2]^2, 0.0)
# ρ0 = x -> 1.0

s = 0.5
m = 2.0
problem = FVPMEnonlocalpressure.initialize_problem(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ = FVPMEnonlocalpressure.initialize_ρ(ρ0=ρ0, problem=problem)

# bump(x, x0, r) = max(r^2 - norm(x - x0)^2, 0.0) / r^2
# ρ0(x) = bump(x, [1.0, 0.0], 0.5) + bump(x, [-1.0, 0.0], 0.5)

τ = h
T = 100.0
N = ceil(Int64, T / τ) + 1

println("Solving")
p = Progress(N)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, 1, problem.h, M)[1] for i = 1:M]
ys = xs

### Explicit solver
simulation_name = "explicit"
plottitle = "Explicit with h = $h, τ = h, s = $s, m = $m"
iterate(ρ) = FVPMEnonlocalpressure.iterate_explicit(ρ, problem, τ)

### Implicit solver
# simulation_name = "implicit"
# plottitle = "Implicit with h = $h, τ = $τ, s = $s, m = $m"
# iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

anim = @animate for n in 1:N
    global ρ
    ξ = FVPMEnonlocalpressure.ξ(ρ, problem)
    plot()
    p1 = surface(xs, ys, ρ', zlabel="ρ")
    p2 = surface(xs, ys, ξ', zlabel="ξ")
    timetitle = @sprintf("t= %.3f", (n - 1) * τ)
    plot(p1, p2, layout=(1, 2), plot_title="$plottitle \n $timetitle")

    ρ = iterate(ρ)

    next!(p)
end

mp4(anim, "figures/$simulation_name.mp4")

# theplot = FVPMEnonlocalpressure.plot_2d(ρ, mesh)
# title!(plottitle * latexstring("t=$T"))
# if !isnothing(zlimit)
#     zlims!(0, zlimit)
# end
# savefig("figures/$simulation_name.pdf")