import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra

L = 8.0
is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)
h = 2^-1.
N = 2^ceil(Int64, log2(L / h))

s = 0.5
m = 2.0
R = 2.0
u = FVPMEnonlocalpressure.PMEnonlocalpressureSSS(s=s, d=2, R=R)
e1 = [1.0, 0.0]
t0 = 0.5
ρ01 = x -> u(x - 1.1 * R * e1, t0)
ρ02 = x -> u(x - 1.1 * R * e1, t0) + 2 * u(x + 1.1 * R * e1, t0)

# ρ0 = x -> 1.0

problem = FVPMEnonlocalpressure.initialize_problem(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ1 = FVPMEnonlocalpressure.initialize_ρ(ρ0=ρ01, problem=problem)
ρ2 = FVPMEnonlocalpressure.initialize_ρ(ρ0=ρ02, problem=problem)
H = maximum(ρ2)

# bump(x, x0, r) = max(r^2 - norm(x - x0)^2, 0.0) / r^2
# ρ0(x) = bump(x, [1.0, 0.0], 0.5) + bump(x, [-1.0, 0.0], 0.5)

τ = h^(2 * s)
T = 5.0
N = ceil(Int64, T / τ) + 1

println("Solving")
p = Progress(N)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, 1, problem.h, M)[1] for i = 1:M]
ys = xs

simulation_name = "no-comparison"
plottitle = "Implicit with h = $h, τ = h^(2s), s = $s, m = $m"
iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

anim = @animate for n in 1:N
    global ρ1, ρ2
    ρ = ρ1 - ρ2
    plot()
    timetitle = @sprintf("t= %.3f", (n - 1) * τ)
    p1 = surface(xs, ys, ρ', zlabel="ρ₁ - ρ₂", xlabel="x", ylabel="y")
    p2 = plot(xlabel="x", ylims=(0, H))
    p2 = plot!(xs, ρ2[:, div(M, 2)], label="ρ₂(t,x,0)")
    p2 = plot!(xs, ρ1[:, div(M, 2)], label="ρ₁(t,x,0)")
    plot!(p2, [-L, -L], [-H, H], color=:black, linestyle=:dash, label="")
    plot!(p2, [L, L], [-H, H], color=:black, linestyle=:dash, label="")
    plot(p1, p2, layout=(1, 2), plot_title="$plottitle \n $timetitle", plot_titlevspan=0.2, left_margin=10Plots.mm, right_margin=10Plots.mm, size=(1600, 800))


    ρ1 = iterate(ρ1)
    ρ2 = iterate(ρ2)

    next!(p)
end

mp4(anim, "figures/$simulation_name.mp4")