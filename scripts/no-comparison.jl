import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra

L = 4.0
is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)
h = 2^-2
N = ceil(Int64, L / h)

ρ01 = x -> 0.25 * max(0.5^2 - (x[1] - 1.0)^2 - x[2]^2, 0.0)
ρ02 = x -> ρ01(x) + 5 * max(0.5^2 - (x[1] + 1.0)^2 - x[2]^2, 0.0)

# ρ0 = x -> 1.0

s = 0.5
m = 2.0
problem = FVPMEnonlocalpressure.initialize_problem(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ1 = FVPMEnonlocalpressure.initialize_ρ(ρ0=ρ01, problem=problem)
ρ2 = FVPMEnonlocalpressure.initialize_ρ(ρ0=ρ02, problem=problem)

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
    ρ = ρ2 - ρ1
    plot()
    timetitle = @sprintf("t= %.3f", (n - 1) * τ)
    p1 = surface(xs, ys, ρ', zlabel="ρ₂ - ρ₁", title="$plottitle \n $timetitle")

    ρ1 = iterate(ρ1)
    ρ2 = iterate(ρ2)

    next!(p)
end

mp4(anim, "figures/$simulation_name.mp4")