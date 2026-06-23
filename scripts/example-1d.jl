import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra

L = 2.0
is_in_Omega(x) = (-L < x < L)
h = L*2^-6
N = ceil(Int64, L / h)

ρ0 = x -> max(0.5^2 - x^2, 0.0)
# ρ0 = x -> 1.0

s = 0.25
m = 2.0
println("Initializing problem")
@time problem = FVPMEnonlocalpressure.initialize_problem1d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)

println("Initializing ρ")
@time ρ = FVPMEnonlocalpressure.initialize_ρ_1d(ρ0=ρ0, problem=problem)

# bump(x, x0, r) = max(r^2 - norm(x - x0)^2, 0.0) / r^2
# ρ0(x) = bump(x, [1.0, 0.0], 0.5) + bump(x, [-1.0, 0.0], 0.5)

τ = h
T = 10.0
N = ceil(Int64, T / τ) + 1

println("Solving")
p = Progress(N)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, problem.h, M)[1] for i = 1:M]

simulation_name = "example-d=1"
plottitle = "d=1, h = $h, τ = h, s = $s, m = $m"

iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

anim = @animate for n in 1:N
    global ρ
    ξ = FVPMEnonlocalpressure.ξ(ρ, problem)
    plot()
    p1 = plot(xs, ρ, ylabel="ρ")
    p2 = plot(xs, ξ, ylabel="ξ")
    timetitle = @sprintf("t= %.3f", (n - 1) * τ)
    plot(p1, p2, layout=(2, 1), plot_title="$plottitle \n $timetitle", plot_titlevspan=0.2)

    ρ = iterate(ρ)

    next!(p)
end

mp4(anim, "figures/$simulation_name.mp4")