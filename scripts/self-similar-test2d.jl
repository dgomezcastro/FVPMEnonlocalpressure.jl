import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra

L = 2.0
is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)
s = 0.25
m = 2.0

t0 = 1.0
sss = FVPMEnonlocalpressure.PMEnonlocalpressureSSS(s=s, d=2, R=1.0)
ρ0 = x -> sss(x, t0)


h = L * 2^-5
N = 2^ceil(Int64, log2(L / h))
problem = FVPMEnonlocalpressure.initialize_problem2d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=ρ0, problem=problem)

τ = 0.1 * h^(2 * (1 - s))
T = 1.0
N = ceil(Int64, T / τ) + 1

@show h^2 * sum(ρ)

println("Solving")
p = Progress(N)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, 1, problem.h, M)[1] for i = 1:M]
ys = xs
Xs = [FVPMEnonlocalpressure.point(i, j, problem.h, M) for i = 1:M, j = 1:M]

simulation_name = "sss-test"
plottitle = "d=2, h = $h, τ=$τ, s = $s, m = $m"
iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

errs = zeros(N)
anim = @animate for n in 1:N
    global ρ
    t = (n - 1) * τ
    ρsss = sss.(Xs, t0 + t)

    timetitle = @sprintf("t= %.3f", t)
    plot(title="$plottitle \n $timetitle", xlabel="x", ylabel="ρ(t,x,0)", ylims=(0.0, 1.0))
    plot!(xs, ρsss[:, div(M, 2)], label="SSS")
    plot!(xs, ρ[:, div(M, 2)], label="Numerical solution")
    plot!([-L, -L], [-1.0, 1.0], color=:black, linestyle=:dash, label="")
    plot!([L, L], [-1.0, 1.0], color=:black, linestyle=:dash, label="")

    tss = t0 + t
    errs[n] = h^2 * sum(abs.(ρ - ρsss))

    ρ = iterate(ρ)
    next!(p)
end
err_total = τ * h^2 * sum(errs) / T

mp4(anim, "figures/$simulation_name.mp4")