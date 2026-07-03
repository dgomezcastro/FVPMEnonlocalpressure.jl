import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf, Measures
using LinearAlgebra

L = 4.0
is_in_Omega(x) = -L < x < L
s = 0.25
m = 4.0

ρ0 = x -> (abs(x-1) < 0.5) + 0.5*(abs(x+1) < 0.5)

β = 1 / (1*(m-1)+2*(1-s))

h = L * 2^-7
N = 2^ceil(Int64, log2(L / h))
problem = FVPMEnonlocalpressure.initialize_problem1d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ = FVPMEnonlocalpressure.initialize_ρ_1d(ρ0=ρ0, problem=problem)

τ = h
T = 100.0
N = ceil(Int64, T / τ) + 1

@show h * sum(ρ)

println("Solving")
p = Progress(N)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, problem.h, M)[1] for i = 1:M]

simulation_name = "newBarenblatt-m=$m"
plottitle = "d=1, s = $s, m = $m, β=$(round(β,digits=3)) \n h = $h, τ=$τ"
iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

Ts_to_plot = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 50.0, 100.0]
ks_to_plot = floor.(Int64, Ts_to_plot ./ τ) .+ 1

# anim = @animate for n in 1:N
for n in 1:N
    global ρ
    t = (n - 1) * τ

    timetitle = @sprintf("t= %.3f", t)

    ys = xs*(1+t)^(-β)
    A = (1+t)^(β)
    newL = L*(1+t)^(-β)

    if n in ks_to_plot
        @show n
        plot(title="$plottitle \n $timetitle", xlabel=L"x (1+t)^{-\beta}", ylabel=L"(1+t)^{\beta} \rho(t,x (1+t)^{-\beta})", ylims=(0.0, 1.1), top_margin=10mm)
        plot!(ys, A*ρ, label="")
        plot!([-newL, -newL], [-1.0, 1.0], color=:black, linestyle=:dash, label="")
        plot!([newL, newL], [-1.0, 1.0], color=:black, linestyle=:dash, label="")
        savefig("figures/$simulation_name-$n.pdf")
    end

    ρ = iterate(ρ)
    next!(p)
end

# mp4(anim, "figures/$simulation_name.mp4")