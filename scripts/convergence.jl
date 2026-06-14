import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra

L = 5.0
is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)
s = 0.5
m = 2.0
T = 1.0

t0 = 1.0
sss = FVPMEnonlocalpressure.PMEnonlocalpressureSSS(s, m, 2, R=3.0)
ρ0 = x -> sss(x, t0)


hs = [2^-1, 2^-2, 2^-3]
err = zeros(length(hs))

for (i, h) in enumerate(hs)
    N = ceil(Int64, L / h)

    problem = FVPMEnonlocalpressure.initialize_problem(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
    ρ = FVPMEnonlocalpressure.initialize_ρ(ρ0=ρ0, problem=problem)

    τ = h^(2 * s)
    N = ceil(Int64, T / τ) + 1

    @show h^2 * sum(ρ)

    println("Solving")
    p = Progress(N)

    M = size(problem.in_Omega, 1)
    xs = [FVPMEnonlocalpressure.point(i, j, problem.h, M) for i = 1:M, j = 1:M]

    simulation_name = "convergence_plot"
    plottitle = "Convergence Plot: τ = h^(2s), s = $s, m = $m"

    iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

    err = 0.0

    for n in 1:N
        tss = t0 + (n - 1) * τ
        global ρ, err, tss
        err += sum(abs.(ρ - sss.(xs, tss)))
        ρ = iterate(ρ)

        next!(p)
    end

    errs[i] = τ * h^2 * err / T

end

@show errs
