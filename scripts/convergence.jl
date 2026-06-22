import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra
using Base.Threads
using JLD2

function error(; L, h, τ, s, T, weights_rtol=1e-8, weights_upper_limit=10^8, iter_abs_tol=1e-10)
    m = 2.0

    is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)

    N = 2^ceil(Int64, log2(L / h))

    println("Initializing problem")
    @time problem = FVPMEnonlocalpressure.initialize_problem(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega, weights_rtol=weights_rtol, weights_upper_limit=weights_upper_limit)

    println("Initializing ρ")
    t0 = 1.0
    sss = FVPMEnonlocalpressure.PMEnonlocalpressureSSS(s=problem.s, d=2, R=1.0)
    ρ0 = x -> sss(x, t0)
    @time ρ = FVPMEnonlocalpressure.initialize_ρ(ρ0=ρ0, problem=problem)

    N = ceil(Int64, T / τ) + 1

    @show h^2 * sum(ρ)

    println("Solving")
    p = Progress(N)

    M = size(problem.in_Omega, 1)
    xs = [FVPMEnonlocalpressure.point(i, j, problem.h, M) for i = 1:M, j = 1:M]

    iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=iter_abs_tol)

    err = 0.0

    for n in 1:N
        tss = t0 + (n - 1) * τ
        err += sum(abs.(ρ - sss.(xs, tss)))
        ρ = iterate(ρ)

        next!(p)
    end

    return τ * h^2 * err / T
end

function convergence_data(s::Float64)
    L = 2.5
    # hs = L * [2^-2, 2^-3, 2^-4, 2^-5]
    hs = L * [2^-5]
    errs = zeros(length(hs))

    τ = 0.1 * minimum(hs)
    @show τ

    for (i, h) in enumerate(hs)

        errs[i] = error(L=L, h=h, τ=τ, s=s, T=T, weights_rtol=1e-8, weights_upper_limit=10^8, iter_abs_tol=1e-10)

        @show hs[i], errs[i]

    end

    @show hs, errs

    save("figures/convergence-s=$s.jld2", Dict("s" => s, "L" => L, "hs" => hs, "errs" => errs, "tau" => τ, "T" => T))
end