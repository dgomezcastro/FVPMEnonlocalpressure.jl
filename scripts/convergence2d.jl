import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra
using Base.Threads
using JLD2
using DrWatson

function error(; L, h, τ, s, T, weights_rtol=1e-8, weights_upper_limit=10^8, iter_abs_tol=1e-10)
    m = 2.0

    is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)

    N = 2^ceil(Int64, log2(L / h))

    println("Initializing problem")
    @time problem = FVPMEnonlocalpressure.initialize_problem2d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega, weights_rtol=weights_rtol, weights_upper_limit=weights_upper_limit)

    println("Initializing ρ")
    t0 = 1.0
    sss = FVPMEnonlocalpressure.PMEnonlocalpressureSSS(s=problem.s, d=2, R=1.0)
    ρ0 = x -> sss(x, t0)
    @time ρ = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=ρ0, problem=problem)

    N = ceil(Int64, T / τ) + 1

    @show h^2 * sum(ρ)

    println("Solving")
    p = Progress(N)

    M = size(problem.in_Omega, 1)
    Xs = [FVPMEnonlocalpressure.point(i, j, problem.h, M) for i = 1:M, j = 1:M]
    xs = [FVPMEnonlocalpressure.point(i, 1, problem.h, M)[1] for i = 1:M]


    iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=iter_abs_tol)

    ρsssL1spacetime = 0.0
    errL1spacetime = 0.0
    ρsssL1space = 0.0
    errL1space = 0.0
    errL∞spacetime = 0.0
    ρsssL∞spacetime = maximum(sss.(Xs, t0))


    for n in 1:N
        t = (n - 1) * τ
        tss = t0 + t
        ρsss = sss.(Xs, tss)

        ρsssL1space = sum(abs.(ρsss))
        ρsssL1spacetime += ρsssL1space
        errL1space = sum(abs.(ρ - ρsss))
        errL1spacetime += errL1space
        errL∞spacetime = max(errL∞spacetime, maximum(abs.(ρ - ρsss)))

        ρ .= iterate(ρ)
        next!(p)
    end
    errL1spacetime = τ * h^2 * errL1spacetime
    ρsssL1spacetime = τ * h^2 * ρsssL1spacetime
    ρsssL1finaltime = h^2*ρsssL1space
    errL1finaltime = h^2*errL1space
    errL∞spacetime = τ * errL∞spacetime

    d = @strdict s m τ h
    # mp4(anim, "figures/convergence_" * savename(d, digits=4) * ".mp4")

    return errL1spacetime, ρsssL1spacetime, errL1finaltime, ρsssL1finaltime, errL∞spacetime, ρsssL∞spacetime

    d = @strdict s m τ h
    # mp4(anim, "figures/convergence_" * savename(d, digits=4) * ".mp4")

    return errL1spacetime, ρsssL1spacetime, errL1finaltime, ρsssL1finaltime, errL∞spacetime, ρsssL∞spacetime
end

function convergence_data(s::Float64)
    L = 2.5
    hs = L * [2^-2, 2^-3, 2^-4, 2^-5, 2^-6, 2^-7, 2^-8]
    errs = Vector{Any}(undef, length(hs))
    T = 1.0

    τ = minimum(hs)
    @show τ

    for (i, h) in enumerate(hs)
        @show s, h

        errs[i] = error(L=L, h=h, τ=τ, s=s, T=T, weights_rtol=1e-12, weights_upper_limit=5*10^8, iter_abs_tol=1e-10)

        @show s, hs[i], errs[i]

    end

    @show s, hs, errs

    save("figures/convergence-d=2-s=$s.jld2", Dict("d"=>2, "s" => s, "L" => L, "hs" => hs, "errs" => errs, "tau" => τ, "T" => T))
end
