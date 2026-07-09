import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra
using Base.Threads
using JLD2
using DrWatson

function error_1d(; L, h, τ, s, T, weights_rtol=1e-8, weights_upper_limit=10^8, iter_abs_tol=1e-10)
    m = 2.0

    is_in_Omega(x) = (-L < x < L)

    N = 2^ceil(Int64, log2(L / h))

    println("Initializing problem")
    @time problem = FVPMEnonlocalpressure.initialize_problem1d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega, weights_rtol=weights_rtol, weights_upper_limit=weights_upper_limit)

    println("Initializing ρ")
    t0 = 1.0
    sss = FVPMEnonlocalpressure.PMEnonlocalpressureSSS(s=problem.s, d=1, R=1.0)
    ρ0 = x -> sss(x, t0)
    @time ρ = FVPMEnonlocalpressure.initialize_ρ_1d(ρ0=ρ0, problem=problem)

    N = ceil(Int64, T / τ) + 1

    @show h * sum(ρ)

    println("Solving")
    p = Progress(N)

    M = size(problem.in_Omega, 1)
    xs = [FVPMEnonlocalpressure.point(i, problem.h, M) for i = 1:M]

    ρsssL1spacetime = 0.0
    errL1spacetime = 0.0
    ρsssL1space = 0.0
    errL1space = 0.0
    errL∞spacetime = 0.0
    ρsssL∞spacetime = maximum(sss.(xs, t0))

    iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=iter_abs_tol)

    for n in 1:N
        t = (n - 1) * τ
        tss = t0 + t
        ρsss = sss.(xs, tss)

        ρsssL1space = sum(abs.(ρsss))
        ρsssL1spacetime += ρsssL1space
        errL1space = sum(abs.(ρ - ρsss))
        errL1spacetime += errL1space
        errL∞spacetime = max(errL∞spacetime, maximum(abs.(ρ - ρsss)))

        # plot(title="h = $h, τ=$τ, s = $s, m = $m, \n t= $(round(t,digits=3))", xlabel="x", ylabel="ρ(t,x,0)", ylims=(0.0, 1.0))
        # plot!(xs, ρsss, label="SSS")
        # plot!(xs, ρ, label="Numerical solution")
        # plot!([-L, -L], [-1.0, 1.0], color=:black, linestyle=:dash, label="")
        # plot!([L, L], [-1.0, 1.0], color=:black, linestyle=:dash, label="")
        ρ .= iterate(ρ)
        next!(p)
    end
    errL1spacetime = τ * h * errL1spacetime
    ρsssL1spacetime = τ * h * ρsssL1spacetime
    ρsssL1finaltime = h*ρsssL1space
    errL1finaltime = h*errL1space
    errL∞spacetime = τ * errL∞spacetime



    d = @strdict s m τ h
    # mp4(anim, "figures/convergence_" * savename(d, digits=4) * ".mp4")

    return errL1spacetime, ρsssL1spacetime, errL1finaltime, ρsssL1finaltime, errL∞spacetime, ρsssL∞spacetime
end

function convergence_data1d(s::Float64)
    d=1
    L = 3.0
    hs = L * [2^-2, 2^-3, 2^-4, 2^-5, 2^-6, 2^-7, 2^-8, 2^-9]
    errs = Vector{Any}(undef, length(hs))
    T = 1.0

    τ = 0.1 * minimum(hs)
    @show τ

    for (i, h) in enumerate(hs)

        errs[i] = error_1d(L=L, h=h, τ=τ, s=s, T=T, weights_rtol=1e-12, weights_upper_limit=5*10^8, iter_abs_tol=1e-10)

        @show hs[i], errs[i]

    end

    @show hs, errs

    save("figures/convergence-d=1-s=$s.jld2", Dict("d"=>d, "s" => s, "L" => L, "hs" => hs, "errs" => errs, "tau" => τ, "T" => T))
end

ss = [0.49, 0.375, 0.25, 0.125, 0.05]
for s in ss
    println("Solving for s=$s")
    convergence_data1d(s)
end