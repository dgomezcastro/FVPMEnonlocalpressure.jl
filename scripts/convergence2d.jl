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

    errL1spacetime = 0.0
    ρsssL1spacetime = 0.0
    errL∞spacetime = 0.0
    ρsssL∞spacetime = maximum(sss.(Xs, 0.0))


    # anim = @animate for n in 1:N
    for n in 1:N
        t = (n - 1) * τ
        tss = t0 + t
        ρsss = sss.(Xs, tss)

        ρsssL1spacetime += sum(abs.(ρsss))
        errL1spacetime += sum(abs.(ρ - ρsss))
        errL∞spacetime += maximum(abs.(ρ - ρsss))

        # plot(title="h = $h, τ=$τ, s = $s, m = $m, \n t= $(round(t,digits=3))", xlabel="x", ylabel="ρ(t,x,0)", ylims=(0.0, 1.0))
        # plot!(xs, ρsss[:, div(M, 2)], label="SSS")
        # plot!(xs, ρ[:, div(M, 2)], label="Numerical solution")
        # plot!([-L, -L], [-1.0, 1.0], color=:black, linestyle=:dash, label="")
        # plot!([L, L], [-1.0, 1.0], color=:black, linestyle=:dash, label="")

        ρ = iterate(ρ)
        next!(p)
    end
    errL1spacetime = τ * h^2 * errL1spacetime
    ρsssL1spacetime = τ * h^2 * ρsssL1spacetime
    errL∞spacetime = τ * errL∞spacetime

    ρsss = sss.(Xs, T)
    errL1finaltime = h^2 * sum(abs.(ρ - ρsss))
    ρsssL1finaltime = h^2 * sum(abs.(ρsss))


    d = @strdict s m τ h
    # mp4(anim, "figures/convergence_" * savename(d, digits=4) * ".mp4")

    return errL1spacetime, ρsssL1spacetime, errL1finaltime, ρsssL1finaltime, errL∞spacetime, ρsssL∞spacetime
end

function convergence_data(s::Float64)
    L = 2.5
    hs = L * [2^-2, 2^-3, 2^-4, 2^-5, 2^-6, 2^-7]
    errs = Vector{Any}(undef, length(hs))
    T = 1.0

    τ = 0.1 * minimum(hs)
    @show τ

    for (i, h) in enumerate(hs)
        @show s, h

        errs[i] = error(L=L, h=h, τ=τ, s=s, T=T, weights_rtol=1e-12, weights_upper_limit=5*10^8, iter_abs_tol=1e-10)

        @show s, hs[i], errs[i]

    end

    @show s, hs, errs

    save("figures/convergence-d=2-s=$s.jld2", Dict("d"=>2, "s" => s, "L" => L, "hs" => hs, "errs" => errs, "tau" => τ, "T" => T))
end
