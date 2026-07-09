import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra

L = 5.0
is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)
h = L * 2^-6.
N = 2^ceil(Int64, log2(L / h))

s = 0.5
m = 2.0
R = 0.8
u = FVPMEnonlocalpressure.PMEnonlocalpressureSSS(s=s, d=2, R=R)
e1 = [1.0, 0.0]
t0 = 0.5
ρ01 = x -> u(x - 2 * R * e1, t0)
ρ02 = x -> u(x - 2 * R * e1, t0) + 4 * u(x + 2 * R * e1, t0)

println("Initializing problem")
@time problem = FVPMEnonlocalpressure.initialize_problem2d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ1 = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=ρ01, problem=problem)
ρ2 = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=ρ02, problem=problem)
H = maximum(ρ2)

τ = 0.1 * h
T = 3.1
N = ceil(Int64, T / τ) + 1

println("Solving")
p = Progress(N)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, 1, problem.h, M)[1] for i = 1:M]
ys = xs

simulation_name = "no-comparison"
plottitle = "h = $h, τ = $τ, s = $s, m = $m"
iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

Ts_to_plot = [0.0, 1.0, 2.0, 3.0, 4.0]
ks_to_plot = floor.(Int64, Ts_to_plot ./ τ) .+ 1

anim = @animate for n in 1:N
    global ρ1, ρ2
    ρ = ρ1 - ρ2
    plot()
    timetitle = @sprintf("t= %.3f", (n - 1) * τ)
    p1 = surface(xs, ys, ρ', zlabel="ρ₁ - ρ₂", xlabel="x", ylabel="y", xlims=(-L, L), ylims=(-L, L))
    p2 = plot(xlabel="x", ylims=(0, H), xlims=(-L, L))
    p2 = plot!(xs, ρ2[:, div(M, 2)], label="ρ₂(t,x,0)")
    p2 = plot!(xs, ρ1[:, div(M, 2)], label="ρ₁(t,x,0)")
    # plot!(p2, [-L, -L], [-H, H], color=:black, linestyle=:dash, label="")
    # plot!(p2, [L, L], [-H, H], color=:black, linestyle=:dash, label="")
    plot(p1, p2, layout=(1, 2), plot_title="$plottitle \n $timetitle", plot_titlevspan=0.2, left_margin=10Plots.mm, right_margin=10Plots.mm, size=(1200, 600))

    if n in ks_to_plot
        @show n
        savefig("figures/$simulation_name-$n.pdf")
    end

    ρ1 = iterate(ρ1)
    ρ2 = iterate(ρ2)

    next!(p)
end

mp4(anim, "figures/$simulation_name.mp4")