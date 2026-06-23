import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra

L = 5.0
is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)
s = 0.5
m = 2.0

t0 = 1.0
sss = FVPMEnonlocalpressure.PMEnonlocalpressureSSS(s=s, d=2, R=3.0)

h = 2^-2
N = ceil(Int64, L / h)

τ = 0.1 * h^(2 * (1 - s))
T = 10.0
N = ceil(Int64, T / τ) + 1

@show h^2 * sum(ρ)

println("Solving")
p = Progress(N)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, 1, h, M)[1] for i = 1:M]
ys = xs
Xs = [FVPMEnonlocalpressure.point(i, j, h, M) for i = 1:M, j = 1:M]

simulation_name = "sss"
plottitle = "Self-similar Solution with h = $h, s = $s, m = $m"

anim = @animate for n in 1:N
    ρ = sss.(Xs, t0 + (n - 1) * τ)
    plot()
    timetitle = @sprintf("t= %.3f", (n - 1) * τ)
    p1 = surface(xs, ys, ρ', zlabel="ρ", title="$plottitle \n $timetitle", zlims=(0.0, 1.0))

    p2 = plot(xs, ρ[:, div(M, 2)], title="Cross-section at y=0", xlabel="x", ylabel="ρ", ylims=(0.0, 1.0))

    plot(p1, p2, layout=(1, 2))

    next!(p)
end

mp4(anim, "figures/$simulation_name.mp4")