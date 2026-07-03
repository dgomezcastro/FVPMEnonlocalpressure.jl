import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf
using LinearAlgebra

is_in_rectangle(x, x0, R1, R2) = (abs(x[1] - x0[1]) < R1 && abs(x[2]-x0[2]) < R2)

is_in_Omega(x) = Bool(is_in_rectangle(x, [0, 0], 1, 1) - is_in_rectangle(x, [0, 0], 0.5, 0.5)) || is_in_rectangle(x, [1.5, 0.0], 0.5, 0.1) || norm(x - [2.5, 0.0]) < 0.5
L = 3.0
h = L*2^-6
N = ceil(Int64, L / h)

ρ0 = x -> 1.0
# ρ0 = x -> 1.0

s = 0.5
m = 2.0
problem = FVPMEnonlocalpressure.initialize_problem2d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=ρ0, problem=problem)

# bump(x, x0, r) = max(r^2 - norm(x - x0)^2, 0.0) / r^2
# ρ0(x) = bump(x, [1.0, 0.0], 0.5) + bump(x, [-1.0, 0.0], 0.5)

τ = h
T = 2.0
Ntimes = ceil(Int64, T / τ) + 1

println("Solving")
p = Progress(Ntimes)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, 1, problem.h, M)[1] for i = 1:M]
ys = xs

simulation_name = "complicated-example"
plottitle = "h = $h, τ = h, s = $s, m = $m"

iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

anim = @animate for n in 1:Ntimes
    global ρ
    plot()
    timetitle = @sprintf("t= %.3f", (n - 1) * τ)
    surface(xs, ys, ρ', zlabel="ρ", title="$plottitle \n $timetitle", zlims=(0, 1))

    ρ = iterate(ρ)

    next!(p)
end

mp4(anim, "figures/$simulation_name.mp4")