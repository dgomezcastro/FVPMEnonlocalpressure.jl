import FVPMEnonlocalpressure
using ProgressMeter
using Plots, Contour, LaTeXStrings, Printf
using LinearAlgebra

is_in_rectangle(x, x0, R1, R2) = (abs(x[1] - x0[1]) < R1 && abs(x[2]-x0[2]) < R2)

is_in_Omega(x) = Bool(is_in_rectangle(x, [0, 0], 1, 1) - is_in_rectangle(x, [0, 0], 0.5, 0.5)) ||
                 is_in_rectangle(x, [1.5, 0.0], 0.5, 0.1) ||
                 norm(x - [2.5, 0.0]) < 0.5 ||
                 is_in_rectangle(x, [0.0, -1.5], 0.1, 0.5) ||
                 norm(x - [0.0, -2.5]) < 0.5
L = 3.0
h = L*2^-7
N = ceil(Int64, L / h)

ρ0 = x -> (0.5*is_in_rectangle(x, [0, 0], 1, 1) + (norm(x - [2.5, 0.0]) < 0.5) + (norm(x - [0.0, -2.5]) < 0.5) + 0.5)/1.5
# ρ0 = x -> 1.0

s = 0.5
m = 2.0
β = 1 / (1*(m-1)+2*(1-s))
problem = FVPMEnonlocalpressure.initialize_problem2d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=ρ0, problem=problem)

# bump(x, x0, r) = max(r^2 - norm(x - x0)^2, 0.0) / r^2
# ρ0(x) = bump(x, [1.0, 0.0], 0.5) + bump(x, [-1.0, 0.0], 0.5)

τ = h
T = 2.0
Ntimes = ceil(Int64, T / τ) + 1

println("Solving")
progress = Progress(Ntimes)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, 1, problem.h, M)[1] for i = 1:M]
ys = xs

simulation_name = "complicated-example"
plottitle = "h = $h, τ = h, s = $s, m = $m, β=$(round(β,digits=3))"

iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

anim = @animate for n in 1:Ntimes
    global ρ
    t = (n - 1) * τ
    # timetitle = @sprintf("\$t= %.3f\$", t)
    A = (1+t)^(β)
    timetitle = @sprintf("t= %.3f", t)
    zs = A * ρ'

    z0 = 0.0
    p = surface(
        xs, ys, zs;
        c=:viridis,
        alpha=0.9,
        legend=true
    )

    # Compute contours in (x,y), then draw each contour line at constant z=z0
    lvls = range(minimum(zs), maximum(zs), length=12)
    cs = contours(xs, ys, zs', collect(lvls))
    for cl in Contour.levels(cs)        # explicitly qualify to be safe
        for ln in lines(cl)
            xss, yss = coordinates(ln)
            zss = fill(z0, length(xss))
            plot3d!(p, xss, yss, zss; color=:black, lw=1.2, label=false)
        end
    end

    plot!(p, zlims=(z0, 1.1), camera=(45, 35), xlabel="x", ylabel="y", zlabel="(1 + t)ᵝ ρ", title="$plottitle \n $timetitle", xlims=(-2, 4), ylims=(-4, 2), size=(600, 600))
    display(p)

    ρ = iterate(ρ)

    next!(progress)
end

mp4(anim, "figures/$simulation_name.mp4")