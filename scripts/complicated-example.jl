import FVPMEnonlocalpressure
using ProgressMeter
using Plots, Contour, LaTeXStrings, PrettyNumbers, Printf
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
τ = h

s = 0.5
m = 2.0

simulation_name = "complicated-example"

τstring = sprint(io -> pretty_number(io, τ, backend=Val(:latex)))
hstring = sprint(io -> pretty_number(io, h, backend=Val(:latex)))
plottitle = "\$s=$s, m=$m, h = $hstring, \\tau=$τstring\$"
open("figures/$simulation_name.tex", "w") do file
    write(file, plottitle)
end

ρ0 = x -> (0.5*is_in_rectangle(x, [0, 0], 1, 1) + (norm(x - [2.5, 0.0]) < 0.5) + (norm(x - [0.0, -2.5]) < 0.5) + 0.5)/1.5
# ρ0 = x -> 1.0


β = 1 / (1*(m-1)+2*(1-s))
problem = FVPMEnonlocalpressure.initialize_problem2d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=ρ0, problem=problem)

# bump(x, x0, r) = max(r^2 - norm(x - x0)^2, 0.0) / r^2
# ρ0(x) = bump(x, [1.0, 0.0], 0.5) + bump(x, [-1.0, 0.0], 0.5)

T = 5.0
ts = 0.0:τ:(T+τ)
ρmax = zeros(length(ts))

println("Solving")
progress = Progress(length(ts))

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, 1, problem.h, M)[1] for i = 1:M]
ys = xs

iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

ts_to_plot = [0.0, 1.0, 2.0, T]
indexes_to_plot = [argmin(i -> abs(ts[i] - t), eachindex(ts)) for t in ts_to_plot]

anim = @animate for (i, t) in enumerate(ts)
    global ρ
    # timetitle = @sprintf("\$t= %.3f\$", t)
    ρmax[i] = maximum(ρ)
    timetitle = @sprintf("t= %.3f", t)
    zs = ρ' / ρmax[i]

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

    plot!(p, zlims=(z0, 1.1), camera=(45, 35), xlabel=L"x", ylabel=L"y", zlabel=L"\rho(t,x,y)/\|\rho(t)\|_{L^\infty}", title="$timetitle", xlims=(-2, 4), ylims=(-4, 2), size=(600, 600))
    display(p)

    if i in indexes_to_plot
        savefig("figures/$simulation_name-t=$(round(t,digits=2)).pdf")
    end
    ρ = iterate(ρ)

    next!(progress)
end

mp4(anim, "figures/$simulation_name.mp4")

tmin = τ
i = findfirst(ts .> tmin)

plot(ts[ts .> tmin], ρmax[ts .> tmin], xlabel=L"t", label=L"\|\rho(t)\|_{L^\infty}", xscale=:log10, yscale=:log10)
plot!(ts[ts .> tmin], ρmax[i]/tmin^(-β) * ts[ts .> tmin] .^ (-β), label="Self-similar scaling")
savefig("figures/$simulation_name-rhomax.pdf")