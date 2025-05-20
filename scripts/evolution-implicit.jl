using ProgressMeter
import FVADE, FVPMEnonlocalpressure
using Plots, LaTeXStrings
using LinearAlgebra

# simulation_name = "driftdiffusion-saturation-square"
# include("cases/$simulation_name.jl")

# ENV["JULIA_DEBUG"] = all

L = 2
is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)
h = 2^-2
limits = [(-L, L), (-L, L)]

println("Meshing")
mesh = FVADE.UniformMeshADE(
    is_in_Omega=is_in_Omega,
    h=h,
    mesh_limits=limits
)

s = 0.5
m = 1.5
problem = FVPMEnonlocalpressure.PMEnonlocalpressureProblem(s, m)
T = 1.0

τ = h^2

bump(x, x0, r) = max(r^2 - norm(x - x0)^2, 0.0) / r^2
ρ0(x) = bump(x, [1.0, 0.0], 0.5) + bump(x, [-1.0, 0.0], 0.5)

println("size Ih = ", length(mesh.Ih))

ρ = FVADE.initialize_ρ(ρ0, mesh)
N = ceil(Int64, T / τ) + 1

zlimit = maximum(ρ)
println("Solving")
p = Progress(N)
anim = @animate for n in 1:N
    global ρ
    FVADE.plot_2d(ρ, mesh)
    if !isnothing(zlimit)
        zlims!(0, zlimit)
    end
    title!("t=$(round((n-1)*τ,digits=3))")

    ρ = FVPMEnonlocalpressure.iterate(
        ρ, problem, mesh, τ; abs_tol=1e-8, max_iters=20
    )

    next!(p)
end

simulation_name = "test"
plottitle = "test"

mp4(anim, "figures/$simulation_name.mp4")

theplot = FVPMEnonlocalpressure.plot_2d(ρ, mesh)
title!(plottitle * latexstring("t=$T"))
if !isnothing(zlimit)
    zlims!(0, zlimit)
end
savefig("figures/$simulation_name.pdf")