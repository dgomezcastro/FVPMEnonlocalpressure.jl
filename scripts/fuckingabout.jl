import FVADE, FVPMEnonlocalpressure

problem = FVPMEnonlocalpressure.PMEnonlocalpressureProblem(0.5, 2.0)

h = 2
is_in_Omega(x) = (maximum(abs.(x)) < 1.5)
limits = [(-1, 1), (-1, 1)]
mesh = FVADE.UniformMeshADE(
    is_in_Omega=is_in_Omega,
    h=h,
    mesh_limits=limits)

# bump(x, x0, r) = max(r^2 - norm(x - x0)^2, 0.0) / r^2
# ρ0(x) = bump(x, [1.0, 0.0], 0.25) + bump(x, [-1.0, 0.0], 0.25)
ρ0(x) = 0.0

ρ = FVADE.initialize_ρ(ρ0, mesh)
τ = 0.1

if isnothing(mesh.Ihplus)
    FVPMEnonlocalpressure.generate_Ihplus!(mesh)
end
if isnothing(mesh.coefficients)
    FVPMEnonlocalpressure.initialize_matrix!(mesh, problem)
end

@show FVPMEnonlocalpressure.implicit_problem(ρ, ρ, problem, mesh, τ)

@show FVPMEnonlocalpressure.iterate(ρ, problem, mesh, τ)