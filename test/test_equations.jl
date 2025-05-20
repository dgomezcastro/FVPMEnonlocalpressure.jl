using Test, LinearAlgebra
import FVPMEnonlocalpressure, FVADE

@testset "Generate matrix" begin
    h = 2
    is_in_Omega(x) = (maximum(abs.(x)) < 1.5)
    limits = [(-1, 1), (-1, 1)]
    mesh = FVADE.UniformMeshADE(
        is_in_Omega=is_in_Omega,
        h=h,
        mesh_limits=limits)
    FVPMEnonlocalpressure.generate_Ihplus!(mesh)
    problem = FVPMEnonlocalpressure.PMEnonlocalpressureProblem(0.5, 2.0)
    FVPMEnonlocalpressure.initialize_matrix!(mesh, problem)
    @test mesh.coefficients.KK ≈ [1.2497867430622855; 0.2918158081747899; 0.2918158081747899; 0.2918158081747899; 0.2918158081747899;;]
end