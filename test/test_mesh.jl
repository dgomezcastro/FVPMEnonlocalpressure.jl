using Test
import FVADE, FVPMEnonlocalpressure
@testset "Generate Ihplus" begin
    h = 2
    is_in_Omega(x) = (maximum(abs.(x)) < 1.5)
    limits = [(-1, 1), (-1, 1)]
    mesh = FVADE.UniformMeshADE(
        is_in_Omega=is_in_Omega,
        h=h,
        mesh_limits=limits)
    @test mesh.Ih == [[0, 0]]
    FVPMEnonlocalpressure.generate_Ihplus!(mesh)
    @test mesh.Ihplus == [[1, 0], [-1, 0], [0, 1], [0, -1]]
    @test mesh.neighbours_plus == [2 4]
    @test mesh.neighbours_minus == [3 5]
end