using Test
using SpecialFunctions: gamma
using DiscreteLaplacianPowers: inverseweights2d
import FVPMEnonlocalpressure as FV

@testset "Toeplitz pressure of a point mass" begin
    s, h, N = 0.25, 0.375, 32
    problem = FV.initialize_problem1d(; s, h, N, m=2, is_in_Omega=Returns(true))
    ρ = zeros(4N)
    ρ[1] = 1
    pressure = FV.ξ(ρ, problem)

    # Closed form at unit spacing, including the origin and a distant offset.
    for k in (0, 1, 7, 127)
        weight = gamma(0.5 - s) * gamma(k + s) / (4^s * sqrt(π) * gamma(s) * gamma(k + 1 - s))
        @test pressure[k + 1] ≈ h^(2s) * weight
    end
    @test_throws DomainError FV.initialize_problem1d(; s=0.5, h, N, m=2, is_in_Omega=Returns(true))
end

@testset "FFT pressure of an off-center point mass" begin
    s, h, N = 0.5, 0.375, 3
    M = 4N
    problem = FV.initialize_problem2d(; s, h, N, m=2, is_in_Omega=Returns(true), weights_rtol=1e-12)
    ρ = zeros(M, M)
    source = (2, M - 1)
    ρ[source...] = 1
    pressure = FV.ξ(ρ, problem)

    # At s=1/2 the unit-grid Fourier integral at the origin reduces by
    # Clausen's identity and Gauss's summation to this gamma quotient.
    origin = π / (2 * (gamma(7/8) * gamma(5/8))^2)
    @test pressure[source...] ≈ h * origin rtol=1e-11

    weights = inverseweights2d(s, M ÷ 2)
    distance(i, j) = min(abs(i - j), M - abs(i - j))
    expected = [h^(2s) * weights[1 + distance(i, source[1]), 1 + distance(j, source[2])]
                for i in 1:M, j in 1:M]
    @test all(isapprox.(pressure, expected; rtol=1e-11))
end
