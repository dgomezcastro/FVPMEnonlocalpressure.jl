using LinearAlgebra
using QuadGK, SpecialFunctions

struct MeshCoefficientPMEnonlocalPressure <: FVADE.ProblemCoefficients
    KK::Matrix{Float64}
end

function initialize_matrix!(mesh::UniformMeshADE, problem::PMEnonlocalpressureProblem)
    d = FVADE.dimension(mesh)

    # This code assumes h[1] = ... = h[d]. 
    # It could easily be generalised, having h inside the Bessel function gives stability issues
    for k = 2:d
        if abs(mesh.h[k] - mesh.h[1]) > 1e-10
            error("This code is written for all hs equal")
        end
    end
    Ih, Ihplus = mesh.Ih, mesh.Ihplus
    s = problem.s
    G(m::Integer, t) = exp(-2 * t) * besseli(abs(m), 2 * t)
    G(m::Vector, t) = prod(G(m[k], t) for k = 1:d)
    F(t) = [G(i - j, t) for i in [Ih; Ihplus], j in Ih] / (t^(1 - s) * gamma(s))
    result, _ = quadgk(t -> F(t), 0.0, 100.0)
    mesh.coefficients = MeshCoefficientPMEnonlocalPressure(mesh.h[1]^(2 * s) * result)
    return nothing
end

function ξ(ρ::Vector{T}, mesh::UniformMeshADE) where {T<:Number}
    return mesh.coefficients.KK * ρ
end

"""
L(ρ)[p] = τ * ∑_k (F_{i_p+1/2e_k} - F_{i_p-1/2*e_k})
"""
function L(ρ::Vector{T}, problem::PMEnonlocalpressureProblem, mesh::UniformMeshADE, τ) where {T<:Number}
    ξ_at_ρ = ξ(ρ, mesh)

    dρ = zeros(T, length(mesh.Ih))
    for p in eachindex(mesh.Ih)
        for k = 1:FVADE.dimension(mesh)
            q = mesh.neighbours_plus[p, k] #i_q = i_p + e_k
            v = -(ξ_at_ρ[q] - ξ_at_ρ[p]) / mesh.h[k]
            if v ≥ 0
                # Inside implicit solver this values ρ < 0 is possible
                Fplus = ρ[p]^(problem.m - 1.) * v
            elseif q <= length(mesh.Ih)
                Fplus = ρ[q]^(problem.m - 1.) * v
            else
                Fplus = 0.0
            end
            q = mesh.neighbours_minus[p, k] #i_q = i_p + e_k
            v = -(ξ_at_ρ[q] - ξ_at_ρ[p]) / mesh.h[k]
            if v ≥ 0
                # Inside implicit solver this values ρ < 0 is possible
                Fminus = ρ[p]^(problem.m - 1.) * v
            elseif q <= length(mesh.Ih)
                Fminus = ρ[q]^(problem.m - 1.) * v
            else
                Fminus = 0.0
            end
            dρ[p] += -(Fplus - Fminus) / mesh.h[k]
        end
    end
    return τ * dρ
end

function implicit_problem(ρ_next, ρ_prev, problem::PMEnonlocalpressureProblem, mesh, τ)
    L_ρ = L(ρ_next, problem, mesh, τ)
    return ρ_next + L_ρ - ρ_prev
end

function iterate(ρ_prev, problem::PMEnonlocalpressureProblem, mesh::UniformMeshADE, τ::Number; abs_tol=1e-3, max_iters=100)
    if isnothing(mesh.Ihplus)
        generate_Ihplus!(mesh)
    end
    if isnothing(mesh.coefficients)
        initialize_matrix!(mesh, problem)
    end

    G(ρ) = implicit_problem(ρ, ρ_prev, problem, mesh, τ)
    ρ_next = FVADE.Newton(G, ρ_prev; abs_tol=abs_tol, max_iters=max_iters)
    # Newton solve may break positivity and mass conservation
    ρ_next = max.(ρ_next, 0.0)
    if sum(ρ_prev) > 0
        ρ_next = ρ_next / sum(ρ_next) * sum(ρ_prev)
    end
    return ρ_next
end

# # function iterate_explicit(ρ_prev, problem::ADEProblem, mesh::UniformMeshADEADE, τ::Number)
# #     ξ_ρ = ξ(ρ_prev, ρ_prev, mesh)
# #     v_ρ = v(ξ_ρ, mesh)
# #     F_ρ = F(ρ_prev, v_ρ, mesh)
# #     L_ρ = L(F_ρ, mesh, τ)
# #     ρ_next = ρ_prev - L_ρ
# #     ρ_next = max.(ρ_next, 0.0)
# #     if sum(ρ_prev) > 0
# #         ρ_next = ρ_next / sum(ρ_next) * sum(ρ_prev)
# #     end
# #     return ρ_next
# # end

# function free_energy(ρ, problem, mesh)
#     free_energy = 0.0
#     vol = cubevolume(mesh.h)
#     free_energy += 0.5 * vol * dot(ρ, (mesh.KK)[1:length(mesh.Ih), :] * ρ)
#     return free_energy
# end