using LinearAlgebra
using QuadGK, SpecialFunctions

struct MeshCoefficientPMEnonlocalPressure <: FVADE.ProblemCoefficients
    KK::Matrix{Float64}
end

function initialize_matrix!(mesh::UniformMeshADE, problem::PMEnonlocalpressureProblem)
    d = FVADE.dimension(mesh)
    Ih, Ihplus = mesh.Ih, mesh.Ihplus
    s = problem.s
    G(m::Integer, t, h::Real) = exp(-2 * t / h^2) * besseli(abs(m), 2 * t / h^2)
    G(m::Vector, t, h::Vector) = prod(G(m[k], t, h[k]) for k = 1:d)
    F(t) = [G(i - j, t, mesh.h) for i in [Ih; Ihplus], j in Ih] / (t^(1 - s) * gamma(s))
    result, _ = quadgk(t -> F(t), 0.0, 100.0)
    mesh.coefficients = MeshCoefficientPMEnonlocalPressure(result)
    return nothing
end

function ξ(ρ_next::Vector{T}, ρ_prev, problem::PMEnonlocalpressureProblem, mesh::UniformMeshADE) where {T<:Number}
    if isnothing(mesh.coefficients)
        initialize_matrix!(mesh, problem)
    end

    return mesh.coefficients.KK * ρ_next
end

"""
v[p,k] = v_{i_p + 1/2 * e_k}    
"""
# TODO We must cover the neighbours_plus and neighbours_minus
# function v(ξ::Vector{T}, mesh::UniformMeshADE) where {T<:Number}
#     Nh = length(mesh.Ih)
#     d = dimension(mesh)
#     v = Matrix{T}(undef, Nh, d)
#     for p in eachindex(mesh.Ih)
#         for k = 1:d
#             if !isnothing(q)
#                 v[p, k] = -(ξ[q] - ξ[p]) / (mesh.h)
#             else
#                 @error "Adjacency matrix not well constructed"
#             end
#         end
#     end
#     return v
# end

# """
# F[p,k] = F_{i_p + 1/2 * e_k}    
# """
# function F(ρ::Vector{T}, v, problem, mesh::UniformMeshADE) where {T<:Number}
#     Nh = length(mesh.Ih)
#     d = dimension(mesh)
#     F = Matrix{T}(undef, Nh, d)
#     mobupwind(a, b) =
#         max(
#             a^(problem.m - 1),
#             0.0
#         )
#     for p in eachindex(mesh.Ih)
#         for k = 1:d
#             q = mesh.neighbours_plus[p, k] #i_q = i_p + e_k
#             if isnothing(q)
#                 F[p, k] = 0.0
#             elseif v[p, k] ≥ 0
#                 F[p, k] = mobupwind(ρ[p], ρ[q]) * v[p, k]
#             elseif v[p, k] < 0
#                 F[p, k] = mobupwind(ρ[q], ρ[p]) * v[p, k]
#             end
#         end
#     end
#     return F
# end

# """
# L(ρ)[p] = τ * ∑_k (F_{i_p+1/2e_k} - F_{i_p-1/2*e_k})
# """
# function L(F::Matrix{T}, mesh::UniformMeshADE, τ) where {T<:Number}
#     dρ = zeros(T, length(mesh.Ih))
#     for p in eachindex(mesh.Ih)
#         for k = 1:dimension(mesh)
#             dρ[p] += F[p, k] / mesh.h
#             q_minus = mesh.neighbours_minus[p, k] #i_{q_-} = i_p - e_k
#             if !(isnothing(q_minus))
#                 dρ[p] -= F[q_minus, k] / mesh.h
#             end
#         end
#     end
#     return τ * dρ
# end

# function implicit_problem(ρ_next, ρ_prev, problem, mesh, τ)
#     ξ_ρ = ξ(ρ_next, ρ_prev, problem, mesh)
#     v_ρ = v(ξ_ρ, mesh)
#     F_ρ = F(ρ_next, v_ρ, problem, mesh)
#     L_ρ = L(F_ρ, mesh, τ)
#     return ρ_next + L_ρ - ρ_prev
# end

# function iterate(ρ_prev, problem::PMEnonlocalpressureProblem, mesh::UniformMeshADE, τ::Number; abs_tol=1e-3, max_iters=100)
#     G(ρ) = implicit_problem(ρ, ρ_prev, problem, mesh, τ)
#     ρ_next = Newton(G, ρ_prev; abs_tol=abs_tol, max_iters=max_iters)
#     # Newton solve may break positivity and mass conservation
#     ρ_next = max.(ρ_next, 0.0)
#     if sum(ρ_prev) > 0
#         ρ_next = ρ_next / sum(ρ_next) * sum(ρ_prev)
#     end
#     return ρ_next

#     # f(ρ_next, _) = implicit_problem(ρ_next, ρ, F, problem, mesh, τ)
#     # prob = NonlinearProblem(f, ρ, [])
#     # sol = solve(prob, NewtonRaphson(), abstol=1e-3, maxiters=round(Int64, 1e2))
#     # return sol.u
# end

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