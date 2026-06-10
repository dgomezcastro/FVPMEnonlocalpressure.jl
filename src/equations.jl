using LinearAlgebra
using QuadGK, SpecialFunctions

function ξ(ρ::Vector{T}, mesh::Mesh) where {T<:Number}
    # return conv(mesh.coefficients.KK, ρ)
end

"""
vx[i,j] = v_{ i + 1/2, j}    
"""
function v(ξ::Vector{T}, mesh::Mesh) where {T<:Number}
    Nh = length(mesh.Ih)
    d = dimension(mesh)
    vx = Matrix{T}(undef, size(mesn.points))
    vy = Matrix{T}(undef, size(mesn.points))
    for i = 1:size(mesh.points, 1)-1, j = 1:size(mesh.points, 2)-1
        vx[i, j] = -(ξ[i+1, j] - ξ[i-1, j]) / mesh.h
        vy[i, j] = -(ξ[i, j+1] - ξ[i, j-1]) / mesh.h
    end
    return vx, vy
end

"""
Fx[i,j] = F_{i+1/2, j}
"""
function F(ξ::Vector{T}, mesh::Mesh) where {T<:Number}
    vx, vy = v(ξ, mesh)
    Fx = zeros(T, size(mesh.points))
    Fy = zeros(T, size(mesh.points))
    for i = 1:size(mesh.points, 1)-1, j = 1:size(mesh.points, 2)-1
        if mesh.in_Omega[i, j]
            Fx[i, j] = max(vx[i, j], 0) * mesh.h * ρ[i, j] + min(vx[i, j], 0) * mesh.h * ρ[i+1, j]
            Fy[i, j] = max(vy[i, j], 0) * mesh.h * ρ[i, j] + min(vy[i, j], 0) * mesh.h * ρ[i, j+1]
        end
    end
    return Fx, Fy
end

"""
L(ρ)[p] = τ * ∑_k (F_{i_p+1/2e_k} - F_{i_p-1/2*e_k})
"""
function L(ρ::Vector{T}, problem::PMEnonlocalpressureProblem, mesh::UniformMeshADE, τ) where {T<:Number}
    ξ_at_ρ = ξ(ρ, mesh)

    Fx, Fy = F(ξ_at_ρ, mesh)

    dρ = zeros(T, length(mesh.Ih))
    for i in 1:size(mesh.points, 1)-1, j in 1:size(mesh.points, 2)-1
        dρ[i, j] = (Fx[i+1, j] - Fx[i, j]) + (Fy[i, j+1] - Fy[i, j])
    end
    return τ * dρ
end

function implicit_problem(ρ_next, ρ_prev, problem::PMEnonlocalpressureProblem, mesh, τ)
    L_ρ = L(ρ_next, problem, mesh, τ)
    return ρ_next + L_ρ - ρ_prev
end

function iterate(ρ_prev, problem::PMEnonlocalpressureProblem, mesh::Mesh, τ::Number; abs_tol=1e-3, max_iters=100)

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