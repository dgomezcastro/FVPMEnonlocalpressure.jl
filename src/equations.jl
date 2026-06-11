using LinearAlgebra
using QuadGK, SpecialFunctions

function ξ(ρ::Vector{T}, mesh::Mesh) where {T<:Number}
    return real.(ifft(mesh.invPDL_fft .* fft(ρ)))
end

"""
vx[i,j] = v_{ i + 1/2, j}    
"""
function v(ξ::Vector{T}, mesh::Mesh) where {T<:Number}
    M = size(mesh.in_Omega, 1)
    vx = Matrix{T}(undef, size(mesn.points))
    vy = Matrix{T}(undef, size(mesn.points))
    for i = 1:M-1, j = 1:M-1
        if mesh.next_to_Omega[i, j]
            vx[i, j] = -(ξ[i+1, j] - ξ[i-1, j]) / mesh.h
            vy[i, j] = -(ξ[i, j+1] - ξ[i, j-1]) / mesh.h
        end
    end
    return vx, vy
end

"""
Fx[i,j] = F_{i+1/2, j}
"""
function F(ρ::Vector{T}, mesh::Mesh) where {T<:Number}
    ξ_at_ρ = ξ(ρ, mesh)
    vx, vy = v(ξ_at_ρ, mesh)
    M = size(mesh.in_Omega, 1)
    Fx = zeros(T, M)
    Fy = zeros(T, M)
    for i = 1:M-1, j = 1:M-1
        if mesh.next_to_Omega[i, j]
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
    Fx, Fy = F(ρ, mesh)

    dρ = zeros(T, size(Fx))
    for i in 1:size(mesh.points, 1)-1, j in 1:size(mesh.points, 2)-1
        if is_in_Omega[i, j]
            dρ[i, j] = (Fx[i+1, j] - Fx[i, j]) + (Fy[i, j+1] - Fy[i, j])
        end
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
