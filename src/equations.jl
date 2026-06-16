using LinearAlgebra
using QuadGK, SpecialFunctions
import NonlinearSolve as NLS

function ξ_fft(ρ::Matrix{T}, problem::PMEnonlocalpressure) where {T<:Number}
    M = size(ρ, 1)
    conv = real.(ifft(problem.invPDL_fft .* fft(ρ)))
    return circshift(conv, (div(M, 2) + 1, div(M, 2) + 1))
end

ξ(ρ::Matrix, problem::PMEnonlocalpressure) = ξ_fft(ρ, problem)

"""
vx[i,j] = v_{ i + 1/2, j}    
"""
function v(ξ::Matrix{T}, problem::PMEnonlocalpressure) where {T<:Number}
    M = size(problem.in_Omega, 1)
    vx = [problem.next_to_Omega[i, j] ?
          -(ξ[i+1, j] - ξ[i, j]) / problem.h :
          zero(T)
          for i = 1:M-1, j = 1:M-1]
    vy = [problem.next_to_Omega[i, j] ?
          -(ξ[i, j+1] - ξ[i, j]) / problem.h :
          zero(T)
          for i = 1:M-1, j = 1:M-1]
    return vx, vy
end

"""
Fx[i,j] = F_{i+1/2, j}
Fy[i,j] = F_{i, j+1/2}
"""
function F(ρ::Matrix{T}, problem::PMEnonlocalpressure) where {T<:Number}
    ξ_at_ρ = ξ(ρ, problem)
    vx, vy = v(ξ_at_ρ, problem)
    M = size(problem.in_Omega, 1)
    Fx = [problem.next_to_Omega[i, j] ?
          max(vx[i, j], 0) * ρ[i, j]^(problem.m - 1) + min(vx[i, j], 0) * ρ[i+1, j]^(problem.m - 1) :
          zero(T)
          for i = 1:M-1, j = 1:M-1]
    Fy = [problem.next_to_Omega[i, j] ?
          max(vy[i, j], 0) * ρ[i, j]^(problem.m - 1) + min(vy[i, j], 0) * ρ[i, j+1]^(problem.m - 1) :
          zero(T)
          for i = 1:M-1, j = 1:M-1]
    return Fx, Fy
end

"""
L(ρ) = τ * ∑_k (F_{i+1/2e_k} - F_{i-1/2*e_k})
"""
function L(ρ::Matrix{T}, problem::PMEnonlocalpressure) where {T<:Number}
    Fx, Fy = F(ρ, problem)

    M = size(problem.in_Omega, 1)
    dρ = [problem.in_Omega[i, j] ?
          (Fx[i, j] - Fx[i-1, j]) + (Fy[i, j] - Fy[i, j-1]) :
          zero(T)
          for i = 1:M, j = 1:M]
    return dρ / problem.h
end

function implicit_problem(ρ_next, ρ_prev, problem::PMEnonlocalpressure, τ)
    L_ρ = L(ρ_next, problem)
    return ρ_next + τ * L_ρ - ρ_prev
end

to_matrix(u, M) = reshape(u, M, M)
to_vector(ρ, M) = reshape(ρ, M * M, 1)
function iterate(ρ_prev, problem::PMEnonlocalpressure, τ::Number; abs_tol=1e-3, max_iters=100)
    M = size(problem.in_Omega, 1)
    f(u, p) = to_vector(implicit_problem(to_matrix(u, M), ρ_prev, problem, τ), M)

    u0 = to_vector(ρ_prev, M)
    prob = NLS.NonlinearProblem(f, u0)
    u_next = NLS.solve(prob, NLS.Broyden(); abstol=abs_tol).u # Solve using a quasi-Newton method

    # Solver may break non-negativity
    # ρ_next = max.(to_matrix(u_next, M), 0.0)
    ρ_next = to_matrix(u_next, M)
    return ρ_next
end

function iterate_explicit(ρ_prev, problem::PMEnonlocalpressure, τ::Number)
    ρ_next = ρ_prev - τ * L(ρ_prev, problem)
    return ρ_next
end
