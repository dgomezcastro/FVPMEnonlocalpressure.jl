using LinearAlgebra
using QuadGK, SpecialFunctions
import NonlinearSolve as NLS

function ξ(ρ::Vector{T}, problem::PMEnonlocalpressure1d) where {T<:Number}
    M = length(ρ)
    return problem.invPDL_matrix * ρ
end

"""
vx[i,j] = v_{ i + 1/2}    
"""
function v(ξ::Vector{T}, problem::PMEnonlocalpressure1d) where {T<:Number}
    M = size(ξ, 1)
    vx = -(ξ[2:M] - ξ[1:(M-1)]) / problem.h

    return vx
end

"""
Fx[i] = F_{i+1/2}
"""
function F(ρ::Vector{T}, problem::PMEnonlocalpressure1d) where {T<:Number}
    ξ_at_ρ = ξ(ρ, problem)
    vx = v(ξ_at_ρ, problem)
    M = size(problem.in_Omega, 1)
    mob = ρ .^ (problem.m - 1)
    Fx = max.(vx, 0) .* mob[1:(M-1)] .+ min.(vx, 0) .* mob[2:M]
    return Fx
end

"""
L(ρ) = τ * ∑_k (F_{i+1/2e_k} - F_{i-1/2*e_k})
"""
function L(ρ::Vector{T}, problem::PMEnonlocalpressure1d) where {T<:Number}
    Fx = F(ρ, problem)

    M = length(problem.in_Omega)
    dFx = diff(Fx) # (M-2) x (M-1)

    dρ = zeros(T, M)
    dρ[2:(M-1)] .= problem.in_Omega[2:(M-1)] .* dFx[:]
    return dρ / problem.h
end

function implicit_problem(ρ_next, ρ_prev, problem::PMEnonlocalpressure1d, τ)
    L_ρ = L(ρ_next, problem)
    return (ρ_next - ρ_prev) / τ + L_ρ
end

function iterate(ρ_prev, problem::PMEnonlocalpressure1d, τ::Number; abs_tol=1e-3, max_iters=100)
    M = size(problem.in_Omega, 1)
    f(u, p) = implicit_problem(u, ρ_prev, problem, τ)

    prob = NLS.NonlinearProblem(f, ρ_prev)
    # u_next = NLS.solve(prob, NLS.Broyden(); abstol=abs_tol).u # Solve using a quasi-Newton method
    ρ_next = NLS.solve(prob, NLS.SimpleDFSane(); abstol=abs_tol).u # Solve using a quasi-Newton method

    # Solver may break non-negativity
    ρ_next = max.(ρ_next, 0.0)
    return ρ_next
end

function iterate_explicit(ρ_prev, problem::PMEnonlocalpressure1d, τ::Number)
    ρ_next = ρ_prev - τ * L(ρ_prev, problem)
    return ρ_next
end
