using LinearAlgebra
using QuadGK, SpecialFunctions
import NonlinearSolve as NLS

function ξ_fft(ρ::Matrix{T}, problem::PMEnonlocalpressure2d) where {T<:Number}
    M = size(ρ, 1)
    conv = real.(ifft(problem.invPDL_fft .* fft(ρ)))
    return circshift(conv, (div(M, 2) + 1, div(M, 2) + 1))
end

ξ(ρ::Matrix, problem::PMEnonlocalpressure2d) = ξ_fft(ρ, problem)

"""
vx[i,j] = v_{ i + 1/2, j}    
"""
function v(ξ::Matrix{T}, problem::PMEnonlocalpressure2d) where {T<:Number}
    M = size(ξ, 1)
    vx = -(ξ[2:M, 1:(M-1)] - ξ[1:(M-1), 1:(M-1)]) / problem.h
    vy = -(ξ[1:(M-1), 2:M] - ξ[1:(M-1), 1:(M-1)]) / problem.h

    return vx, vy
end

"""
Fx[i,j] = F_{i+1/2, j}
Fy[i,j] = F_{i, j+1/2}
"""
function F(ρ::Matrix{T}, problem::PMEnonlocalpressure2d) where {T<:Number}
    ξ_at_ρ = ξ(ρ, problem)
    vx, vy = v(ξ_at_ρ, problem)
    M = size(problem.in_Omega, 1)
    mob = ρ .^ (problem.m - 1)
    Fx = max.(vx, 0) .* mob[1:(M-1), 1:(M-1)] .+ min.(vx, 0) .* mob[2:M, 1:(M-1)]
    Fy = max.(vy, 0) .* mob[1:(M-1), 1:(M-1)] .+ min.(vy, 0) .* mob[1:(M-1), 2:M]
    return Fx, Fy
end

"""
L(ρ) = τ * ∑_k (F_{i+1/2e_k} - F_{i-1/2*e_k})
"""
function L(ρ::Matrix{T}, problem::PMEnonlocalpressure2d) where {T<:Number}
    Fx, Fy = F(ρ, problem)

    M = size(problem.in_Omega, 1)
    dFx = diff(Fx, dims=1) # (M-2) x (M-1)
    dFy = diff(Fy, dims=2) # (M-1) x (M-2)

    dρ = zeros(T, M, M)
    dρ[2:(M-1), 2:(M-1)] .= problem.in_Omega[2:(M-1), 2:(M-1)] .* (dFx[:, 2:(M-1)] .+ dFy[2:(M-1), :])
    return dρ / problem.h
end

function implicit_problem(ρ_next, ρ_prev, problem::PMEnonlocalpressure2d, τ)
    L_ρ = L(ρ_next, problem)
    return (ρ_next - ρ_prev) / τ + L_ρ
end

to_matrix(u, M) = reshape(u, M, M)
to_vector(ρ, M) = reshape(ρ, M * M, 1)
function iterate(ρ_prev, problem::PMEnonlocalpressure2d, τ::Number; abs_tol=1e-3, max_iters=100)
    M = size(problem.in_Omega, 1)
    f(u, p) = to_vector(implicit_problem(to_matrix(u, M), ρ_prev, problem, τ), M)

    u0 = to_vector(ρ_prev, M)
    prob = NLS.NonlinearProblem(f, u0)
    # u_next = NLS.solve(prob, NLS.Broyden(); abstol=abs_tol).u # Solve using a quasi-Newton method
    u_next = NLS.solve(prob, NLS.SimpleDFSane(); abstol=abs_tol).u # Solve using a quasi-Newton method

    # Solver may break non-negativity
    # ρ_next = max.(to_matrix(u_next, M), 0.0)
    ρ_next = to_matrix(u_next, M)
    return ρ_next
end

function iterate_explicit(ρ_prev, problem::PMEnonlocalpressure2d, τ::Number)
    ρ_next = ρ_prev - τ * L(ρ_prev, problem)
    return ρ_next
end
