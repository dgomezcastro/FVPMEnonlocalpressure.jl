using ToeplitzMatrices
using DiscreteLaplacianPowers: inverseweights1d

""" 
This mesh will contain all the points to consider
"""
struct PMEnonlocalpressure1d
    s::Float64
    m::Float64
    h::Float64
    in_Omega::Vector{Bool}
    next_to_Omega::Vector{Bool}
    invPDL_matrix::SymmetricToeplitz
end

"""Return the first Toeplitz column, with inverse weights at offsets 0 through M-1."""
function PDFLinverseweights1d(s, M::Integer, h; rtol=1e-8, upper_limit=nothing)
    return inverseweights1d(s, M - 1; h)
end

function point(i::Integer, h::Float64, M::Integer)
    K = div(M, 2)
    return h * (i - K)
end

"""
    N large enough that the points h*[-N,N] ⊃ Ω. rho will be zero outside of Omega.

    It is preferable to have N a power of 2 for FFT efficiency. Use N = 2^ceil(Int64, log2(L / h)) where L is the size of the domain.

    returns a tuple (mesh, rho) where mesh is a Mesh struct and rho is a matrix of the same size as mesh.in_Omega containing the initial condition values.
"""
function initialize_problem1d(; m, s, N, h, is_in_Omega::Function, weights_rtol=1e-8, weights_upper_limit=nothing)::PMEnonlocalpressure1d
    M = 4 * N # To avoid wrap around effects
    in_Omega = zeros(Bool, M)
    for i in 1:M
        p = point(i, h, M)
        in_Omega[i] = is_in_Omega(p)
    end
    is_next_to_Omega(i) = in_Omega[i] ||
                          (i > 1 && in_Omega[i-1]) ||
                          (i < length(in_Omega) && in_Omega[i+1])
    next_to_Omega = [is_next_to_Omega(i) for i = 1:M]
    invPDL_weights = PDFLinverseweights1d(s, M, h)
    invPDL_matrix = SymmetricToeplitz(invPDL_weights)
    return PMEnonlocalpressure1d(s, m, h, in_Omega, next_to_Omega, invPDL_matrix)
end

function initialize_ρ_1d(; problem::PMEnonlocalpressure1d, ρ0::Function)::Vector{Float64}
    M = size(problem.in_Omega, 1)
    ρ = zeros(M)

    for i in 1:M, j = 1:M
        p = point(i, problem.h, M)
        if problem.in_Omega[i]
            ρ[i] = ρ0(p)
        end
    end

    return ρ
end