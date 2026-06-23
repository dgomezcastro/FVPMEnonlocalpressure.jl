using ToeplitzMatrices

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

"""
Returns a vector KK whose entries are KK_{i1} = omega_{i1}^{(h)} in dimension d=1. 
"""
function PDFLinverseweights1d_analytic(s::Float64, M::Integer, h::Float64; rtol=1e-8, upper_limit=10^8)::Vector{Float64}
    pdl = [K_1d(i1, s) for i1 = 0:(M-1)]
    return h^(2 * s) * pdl
end

function K_1d(m, s)
    coeff = (4^(-s) * gamma(1/2 - s)) / (sqrt(pi) * gamma(s))

    if m < 100
        ratio = gamma(m+s)/gamma(m + 1-s)
    else
        ratio = exp(loggamma(m + s) - loggamma(m + 1 - s))
    end

    return coeff*ratio
end

function PDFLinverseweights1d_quadgk(s::Float64, M::Integer, h::Float64; rtol=1e-8, upper_limit=10^8)::Vector{Float64}
    G(m::Integer, t) = besselix(m, 2 * t) # = exp(-2 * t) * besseli(m, 2 * t), m ≥ 0
    # G(±m₁, ±m₂, t) = G(m₁, m₂, t): only (K+1)² unique entries needed
    F(t) = [G(i1, t) for i1 = 0:(M-1)] / (t^(1 - s) * gamma(s))
    unique_vals, _ = quadgk(t -> F(t), 0.0, upper_limit, rtol=rtol)
    # Fill full M×M matrix by symmetry: KK[i1,i2] = unique_vals[|i1|+1, |i2|+1]
    return h^(2 * s) * unique_vals
end

PDFLinverseweights1d(s::Float64, M::Integer, h::Float64; rtol=1e-8, upper_limit=10^8)::Vector{Float64} = PDFLinverseweights1d_analytic(s, M, h)


function point(i::Integer, h::Float64, M::Integer)
    K = div(M, 2)
    return h * (i - K)
end

"""
    N large enough that the points h*[-N,N] ⊃ Ω. rho will be zero outside of Omega.

    It is preferable to have N a power of 2 for FFT efficiency. Use N = 2^ceil(Int64, log2(L / h)) where L is the size of the domain.

    returns a tuple (mesh, rho) where mesh is a Mesh struct and rho is a matrix of the same size as mesh.in_Omega containing the initial condition values.
"""
function initialize_problem1d(; m, s, N, h, is_in_Omega::Function, weights_rtol=1e-8, weights_upper_limit=10^8)::PMEnonlocalpressure1d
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
    invPDL_weights = PDFLinverseweights1d(s, M, h, rtol=weights_rtol, upper_limit=weights_upper_limit)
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