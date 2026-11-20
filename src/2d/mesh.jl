using FFTW
using DiscreteLaplacianPowers: inverseweights2d

""" 
This mesh will contain all the points to consider
"""
struct PMEnonlocalpressure2d
    s::Float64
    m::Float64
    h::Float64
    in_Omega::Matrix{Bool}
    next_to_Omega::Matrix{Bool}
    # invPDL_matrix::Matrix{Float64}
    invPDL_fft::Matrix{Complex}
end

"""
Return the inverse weights on the centered FFT grid.
"""
function PDFLinversematrix(s::Float64, M::Integer, h::Float64; rtol=1e-8, upper_limit=nothing)::Matrix{Float64}
    K = div(M, 2)
    weights = inverseweights2d(s, K; h, rtol)
    # For the even solver grid these offsets put zero displacement at (K, K).
    offsets = (1 - cld(M, 2)):K
    return [weights[abs(i) + 1, abs(j) + 1] for i in offsets, j in offsets]
end

function point(i::Integer, j::Integer, h::Float64, M::Integer)
    K = div(M, 2)
    return h * [i - K, j - K]
end

"""
    N large enough that the points h*[-N,N]^2 ⊃ Ω. rho will be zero outside of Omega.

    It is preferable to have N a power of 2 for FFT efficiency. Use N = 2^ceil(Int64, log2(L / h)) where L is the size of the domain.

    returns a tuple (mesh, rho) where mesh is a Mesh struct and rho is a matrix of the same size as mesh.in_Omega containing the initial condition values.
"""
function initialize_problem2d(; m, s, N, h, is_in_Omega::Function, weights_rtol=1e-8, weights_upper_limit=nothing)::PMEnonlocalpressure2d
    M = 4 * N # To avoid wrap around effects
    in_Omega = zeros(Bool, M, M)
    for i in 1:M, j in 1:M
        p = point(i, j, h, M)
        in_Omega[i, j] = is_in_Omega(p)
    end
    is_next_to_Omega(i, j) = in_Omega[i, j] ||
                             (i > 1 && in_Omega[i-1, j]) ||
                             (i < size(in_Omega, 1) && in_Omega[i+1, j]) ||
                             (j > 1 && in_Omega[i, j-1]) ||
                             (j < size(in_Omega, 2) && in_Omega[i, j+1])
    next_to_Omega = [is_next_to_Omega(i, j) for i = 1:M, j = 1:M]
    invPDL = PDFLinversematrix(s, M, h; rtol=weights_rtol)
    invPDL_fft = fft(invPDL)
    return PMEnonlocalpressure2d(s, m, h, in_Omega, next_to_Omega, invPDL_fft)
end

function initialize_ρ_2d(; problem::PMEnonlocalpressure2d, ρ0::Function)::Matrix{Float64}
    M = size(problem.in_Omega, 1)
    ρ = zeros(M, M)

    for i in 1:M, j = 1:M
        p = point(i, j, problem.h, M)
        if problem.in_Omega[i, j]
            ρ[i, j] = ρ0(p)
        end
    end

    return ρ
end