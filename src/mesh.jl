using FFTW

""" 
This mesh will contain all the points to consider
"""
struct PMEnonlocalpressure
    s::Float64
    m::Float64
    h::Float64
    in_Omega::Matrix{Bool}
    next_to_Omega::Matrix{Bool}
    invPDL_matrix::Matrix{Float64}
    invPDL_fft::Matrix{Complex}
end

"""
Returns a matrix KK whose entries are KK_{i1,i2} = omega_{i1, i2}^{(h)}. 
"""
function PDFLinversematrix(s::Float64, M::Integer, h::Float64)::Matrix{Float64}
    K = div(M - 1, 2)
    G(m::Integer, t) = besselix(abs(m), 2 * t) # = exp(-2 * t) * besseli(abs(m), 2 * t)
    G(m::Vector, t) = G(m[1], t) * G(m[2], t)
    F(t) = [G([i1, i2], t) for i1 = -K:K, i2 = -K:K] / (t^(1 - s) * gamma(s)) # Use the symmetry to construct
    result, _ = quadgk(t -> F(t), 0.0, 10^8)
    return h^(2 * s) * result
end

function point(i::Integer, j::Integer, h::Float64, M::Integer)
    K = div(M - 1, 2)
    return h * [i - K, j - K]
end

"""
    N large enough that the points mesh.points[i1, i2] for i1, i2 in -N:N contain all the points in Ω. rho will be zero outside of Omega.

    returns a tuple (mesh, rho) where mesh is a Mesh struct and rho is a matrix of the same size as mesh.in_Omega containing the initial condition values.
"""
function initialize_problem(; m, s, N, h, is_in_Omega::Function)::PMEnonlocalpressure
    M = 4 * N + 1 # To avoid wrap around effects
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
    invPDL = PDFLinversematrix(s, M, h)
    invPDL_fft = fft(invPDL)
    return PMEnonlocalpressure(s, m, h, in_Omega, next_to_Omega, invPDL, invPDL_fft)
end

function initialize_ρ(; problem::PMEnonlocalpressure, ρ0::Function)::Matrix{Float64}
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