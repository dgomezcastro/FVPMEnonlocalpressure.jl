import FVADE

import FEMFractionalQuadrature

""" 
This mesh will contain all the points to consider
"""
struct Mesh
    h::Float64
    in_Omega::Matrix{Bool}
    next_to_Omega::Matrix{Bool}
    invPDL_fft::Matrix{Float64}
end

"""
Returns a matrix KK whose entries are KK_{i1,i2} = omega_{i1, i2}^{(h)}. 
"""
function PDFLinversematrix(s::Float64, M::Integer, h::Float64)::Matrix{Float64}
    G(m::Integer, t) = exp(-2 * t) * besseli(abs(m), 2 * t)
    G(m::Vector, t) = prod(G(m[k], t) for k = 1:d)
    F(t) = [G([i1, i2], t) for i1 = -M:M, i2 = -M:M] / (t^(1 - s) * gamma(s))
    result, _ = quadgk(t -> F(t), 0.0, 100.0)
    return h^(2 * s) * result
end

point(i, j, mesh::Mesh) = mesh.h * [i - size(mesh.in_Omega, 1) ÷ 2, j - size(mesh.in_Omega, 2) ÷ 2]

"""
    N large enough that the points mesh.points[i1, i2] for i1, i2 in -N:N contain all the points in Ω. rho will be zero outside of Omega.

    returns a tuple (mesh, rho) where mesh is a Mesh struct and rho is a matrix of the same size as mesh.in_Omega containing the initial condition values.
"""
function initialize(N, h, is_in_Omega::Function)::Tuple{Mesh,Matrix{Float64}}
    M = 2 * N + 2 # To avoid wrap around effects
    ρ = zeros(M, M)
    in_Omega = zeros(Bool, size(points, 1), size(points, 2))
    for i in 1:(2*M+1), j in 1:(2*M+1)
        point = point(i, j, mesh)
        in_Omega[i, j] = is_in_Omega(point)
        if mesh.in_Omega[i, j]
            ρ[i, j] = ρ0(point)
        end
    end
    next_to_Omega = [in_Omega[i, j] || (i > 1 && in_Omega[i-1, j]) || (i < size(in_Omega, 1) && in_Omega[i+1, j]) || (j > 1 && in_Omega[i, j-1]) || (j < size(in_Omega, 2) && in_Omega[i, j+1]) for i = 1:size(in_Omega, 1), j = 1:size(in_Omega, 2)]
    invPDL_fft = fft(PDFLinversematrix(s, M, h))
    return Mesh(h, points, in_Omega, next_to_Omega, invPDL_fft), ρ
end