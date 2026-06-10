import FVADE

import FEMFractionalQuadrature

""" 
This mesh will contain all the points to consider
"""
struct Mesh
    h::Float64
    points::Matrix{Float64}
    in_Omega::Matrix{Bool}
    invPDL::Function
end

"""
Returns a matrix KK whose entries are KK_{i1,i2} = omega_{i1, i2}^{(h)}. 
"""
function PDFLinversematrix(s::Float64, mesh::Mesh)
    G(m::Integer, t) = exp(-2 * t) * besseli(abs(m), 2 * t)
    G(m::Vector, t) = prod(G(m[k], t) for k = 1:d)
    (N1, N2) = size(mesh.points)
    F(t) = [G([i1, i2], t) for i1 = -N1:N1, i2 = -N2:N2] / (t^(1 - s) * gamma(s))
    result, _ = quadgk(t -> F(t), 0.0, 100.0)
    return mesh.h^(2 * s) * result
end

function initialize_mesh(N, h, is_in_Omega::Function)::Mesh
    points = [h * [i, j] for i in -N:N, j in -N:N]
    in_Omega = zeros(Bool, size(points, 1), size(points, 2))
    for i in 1:size(points, 1), j in 1:size(points, 2)
        point = points[i, j]
        in_Omega[i, j] = is_in_Omega(point)
    end
    invPDL = s -> nothing # TODO using convolution from FEMFractionalQuadrature
    return Mesh(h, points, in_Omega, invPDL)
end

function initialize_rho(ρ0::Function, mesh::Mesh)::Array{Float64,2}
    ρ = zeros(size(mesh.points, 1), size(mesh.points, 2))
    for i in 1:size(mesh.points, 1), j in 1:size(mesh.points, 2)
        point = mesh.points[i, j]
        if mesh.in_Omega[i, j]
            ρ[i, j] = ρ0(point)
        end
    end
    return ρ
end