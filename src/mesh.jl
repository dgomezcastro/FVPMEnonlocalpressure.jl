using SpecialFunctions, QuadGK

"""
Mesh for ADE
- h vector so that x_i = i * h[i]
- Ih = [i ∈ Z^d such that x_i ∈ Ω]
- Ihplus = [i ∈ Z^d such that x_i ∉ Ω but x_{i ± e_k} ∈ Ω for some k]
- neighbours_plus[p,k] = q for p in Ih and k in 1, ⋯, d 
    - if q∈N then i_q in [Ih, Ihplus] such that x_{i_q} = x_{i_p + e_k} ∈ Ω
    - q=nothing then x_{i_p + e_k} ∉ Ω
- neighbours_minus[p,k] = q for p in Ih and k in 1, ⋯, d
    - if q∈N then i_q in [Ih, Ihplus] such that x_{i_q} = x_{i_p - e_k} ∈ Ω
    - q=nothing then x_{i_p - e_k} ∉ Ω
"""

abstract type UniformMeshPlotData end
abstract type ProblemCoefficients end

using LinearAlgebra

mutable struct UniformMesh
    const h::Float64
    const Ih::Vector{Vector{Int64}}
    const Ihplus::Vector{Vector{Int64}}
    const neighbours_plus::Matrix{Union{Int64,Nothing}}
    const neighbours_minus::Matrix{Union{Int64,Nothing}}
    coefficients::Union{ProblemCoefficients,Nothing}
    plotting_object::Union{UniformMeshPlotData,Nothing}
end
function UniformMesh(; is_in_Omega, h::Real, mesh_limits)
    d = length(mesh_limits)

    Ih, Ihplus = generate_Ih(is_in_Omega, h, mesh_limits)
    d = length(mesh_limits)
    neighbours_plus = find_neighbours_plus(Ih, Ihplus, d)
    neighbours_minus = find_neighbours_minus(Ih, Ihplus, d)
    return UniformMesh(h, Ih, Ihplus, neighbours_plus, neighbours_minus, nothing, nothing)
end

function dimension(mesh::UniformMesh)
    length(mesh.Ih[1])
end
function cubevolume(h::Vector)
    return prod(h for h in h)
end

function x(i::Vector{Int64}, h::Real)::Vector{Float64}
    return i * h
end

function generate_Ih(is_in_Omega::Function, h::Real, mesh_limits::Vector)
    d = length(mesh_limits)
    if d == 1
        range = floor(Int64, mesh_limits[1][1] / h):ceil(Int64, mesh_limits[1][2] / h)
        Ih = [[i] for i in range if is_in_Omega(x([i], h))]
    else
        cube_zip = floor(Int64, mesh_limits[1][1] / h):ceil(Int64, mesh_limits[1][2] / h)
        for k in 2:d
            cube_zip = Iterators.product(cube_zip, floor(Int64, mesh_limits[k][1] / h):ceil(Int64, mesh_limits[k][2] / h))
        end
        Ih = [collect(i) for i in cube_zip if is_in_Omega(x(collect(i), h))]
        Ihplus = []
        for k=1:d
            ek = zeros(Int64, d)
            ek[k] = 1
            append!(Ihplus,[collect(i) for i in cube_zip if is_in_Omega(x(collect(i)+ek, h))])
        end
        setdiff(Ihplus, Ih)
        unique!(Ihplus)
    end
    return Ih, Ihplus
end

function find_neighbours_plus(Ih, Ihplus, d)::Matrix{Union{Int64,Nothing}}
    Nh = length(Ih)
    neighbours = Matrix{Union{Int64,Nothing}}(undef, Nh, d)
    for (p, i) in enumerate(Ih)
        for k = 1:d
            ek = zeros(Int64, d)
            ek[k] = 1
            neighbours[p, k] = findfirst(==(i + ek), [Ih; Ihplus])
        end
    end
    return neighbours
end


function find_neighbours_minus(Ih, Ihplus, d)::Matrix{Union{Int64,Nothing}}
    Nh = length(Ih)
    neighbours = Matrix{Union{Int64,Nothing}}(undef, Nh, d)
    for (p, i) in enumerate(Ih)
        for k = 1:d
            ek = zeros(Int64, d)
            ek[k] = 1
            neighbours[p, k] = findfirst(==(i - ek), [Ih; Ihplus])
        end
    end
    return neighbours
end

function initialize_ρ(ρ0::Function, mesh)::Vector
    return [Float64(ρ0(x(i, mesh.h))) for i in mesh.Ih]
end