module FVPMEnonlocalpressure

using ForwardDiff

struct PMEnonlocalpressureProblem
    s::Float64
    m::Float64
end

export initialize_ρ_2d
export point

include("selfsimilar.jl")

include("2d/mesh.jl")
include("2d/equations.jl")

include("1d/mesh.jl")
include("1d/equations.jl")

end # module FVADE
