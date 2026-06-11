module FVPMEnonlocalpressure

using ForwardDiff

struct PMEnonlocalpressureProblem
    s::Float64
    m::Float64
end

include("mesh.jl")
include("equations.jl")


end # module FVADE
