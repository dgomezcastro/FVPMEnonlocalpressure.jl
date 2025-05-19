module FVPMEnonlocalpressure

using ForwardDiff

struct PMEnonlocalpressureProblem
    s::Float64
    m::Float64
end

include("mesh.jl")

include("solver.jl")
include("equations.jl")

include("plot_2d.jl")

end # module FVADE
