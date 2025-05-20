module FVPMEnonlocalpressure

using ForwardDiff

struct PMEnonlocalpressureProblem
    s::Float64
    m::Float64
end

import FVADE
UniformMeshADE = FVADE.UniformMeshADE
UniformMeshPlotData = FVADE.UniformMeshADEPlotData
plot_2d = FVADE.plot_2d

include("mesh.jl")
include("equations.jl")


end # module FVADE
