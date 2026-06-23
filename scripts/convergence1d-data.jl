include("convergence1d.jl")

ss = [0.999, 0.875, 0.75, 0.625, 0.5, 0.375, 0.25, 0.125, 0.05]
for s in ss
    println("Solving for s=$s")
    convergence_data1d(s)
end