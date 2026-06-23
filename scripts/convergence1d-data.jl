include("convergence1d.jl")

ss = [0.49, 0.375, 0.25, 0.125, 0.05]
for s in ss
    println("Solving for s=$s")
    convergence_data1d(s)
end