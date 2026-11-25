import FVPMEnonlocalpressure
using ProgressMeter
using LinearAlgebra
using JLD2

simulation_name = "no-comparison"

L = 5.0
is_in_Omega(x) = (-L < x[1] < L && -L < x[2] < L)
h = L * 2^-6.
N = 2^ceil(Int64, log2(L / h))

s = 0.5
m = 2.0
R = 0.8
u = FVPMEnonlocalpressure.PMEnonlocalpressureSSS(s=s, d=2, R=R)
e1 = [1.0, 0.0]
t0 = 0.5
ρ01 = x -> u(x - 2 * R * e1, t0)
ρ02 = x -> u(x - 2 * R * e1, t0) + 4 * u(x + 2 * R * e1, t0)

println("Initializing problem")
@time problem = FVPMEnonlocalpressure.initialize_problem2d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ1 = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=ρ01, problem=problem)
ρ2 = FVPMEnonlocalpressure.initialize_ρ_2d(ρ0=ρ02, problem=problem)

τ = 0.1 * h
T = 5.1
Nt = ceil(Int64, T / τ) + 1
ts = [(n - 1) * τ for n in 1:Nt]

# ρ vanishes outside Ω, so only the bounding box of Ω is stored
M = size(problem.in_Omega, 1)
is = findall(vec(any(problem.in_Omega, dims=2)))
js = findall(vec(any(problem.in_Omega, dims=1)))
is = (first(is)-1):(last(is)+1)
js = (first(js)-1):(last(js)+1)
xs = [FVPMEnonlocalpressure.point(i, 1, problem.h, M)[1] for i in is]
ys = [FVPMEnonlocalpressure.point(1, j, problem.h, M)[2] for j in js]
in_Omega = problem.in_Omega[is, js]

ρ1s = zeros(length(is), length(js), Nt)
ρ2s = zeros(length(is), length(js), Nt)

iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

println("Solving")
p = Progress(Nt)
for n in 1:Nt
    global ρ1, ρ2
    ρ1s[:, :, n] .= ρ1[is, js]
    ρ2s[:, :, n] .= ρ2[is, js]
    if n < Nt
        ρ1 = iterate(ρ1)
        ρ2 = iterate(ρ2)
    end
    next!(p)
end

jldsave("figures/$simulation_name.jld2";
    simulation_name,
    # parameters
    s, m, d=2, L, h, tau=τ, T, R, t0, shift=2 * R * e1, weight2=4.0,
    # mesh: ρ1s[i, j, n] is the value at (xs[i], ys[j]) at time ts[n]
    xs, ys, in_Omega, ts,
    # point values
    rho1=ρ1s, rho2=ρ2s,
)
println("Saved figures/$simulation_name.jld2")
