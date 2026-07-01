include("convergence2d.jl")

L = 2.5
h = L*2^-5
τ = 0.1 * h
s = 0.25

@show h, τ
err = error(L=L, h=h, τ=τ, s=s, T=0.01, weights_rtol=1e-12, weights_upper_limit=5*10^8)
@show err
