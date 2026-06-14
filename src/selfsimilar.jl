using SpecialFunctions, LinearAlgebra

struct PMEnonlocalpressureSSS
    s::Float64
    m::Float64
    R::Float64
    d::Integer
    λ::Float64
    k::Float64
    α::Float64
    function PMEnonlocalpressureSSS(s, m, d; R=1.0)
        α = 2 * (1 + s)
        λ = 1 / (d * (m - 1) + α)
        k = d * gamma(d / 2) / ((d * (m - 1) + α) * 2^α * gamma(1 + α / 2) * gamma((d + α) / 2))
        new(s, m, R, d, λ, k, α)
    end
end

function (s::PMEnonlocalpressureSSS)(x, t)::Float64
    y = x / t^s.λ
    ϕ = (s.k * max(s.R^2 - norm(y)^2, 0.0)^(s.α / 2))^(1 / (s.m - 1))
    return t^(-s.λ * s.d) * ϕ
end