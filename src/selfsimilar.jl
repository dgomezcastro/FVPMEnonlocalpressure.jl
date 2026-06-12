using SpecialFunctions

struct PMEnonlocalpressureSSS
    s::Float64
    m::Float64
    d::Integer
    lambda::Float64
    k::Float64
    α::Float64
    function PMEnonlocalpressureSSS(s, m, d)
        α = 2 * (1 + s)
        λ = 1 / (d * (m - 1) + alpha)
        k = d * gamma(d / 2) / ((d * (m - 1) + alpha) * 2^α * gamma(1 + α / 2) * gamma((d + α) / 2))
        new(s, m, d, λ, k, α)
    end
end

function (s::PMEnonlocalpressureSSS)(x, t)::Float64
    y = x / t^s.lambda
    ϕ = (s.k * max(1 - norm(y)^2, 0.0)^(s.α / 2))^(1 / (s.m - 1))
    return t^(-s.lambda * s.d) * ϕ
end