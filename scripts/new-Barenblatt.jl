import FVPMEnonlocalpressure
using ProgressMeter
using Plots, LaTeXStrings, Printf, Measures, PrettyNumbers, ColorSchemes
using LinearAlgebra

L = 4.0
is_in_Omega(x) = -L < x < L
s = 0.25
m = 4.0

simulation_name = "newBarenblatt-m=$m"


ρ0 = x -> (abs(x-1) < 0.5) + 0.5*(abs(x+1) < 0.5)

β = 1 / (1*(m-1)+2*(1-s))

h = L * 2^-7
N = 2^ceil(Int64, log2(L / h))
problem = FVPMEnonlocalpressure.initialize_problem1d(s=s, m=m, N=N, h=h, is_in_Omega=is_in_Omega)
ρ = FVPMEnonlocalpressure.initialize_ρ_1d(ρ0=ρ0, problem=problem)
ρ_initial = copy(ρ)

τ = h
T = 500.0
N = ceil(Int64, T / τ) + 1

τstring = sprint(io -> pretty_number(io, τ, backend=Val(:latex)))
hstring = sprint(io -> pretty_number(io, h, backend=Val(:latex)))
plottitle = "\$s=$s, m=$m, \\Omega = (-$L,$L), \\beta=$(round(β,digits=3)), h = $hstring, \\tau=$τstring\$"
open("figures/$simulation_name.tex", "w") do file
    write(file, plottitle)
end

@show h * sum(ρ)

println("Solving")
p = Progress(N)

M = size(problem.in_Omega, 1)
xs = [FVPMEnonlocalpressure.point(i, problem.h, M)[1] for i = 1:M]


iterate(ρ) = FVPMEnonlocalpressure.iterate(ρ, problem, τ; abs_tol=1e-10)

Ts_to_plot = [0.5, 7, 20, 100, 300]
ks_to_plot = floor.(Int64, Ts_to_plot ./ τ) .+ 1




# anim = @animate for n in 1:N
for n in 1:N
    global ρ

    if n in ks_to_plot
        # @show n
        t = (n - 1) * τ
        # timetitle = @sprintf("\$t= %.3f\$", t)
        ys = xs*(1+t)^(-β)
        A = (1+t)^(β)
        # newL = L*(1+t)^(-β)


        plot(
            xlabel=L"x",
            # ylabel=L"(1+t)^{\beta} \rho(t,x (1+t)^{\beta})",
            ylims=(0.0, 1.1),
            xlims=(-2, 2),
            left_margin=4mm,
            legend=:topleft,
            width=(600, 400),
            titlefontsize=18,
            guidefontsize=18,
            tickfontsize=16,
            legendfontsize=12,)
        plot!(
            xs,
            ρ_initial,
            color=:grey,
            linewidth=3,
            linestyle=:dot,
            label=""#L"t=0.0"
        )

        plot!(
            ys,
            A*ρ,
            color=:blue,
            linewidth=3,
            label="",#latexstring("t=$t"),
            #L"(1+t)^{\beta} \rho(t,x (1+t)^{-\beta})"
        )
        # plot!([-newL, -newL], [-1.0, 1.0], color=:black, linestyle=:dash, label="")
        # plot!([newL, newL], [-1.0, 1.0], color=:black, linestyle=:dash, label="")
        # plot!(xs, ρ_initial, linestyle=:dash, label=L"\rho_0(x)")
        savefig("figures/$simulation_name-t=$t.pdf")

    end

    ρ = iterate(ρ)
    next!(p)
end
t = T
ys = xs*(1+t)^(-β)
A = (1+t)^(β)
# newL = L*(1+t)^(-β)

plot(
    xlabel=L"x",
    # ylabel=L"(1+t)^{\beta} \rho(t,x (1+t)^{-\beta})",
    ylims=(0.0, 1.1),
    xlims=(-2, 2),
    left_margin=4mm,
    legend=:topleft,
    width=(600, 400),
    titlefontsize=18,
    guidefontsize=18,
    tickfontsize=16,
    legendfontsize=12,)
plot!(xs, ρ_initial, color=:grey, linewidth=3, linestyle=:dot,
    label="",#L"t=0.0"
)

plot!(
    ys,
    A*ρ,
    color=:blue,
    linewidth=3,
    #L"(1+t)^{\beta} \rho(t,x (1+t)^{-\beta})"
    label="",#latexstring("t=$t"), 
)

savefig("figures/$simulation_name-t=$t.pdf")


# mp4(anim, "figures/$simulation_name.mp4")