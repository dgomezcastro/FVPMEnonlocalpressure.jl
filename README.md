# FV for the PME with non-local pressure

With a terminal located at the project's main folder run:
```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```
To install all dependencies. 

Remember to select the correct julia environment in VSCode by clicking on the bottom left-hand side menu.

You can run the simple example [`scripts/example-2d.jl`](`scripts/example-2d.jl`). It will try to save a video to `figures/`. If `figures/` does not exist, please create it.

The solver uses DiscreteLaplacianPowers.jl for the weights of `(-Δ_h)^(-s)`.
The inverse kernel exists for `0 < s < 1/2` in one dimension and `0 < s < 1`
in two dimensions. The 1D weights use a closed form. In 2D, `weights_rtol`
controls quadrature accuracy. Both initializers still accept the legacy
`weights_upper_limit` keyword, which has no effect on the full inverse kernel.
