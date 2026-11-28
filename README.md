# FV for the PME with non-local pressure

With a terminal located at the project's main folder run:
```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```
To install all dependencies. 

Remember to select the correct julia environment in VSCode by clicking on the bottom left-hand side menu.

You can run the simple example [`scripts/example-2d.jl`](`scripts/example-2d.jl`). It will try to save a video to `figures/`. If `figures/` does not exist, please create it.

The discrete inverse Laplacian is implemented in [DiscreteLaplacianPowers.jl](https://github.com/dgomezcastro/DiscreteLaplacianPowers.jl) and described in [Powers of the Discrete Laplacian](https://github.com/dgomezcastro/DiscreteLaplacianPowers.jl/releases/latest/download/lecture_notes.pdf).
