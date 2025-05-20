import FVADE

function generate_Ihplus!(mesh::FVADE.UniformMeshADE)
    d = FVADE.dimension(mesh)
    Ihplus = []
    for i in mesh.Ih
        for k = 1:d
            ek = zeros(Int64, d)
            ek[k] = 1
            ivector = collect(i)
            if !((ivector + ek) in mesh.Ih)
                append!(Ihplus, [ivector + ek])
            end
            if !((ivector - ek) in mesh.Ih)
                append!(Ihplus, [ivector - ek])
            end
        end
    end
    unique!(Ihplus)
    mesh.Ihplus = Ihplus

    N = length(mesh.Ih)

    # Update connectivity matrix using the index in [Ih; Ihplus]
    for (p, i) in enumerate(mesh.Ih)
        for k = 1:d
            ek = zeros(Int64, d)
            ek[k] = 1

            if isnothing(mesh.neighbours_plus[p, k])
                index = findfirst(==(i + ek), Ihplus)
                if !isnothing(index)
                    mesh.neighbours_plus[p, k] = N + index
                end
            end
            if isnothing(mesh.neighbours_minus[p, k])
                index = findfirst(==(i - ek), Ihplus)
                if !isnothing(index)
                    mesh.neighbours_minus[p, k] = N + index
                end
            end
        end
    end
    return nothing
end