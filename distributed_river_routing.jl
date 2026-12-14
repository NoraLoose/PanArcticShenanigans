# River mouths on a split grid, for NumericalEarth (fjp/net-inflow-glorys; main the same, 2026-12-14). Included into
# NumericalEarth.Lands by panarctic.jl, whose names it uses; to go to NumericalEarth.
#
# NumericalEarth gives each mouth to the one rank whose wet cell is nearest, and that rank spreads the discharge over its
# own wet cells only: a footprint that crosses a seam is cut there, and the owner's cells get all the water. 1 and 2
# GPUs then differ at the mouths near a seam, by a steady flux difference (2026-12-14, 100 km smoke test: T and S at
# (35, 14) and (35, 62) drift linearly, 1e-3 after 2 h; gone with land = false). Here every rank gathers the whole
# domain's wet mask, cell positions, areas and depths (one all_reduce at construction), computes every mouth's footprint
# exactly as one rank does, and keeps the cells it holds. On one rank this is the original computation.
#
# As NumericalEarth's build_river_routing, with the ownership step replaced by those whole-domain arrays.

using Oceananigans.DistributedComputations: concatenate_local_sizes

# Where a rank's piece starts in the whole grid
piece_offsets(arch, Nx, Ny) = (0, 0)

function piece_offsets(arch::Distributed, Nx, Ny)
    ri, rj, _ = arch.local_index
    nx = concatenate_local_sizes(Nx, arch, 1)
    ny = concatenate_local_sizes(Ny, arch, 2)
    return sum(nx[1:ri-1]; init = 0), sum(ny[1:rj-1]; init = 0)
end

# A rank's 2D array placed in the whole grid (zero elsewhere) and summed over the ranks: the whole array on every rank
function whole_domain(piece, arch, offsets, whole_size)
    i₀, j₀ = offsets
    Nx, Ny = size(piece)
    whole = zeros(Float64, whole_size...)
    whole[i₀+1:i₀+Nx, j₀+1:j₀+Ny] .= piece
    return all_reduce(+, whole, arch)
end

# The wet cells of whole-domain arrays, in the order wet_cells gives on one rank (row by row, then sorted by latitude)
function wet_cells(wet, λ, φ)
    Nx, Ny = size(wet)
    wet_i = Int[]; wet_j = Int[]
    wet_λ = Float64[]; wet_φ = Float64[]
    for j in 1:Ny, i in 1:Nx
        wet[i, j] || continue
        push!(wet_i, i); push!(wet_j, j)
        push!(wet_λ, λ[i, j]); push!(wet_φ, φ[i, j])
    end
    order = sortperm(wet_φ)
    return (i = wet_i[order], j = wet_j[order], λ = wet_λ[order], φ = wet_φ[order])
end

function build_river_routing(target_grid, outlet_i, outlet_j, outlet_λ, outlet_φ, outlet_weight;
                             maximum_search_radius = 5,
                             spread_radius = 1.2,
                             maximum_spread_cells = nothing,
                             maximum_weighting_depth = 50)

    arch = architecture(target_grid)
    FT = eltype(target_grid)
    kᴺ = size(target_grid, 3)

    wet_field   = Field{Center, Center, Nothing}(target_grid, Bool)
    area_field  = Field{Center, Center, Nothing}(target_grid)
    depth_field = Field{Center, Center, Nothing}(target_grid)
    launch!(arch, target_grid, :xy, _compute_wet_mask_area_and_depth!,
            wet_field, area_field, depth_field, target_grid, kᴺ)

    cpu_grid = on_architecture(CPU(), underlying_grid(target_grid))
    Nx, Ny = size(target_grid)[1:2]
    λ = [λnode(i, j, 1, cpu_grid, Center(), Center(), Center()) for i in 1:Nx, j in 1:Ny]
    φ = [φnode(i, j, 1, cpu_grid, Center(), Center(), Center()) for i in 1:Nx, j in 1:Ny]

    # The whole domain on every rank
    Nxᵍ, Nyᵍ, _ = global_grid_size(arch, size(target_grid))
    i₀, j₀ = piece_offsets(arch, Nx, Ny)
    whole(piece) = whole_domain(piece, arch, (i₀, j₀), (Nxᵍ, Nyᵍ))
    wet   = whole(Float64.(Array(interior(wet_field))[:, :, 1])) .> 0.5
    area  = whole(Array(interior(area_field))[:, :, 1])
    depth = whole(Array(interior(depth_field))[:, :, 1])
    ocean_cells = wet_cells(wet, whole(λ), whole(φ))

    maximum_degrees = maximum_search_radius * (360 / Nxᵍ + 180 / Nyᵍ) / 2
    held(i, j) = (i₀ < i ≤ i₀ + Nx) & (j₀ < j ≤ j₀ + Ny)

    # Split each mouth's discharge over its plume footprint so no single coastal cell receives a runaway
    # freshwater flux (which drives salinity to zero and crashes the run). Shallow cells take a smaller
    # share because their thinner column dilutes faster for the same flux per unit area.
    contributions = Dict{Tuple{Int, Int}, Vector{Tuple{Int, Int, FT}}}()
    dropped = 0
    for n in eachindex(outlet_i)
        targets = spread_target_cells(ocean_cells, outlet_λ[n], outlet_φ[n], maximum_degrees, spread_radius, maximum_spread_cells)
        if isempty(targets)
            dropped += 1
            continue
        end
        shares = [min(depth[i★, j★], maximum_weighting_depth) for (i★, j★) in targets]
        total_share = sum(shares)
        for ((i★, j★), share) in zip(targets, shares)
            held(i★, j★) || continue
            w = convert(FT, outlet_weight[n] * share / total_share)
            push!(get!(contributions, (i★ - i₀, j★ - j₀), Tuple{Int, Int, FT}[]), (outlet_i[n], outlet_j[n], w))
        end
    end

    if dropped > 0
        @warn string(dropped, " of ", length(outlet_i), " river mouths had no active ocean cell in range and were dropped.")
    end

    target_i = Int[]
    target_j = Int[]
    offsets = Int[1]
    contribution_outlet_i = Int[]
    contribution_outlet_j = Int[]
    contribution_weight = FT[]

    for ((i★, j★), mouths) in contributions
        push!(target_i, i★)
        push!(target_j, j★)
        A = convert(FT, area[i★ + i₀, j★ + j₀])
        for (oi, oj, w) in mouths
            push!(contribution_outlet_i, oi)
            push!(contribution_outlet_j, oj)
            push!(contribution_weight, w / A)
        end
        push!(offsets, length(contribution_outlet_i) + 1)
    end

    return RiverRouting(on_architecture(arch, contribution_outlet_i),
                        on_architecture(arch, contribution_outlet_j),
                        on_architecture(arch, contribution_weight),
                        on_architecture(arch, target_i),
                        on_architecture(arch, target_j),
                        on_architecture(arch, offsets))
end
