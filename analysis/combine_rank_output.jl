# Combine a split run's per-rank output (arctic_ocean_rank0.jld2, arctic_ocean_rank1.jld2, …) into the files a run on
# one GPU writes (arctic_ocean.jld2, …), in the same folder, so every analysis reads a split run unchanged (multi-GPU
# roadmap, Day 2.3; patch 317). In a CPU REPL in the folder of `fjp/distributed-gpus`, in a fresh module:
#
#     empty!(Base.ARGS); append!(Base.ARGS, ["config_budget_split_5d.toml", "--against", "budget_serial_5d"])
#     @eval module CombineRanks1; include("analysis/combine_rank_output.jl"); end
#
# Options after the config:
#   --against DIR   a run of the same config on one GPU (files without a rank suffix; a folder, or an experiment name in
#                   this worktree's output folder): after combining, compares the grids and every saved field,
#                   iteration by iteration (the acceptance test of the combining itself)
#   --force         overwrite combined files that already exist (refused otherwise: the folder may hold a one-GPU run)
#
# Files: those named in config.jl (arctic_ocean, arctic_sea_ice, arctic_free_surface); one missing on every rank is
# skipped. Checkpoints are not combined (a restart reads its own rank's file).
#
# What a combined file holds, as JLD2Writer writes it on one GPU:
#   serialized/grid           the whole grid: a ConformalConicGrid with rank 1's projection (its map is the whole
#                             grid's) over the summed sizes, as the run's own reconstruct_global_grid builds it, with
#                             the ranks' sea floors (each
#                             rank's piece of the child grid, the blending toward GLORYS near the open sides included)
#                             as the same kind of immersed bottom
#   timeseries/t/<iteration>  copied from rank 1 (all ranks save at the same iterations; checked)
#   timeseries/<name>/<iteration>
#                             the ranks' saved arrays placed side by side in x (the grid is split in x only): rank 1's
#                             west halo and interior, the interiors of the middle ranks, the last rank's interior (with
#                             its extra face for x-face fields) and east halo. The halos in y and z are the ranks' own
#                             (not split there). The seam halos are dropped: they are copies of a neighbour's interior.
#   timeseries/<name>/serialized/location, indices   copied from rank 1
#   timeseries/<name>/serialized/boundary_conditions nothing: the ranks' conditions are halo exchanges, meaningless on
#                             the whole grid (as Oceananigans' own combining, combined_field_time_series)
# Model properties under serialized/ (closure, buoyancy, …) are not copied; no analysis reads them.

include("../config.jl")

using Oceananigans
using Oceananigans.Architectures: architecture
using Oceananigans.Grids: halo_size, topology
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid, PartialCellBottom, GridFittedBottom
using Oceananigans.Grids: cpu_face_constructor_z
using Oceananigans.OrthogonalSphericalShellGrids: OrthogonalSphericalShellGrids, ConformalConicGrid
using JLD2, Printf

# Each rank file serializes that rank's architecture, MPI communicator included, which JLD2 writes as an empty type and
# cannot rebuild in a process without MPI ("MPI.Comm has 32 bytes, but written type was empty", then a MethodError in
# `convert`, 20 Dec). Read it back as COMM_NULL: nothing here communicates (patch 319).
const combine_MPI = Oceananigans.DistributedComputations.MPI
Base.convert(::Type{combine_MPI.Comm}, ::JLD2.ReconstructedSingleton{:Comm}) = combine_MPI.COMM_NULL

combine_against = let i = findfirst(==("--against"), Base.ARGS)
    isnothing(i) ? nothing : Base.ARGS[i + 1]
end
# A folder name that is not a folder from here: an experiment in this worktree's output folder
!isnothing(combine_against) && !isdir(combine_against) && (combine_against = joinpath(paths["output_dir"], combine_against))
!isnothing(combine_against) && !isdir(combine_against) && error("--against: no folder $combine_against")
combine_force = "--force" in Base.ARGS

# The rank files of a serial output path (…/arctic_ocean.jld2 → …/arctic_ocean_rank0.jld2, …), in rank order
function combine_rank_files(path)
    base = splitext(path)[1]
    files = String[]
    while isfile("$(base)_rank$(length(files)).jld2")
        push!(files, "$(base)_rank$(length(files)).jld2")
    end
    return files
end

combine_iterations(group) = sort(filter(k -> all(isdigit, k), keys(group)), by = k -> parse(Int, k))

# A rank's sea floor (interior, nx × ny): a Field, or a plain array with halos
function combine_bottom_interior(b, nx, ny, H)
    b isa Oceananigans.Fields.AbstractField && return Array(interior(b, :, :, 1))
    a = parent(b)
    return Array(a[H+1:H+nx, H+1:H+ny, 1])
end

# The whole underlying grid, built as the branch's own reconstruct_global_grid does in a run
# (distributed_conformal_conic_grid.jl): the projection of rank 1, whose map is the whole grid's (its offsets are 0),
# over the summed sizes. (Oceananigans 0.118.3's offline reconstruct_global_grid_from_files writes its halos out of
# bounds for these grids, BoundsError in assemble_global_2d_array, 20 Dec: not used; patch 320.)
function combine_global_underlying(first_grid, Nx)
    m  = first_grid.conformal_mapping
    FT = eltype(first_grid)
    _, Ny, Nz = size(first_grid)
    degrees(x) = OrthogonalSphericalShellGrids.radians_to_degrees(FT, x)
    return ConformalConicGrid(CPU(), FT;
                              size = (Nx, Ny, Nz),
                              halo = halo_size(first_grid),
                              x = (m.x₁, m.x₁ + convert(FT, Nx) * m.Δx),
                              y = (m.y₁, m.y₁ + convert(FT, Ny) * m.Δy),
                              z = cpu_face_constructor_z(first_grid),
                              topology = (Bounded, Bounded, topology(first_grid, 3)),
                              standard_parallels = (degrees(m.standard_parallel_1), degrees(m.standard_parallel_2)),
                              central_longitude = degrees(m.central_longitude),
                              latitude_of_origin = degrees(m.latitude_of_origin),
                              false_easting = m.false_easting,
                              false_northing = m.false_northing,
                              radius = m.radius,
                              warn = false)
end

# The whole grid from the ranks' serialized grids (ordered by their x position): the underlying grid as above, with the
# ranks' sea floors side by side as the same kind of immersed bottom
function combine_global_grid(local_grids)
    underlying = [g isa ImmersedBoundaryGrid ? g.underlying_grid : g for g in local_grids]
    Nx = sum(size(u, 1) for u in underlying)
    global_underlying = combine_global_underlying(first(underlying), Nx)
    first(local_grids) isa ImmersedBoundaryGrid || return global_underlying

    H = halo_size(first(underlying))[1]
    bottoms = [combine_bottom_interior(g.immersed_boundary.bottom_height, size(g, 1), size(g, 2), H) for g in local_grids]
    bottom = reduce(vcat, bottoms)   # x first
    ib₀ = first(local_grids).immersed_boundary
    ib = hasproperty(ib₀, :minimum_fractional_cell_height) ?
         PartialCellBottom(bottom, ib₀.minimum_fractional_cell_height) : GridFittedBottom(bottom)
    return ImmersedBoundaryGrid(global_underlying, ib; active_cells_map = false)
end

# The ranks' saved arrays of one output side by side in x (the parent's x indices taken from rank r of P)
function combine_arrays(arrays, nxs, Hx)
    P = length(arrays)
    pieces = map(1:P) do r
        a = arrays[r]
        first_i = r == 1 ? 1 : Hx + 1
        last_i  = r == P ? size(a, 1) : Hx + nxs[r]
        selectdim(a, 1, first_i:last_i)
    end
    all(p -> size(p)[2:end] == size(first(pieces))[2:end], pieces) || error("ranks' arrays differ beyond x: $(size.(arrays))")
    return cat(pieces...; dims = 1)
end

function combine_file(path; force = false)
    files = combine_rank_files(path)
    isempty(files) && (println("$(basename(path)): no rank files, skipped"); return nothing)
    isfile(path) && !force && error("$path exists (a run on one GPU, or an earlier combining): --force to overwrite")

    handles = jldopen.(files)
    try
        local_grids = [h["serialized/grid"] for h in handles]
        archs = [architecture(g isa ImmersedBoundaryGrid ? g.underlying_grid : g) for g in local_grids]
        Px, Py, _ = first(archs).ranks
        Py == 1 || error("split in y ($(first(archs).ranks)): only splits in x are combined")
        length(files) == Px || error("$(length(files)) rank files for a partition $(first(archs).ranks)")
        order = sortperm([a.local_index[1] for a in archs])
        handles, local_grids = handles[order], local_grids[order]
        nxs = [size(g, 1) for g in local_grids]
        Hx = halo_size(first(local_grids))[1]

        grid = combine_global_grid(local_grids)
        Nx, Ny, Nz = size(grid)
        Nx == sum(nxs) || error("combined grid has Nx = $Nx, the ranks $(nxs)")

        iterations = combine_iterations(handles[1]["timeseries/t"])
        for h in handles[2:end]
            combine_iterations(h["timeseries/t"]) == iterations || error("the ranks saved at different iterations")
        end
        outputs = filter(!=("t"), collect(keys(handles[1]["timeseries"])))

        jldopen(path, "w") do out
            out["serialized/grid"] = grid
            for n in iterations
                out["timeseries/t/$n"] = handles[1]["timeseries/t/$n"]
            end
            for name in outputs
                location = handles[1]["timeseries/$name/serialized/location"]
                location[1] === Nothing && error("$name: reduced in x, cannot be placed side by side")
                out["timeseries/$name/serialized/location"] = location
                out["timeseries/$name/serialized/indices"] = handles[1]["timeseries/$name/serialized/indices"]
                out["timeseries/$name/serialized/boundary_conditions"] = nothing
                for n in combine_iterations(handles[1]["timeseries/$name"])
                    out["timeseries/$name/$n"] = combine_arrays([h["timeseries/$name/$n"] for h in handles], nxs, Hx)
                end
            end
        end
        @printf("%s: %d ranks (x sizes %s), %d × %d × %d, %d outputs (%s), %d saves → %s\n", basename(path), Px,
                join(nxs, " + "), Nx, Ny, Nz, length(outputs), join(outputs, ", "), length(iterations), path)
    finally
        close.(handles)
    end
    return path
end

# The interior of a saved array: H stripped from every dimension longer than 2H (not the single level of η or the ice)
combine_interior(a, H) = map(n -> n > 2H ? (H+1:n-H) : (1:n), size(a))

# A combined file against the same file of a run on one GPU: grids, then every output and iteration saved in both
function combine_compare(path, serial_path)
    isfile(serial_path) || (println("$serial_path: not found, not compared"); return nothing)
    jldopen(path) do a
        jldopen(serial_path) do b
            ga, gb = a["serialized/grid"], b["serialized/grid"]
            println("\n$(basename(path)) against $(serial_path)")
            println("  grid: size $(size(ga)) vs $(size(gb)), halo $(halo_size(ga)) vs $(halo_size(gb)), " *
                    "topology $(topology(ga)) vs $(topology(gb))")
            ua = ga isa ImmersedBoundaryGrid ? ga.underlying_grid : ga
            ub = gb isa ImmersedBoundaryGrid ? gb.underlying_grid : gb
            if size(ga) == size(gb)
                Nx, Ny = size(ga)[1:2]
                for (label, f) in (("λᶜᶜᵃ", g -> g.λᶜᶜᵃ), ("φᶜᶜᵃ", g -> g.φᶜᶜᵃ), ("Azᶜᶜᵃ", g -> g.Azᶜᶜᵃ))
                    x, y = f(ua)[1:Nx, 1:Ny], f(ub)[1:Nx, 1:Ny]
                    @printf("  %-6s max |diff| %.3g (max |value| %.3g)\n", label, maximum(abs, x .- y), maximum(abs, y))
                end
                if ga isa ImmersedBoundaryGrid && gb isa ImmersedBoundaryGrid
                    H = halo_size(gb)[1]
                    x = combine_bottom_interior(ga.immersed_boundary.bottom_height, Nx, Ny, H)
                    y = combine_bottom_interior(gb.immersed_boundary.bottom_height, Nx, Ny, H)
                    @printf("  bottom max |diff| %.3g m (max depth %.4g m)\n", maximum(abs, x .- y), maximum(abs, y))
                end
            end
            H = halo_size(gb)[1]
            @printf("  %-4s %6s %12s %12s %10s %12s\n", "", "saves", "max |diff|", "max |value|", "ratio", "worst (h)")
            for name in filter(!=("t"), collect(keys(a["timeseries"])))
                haskey(b, "timeseries/$name") || (println("  $name: not in the one-GPU run"); continue)
                common = intersect(combine_iterations(a["timeseries/$name"]), combine_iterations(b["timeseries/$name"]))
                diff, value, worst = 0.0, 0.0, ""
                for n in common
                    x, y = a["timeseries/$name/$n"], b["timeseries/$name/$n"]
                    size(x) == size(y) || (println("  $name $n: sizes $(size(x)) vs $(size(y))"); continue)
                    r = combine_interior(y, H)
                    d = maximum(abs, Float64.(x[r...]) .- Float64.(y[r...]); init = 0.0)
                    value = max(value, maximum(abs, Float64.(y[r...]); init = 0.0))
                    d > diff && (diff = d; worst = @sprintf("%.0f", b["timeseries/t/$n"] / 3600))
                end
                @printf("  %-4s %6d %12.3g %12.3g %10.2g %12s\n", name, length(common), diff, value,
                        value > 0 ? diff / value : 0.0, worst)
            end
        end
    end
end

combined_paths = filter(!isnothing, [combine_file(p; force = combine_force)
                                     for p in (ocean_output_file, sea_ice_output_file, free_surface_output_file)])

if !isnothing(combine_against)
    for p in combined_paths
        combine_compare(p, joinpath(combine_against, basename(p)))
    end
end
