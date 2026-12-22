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
#   --force         combine again files already combined (kept otherwise, and still compared)
#   --detail NAME   with --against: one row per save for output NAME (e.g. h): the largest difference, where it is,
#                   and the largest difference near the ranks' seams, near the open sides and elsewhere (patch 325)
#
# The comparison (patch 325) gives, for each output: the largest difference, the hour and cell (i, j, k) where it is,
# and which zone holds that cell: "seam" (within 3 cells of a boundary between ranks), "open" (within 3 rows of the
# first or last row j, where the open sides are), "coast" or "interior" otherwise; the RMS difference at the last
# save over cells where either run is non-zero; and the first save where the difference exceeds 1e-3 of the field's
# largest value, with its zone. A split-grid bug shows as an early first exceedance at the seam (or at the open sides);
# roundoff growth shows as a later one anywhere, with the zones alike.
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
using Oceananigans.Grids: halo_size, topology, TwoSided, OrthogonalSphericalShellGrid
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
combine_detail = let i = findfirst(==("--detail"), Base.ARGS)
    isnothing(i) ? nothing : Base.ARGS[i + 1]
end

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

# A rank's sea floor (interior, nx × ny): a Field, or a plain array with halos. The halos are read from the array
# itself, per dimension (the free surface's grid has x halos of 32 and y halos of 7 at 15 km; patch 324)
function combine_bottom_interior(b, nx, ny, H = nothing)
    b isa Oceananigans.Fields.AbstractField && return Array(interior(b, :, :, 1))
    a = parent(b)
    Hx, Hy = (size(a, 1) - nx) ÷ 2, (size(a, 2) - ny) ÷ 2
    return Array(a[Hx+1:Hx+nx, Hy+1:Hy+ny, 1])
end

# The whole underlying grid, built as the branch's own reconstruct_global_grid does in a run
# (distributed_conformal_conic_grid.jl): the projection of rank 1, whose map is the whole grid's (its offsets are 0),
# over the summed sizes. (Oceananigans 0.118.3's offline reconstruct_global_grid_from_files writes its halos out of
# bounds for these grids, BoundsError in assemble_global_2d_array, 20 Dec: not used; patch 320.)
#
# Topology (patch 325): the whole grid's, from the ranks'. The model runs on NumericalEarth's child grid, whose
# Atlantic and Pacific sides (j = 1, Ny) are Open (`TwoSided{Open, Open}` in y): y and z are copied from rank 1 (the
# grid is split in x only); in x, the left side is rank 1's and the right side the last rank's (the seams are
# Connected). Before 325 the whole grid was written as Bounded in y.
combine_sides(::Type{TwoSided{L, R}}) where {L, R} = (L, R)

function combine_global_topology(first_grid, last_grid)
    TX₁, TXₚ = topology(first_grid, 1), topology(last_grid, 1)
    TX = TX₁ <: TwoSided && TXₚ <: TwoSided ? TwoSided{combine_sides(TX₁)[1], combine_sides(TXₚ)[2]} : TX₁
    return (TX, topology(first_grid, 2), topology(first_grid, 3))
end

function combine_global_underlying(first_grid, Nx; topology = (Bounded, Bounded, Oceananigans.Grids.topology(first_grid, 3)))
    m  = first_grid.conformal_mapping
    FT = eltype(first_grid)
    _, Ny, Nz = size(first_grid)
    degrees(x) = OrthogonalSphericalShellGrids.radians_to_degrees(FT, x)
    # Built Bounded in x and y (ConformalConicGrid accepts nothing else), then given the ranks' topology the way
    # NumericalEarth's `with_open_sides` makes the child grid: the same fields under the new topology type (patch 328)
    bounded = ConformalConicGrid(CPU(), FT;
                              size = (Nx, Ny, Nz),
                              halo = halo_size(first_grid),
                              x = (m.x₁, m.x₁ + convert(FT, Nx) * m.Δx),
                              y = (m.y₁, m.y₁ + convert(FT, Ny) * m.Δy),
                              z = cpu_face_constructor_z(first_grid),
                              topology = (Bounded, Bounded, topology[3]),
                              standard_parallels = (degrees(m.standard_parallel_1), degrees(m.standard_parallel_2)),
                              central_longitude = degrees(m.central_longitude),
                              latitude_of_origin = degrees(m.latitude_of_origin),
                              false_easting = m.false_easting,
                              false_northing = m.false_northing,
                              radius = m.radius,
                              warn = false)
    TX, TY, TZ = topology
    (TX, TY) == (Bounded, Bounded) && return bounded
    properties = ntuple(n -> getfield(bounded, n), fieldcount(typeof(bounded)))
    return OrthogonalSphericalShellGrid{FT, TX, TY, TZ}(properties...)
end

# The whole grid from the ranks' serialized grids (ordered by their x position): the underlying grid as above, with the
# ranks' sea floors side by side as the same kind of immersed bottom
function combine_global_grid(local_grids)
    underlying = [g isa ImmersedBoundaryGrid ? g.underlying_grid : g for g in local_grids]
    Nx = sum(size(u, 1) for u in underlying)
    global_underlying = combine_global_underlying(first(underlying), Nx;
                                                  topology = combine_global_topology(first(underlying), last(underlying)))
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

# Where a file keeps the grid of output `name`: `serialized/grid` (one grid), or `serialized/grid_<k>` with the
# output's `grid_index` (JLD2Writer, Oceananigans 0.118: outputs on different grid objects, e.g. η on the free surface's
# grid with wider halos at 15 km; patch 323)
combine_grid_key(file, name) = haskey(file, "timeseries/$name/serialized/grid_index") ?
                               "serialized/grid_$(file["timeseries/$name/serialized/grid_index"])" : "serialized/grid"

function combine_file(path; force = false)
    files = combine_rank_files(path)
    isempty(files) && (println("$(basename(path)): no rank files, skipped"); return nothing)
    if isfile(path) && !force
        println("$(basename(path)): already combined, kept (--force to redo)")
        return path
    end

    handles = jldopen.(files)
    try
        outputs = filter(!=("t"), collect(keys(handles[1]["timeseries"])))
        grid_keys = unique([combine_grid_key(handles[1], name) for name in outputs])

        # Each grid of the file, from the ranks' pieces: the whole grid, the ranks' x sizes and the x halo
        grids = Dict{String, Any}()
        order = nothing
        for key in grid_keys
            local_grids = [h[key] for h in handles]
            archs = [architecture(g isa ImmersedBoundaryGrid ? g.underlying_grid : g) for g in local_grids]
            Px, Py, _ = first(archs).ranks
            Py == 1 || error("split in y ($(first(archs).ranks)): only splits in x are combined")
            length(files) == Px || error("$(length(files)) rank files for a partition $(first(archs).ranks)")
            key_order = sortperm([a.local_index[1] for a in archs])
            isnothing(order) && (order = key_order)
            key_order == order || error("$key: the ranks' x order differs from the file's other grid")
            local_grids = local_grids[order]
            nxs = [size(g, 1) for g in local_grids]
            grid = combine_global_grid(local_grids)
            size(grid, 1) == sum(nxs) || error("$key: combined grid has Nx = $(size(grid, 1)), the ranks $(nxs)")
            grids[key] = (; grid, nxs, Hx = halo_size(first(local_grids))[1])
        end
        handles = handles[order]

        iterations = combine_iterations(handles[1]["timeseries/t"])
        for h in handles[2:end]
            combine_iterations(h["timeseries/t"]) == iterations || error("the ranks saved at different iterations")
        end

        jldopen(path, "w") do out
            for (key, g) in grids
                out[key] = g.grid
            end
            for n in iterations
                out["timeseries/t/$n"] = handles[1]["timeseries/t/$n"]
            end
            for name in outputs
                g = grids[combine_grid_key(handles[1], name)]
                location = handles[1]["timeseries/$name/serialized/location"]
                location[1] === Nothing && error("$name: reduced in x, cannot be placed side by side")
                haskey(handles[1], "timeseries/$name/serialized/grid_index") &&
                    (out["timeseries/$name/serialized/grid_index"] = handles[1]["timeseries/$name/serialized/grid_index"])
                out["timeseries/$name/serialized/location"] = location
                out["timeseries/$name/serialized/indices"] = handles[1]["timeseries/$name/serialized/indices"]
                out["timeseries/$name/serialized/boundary_conditions"] = nothing
                for n in combine_iterations(handles[1]["timeseries/$name"])
                    out["timeseries/$name/$n"] = combine_arrays([h["timeseries/$name/$n"] for h in handles], g.nxs, g.Hx)
                end
            end
        end
        g = grids[first(grid_keys)]
        @printf("%s: %d ranks (x sizes %s), %d × %d × %d, %d outputs (%s), %d saves, grids %s → %s\n", basename(path),
                length(files), join(g.nxs, " + "), size(g.grid)..., length(outputs), join(outputs, ", "),
                length(iterations), join(["$(k) (x halo $(v.Hx))" for (k, v) in grids], ", "), path)
        println("  topology: whole grid $(topology(g.grid)); ranks' $(join(string.(combine_rank_layout(path).topologies), " | "))")
    finally
        close.(handles)
    end
    return path
end

# The interior of a saved array: the grid's halo (Hx, Hy, Hz) stripped from every dimension longer than twice it (not
# the single level of η or the ice)
combine_interior(a, H) = ntuple(d -> size(a, d) > 2H[d] ? (H[d]+1:size(a, d)-H[d]) : (1:size(a, d)), ndims(a))

# The ranks of a combined file, from the rank files next to it, in x order: x sizes, seams (the last interior i of
# each rank but the last, in the whole grid's interior indices) and each rank's topology (patch 325)
function combine_rank_layout(path)
    files = combine_rank_files(path)
    isempty(files) && return nothing
    handles = jldopen.(files)
    try
        first_output = first(filter(!=("t"), collect(keys(handles[1]["timeseries"]))))
        grids = [h[combine_grid_key(h, first_output)] for h in handles]
        underlying = [g isa ImmersedBoundaryGrid ? g.underlying_grid : g for g in grids]
        order = sortperm([architecture(u).local_index[1] for u in underlying])
        underlying = underlying[order]
        nxs = [size(u, 1) for u in underlying]
        return (; nxs, seams = cumsum(nxs)[1:end-1], topologies = [topology(u) for u in underlying])
    finally
        close.(handles)
    end
end

# Cells within 2 of land (the one-GPU grid's sea floor at or above 0), interior indices; nothing for a grid without
# an immersed bottom (patch 325)
function combine_coastal_mask(grid)
    grid isa ImmersedBoundaryGrid || return nothing
    Nx, Ny = size(grid)[1:2]
    land = combine_bottom_interior(grid.immersed_boundary.bottom_height, Nx, Ny) .>= 0
    coastal = falses(Nx, Ny)
    for j in 1:Ny, i in 1:Nx
        coastal[i, j] = any(land[max(1, i-2):min(Nx, i+2), max(1, j-2):min(Ny, j+2)])
    end
    return coastal
end

# Zone of interior cell (i, j) on a grid with interior Ny rows: seam first, then open sides, coast, interior
function combine_zone(i, j, Ny, seams, coastal)
    any(s -> s - 2 <= i <= s + 3, seams) && return "seam"     # cells s-2 … s+3: 3 on each side of the boundary
    (j <= 3 || j >= Ny - 2) && return "open"
    !isnothing(coastal) && coastal[min(i, size(coastal, 1)), min(j, size(coastal, 2))] && return "coast"
    return "interior"
end

const combine_zone_names = ("seam", "open", "coast", "interior")

# Zone index (into combine_zone_names) of every (i, j) of an nx × ny interior, built once per shape
function combine_zone_map(nx, ny, seams, coastal)
    return [findfirst(==(combine_zone(i, j, ny, seams, coastal)), combine_zone_names) for i in 1:nx, j in 1:ny]
end

# One save of one output (interior arrays of the combined and the one-GPU run): the largest difference, its cell and
# zone, the largest difference in each zone, and the RMS difference over cells where either run is non-zero
function combine_save_statistics(x, y, zone_map)
    Δ = abs.(x .- y)
    zone_max = zeros(length(combine_zone_names))
    for I in CartesianIndices(Δ)
        z = zone_map[I[1], I[2]]
        zone_max[z] = max(zone_max[z], Δ[I])
    end
    d, I = findmax(Δ)
    at = ndims(Δ) == 3 && size(Δ, 3) > 1 ? "($(I[1]), $(I[2]), $(I[3]))" : "($(I[1]), $(I[2]))"
    wet = (x .!= 0) .| (y .!= 0)
    rms = any(wet) ? sqrt(sum(abs2, Δ[wet]) / count(wet)) : 0.0
    return (; d, at, zone = combine_zone_names[zone_map[I[1], I[2]]], rms,
            zones = NamedTuple{Symbol.(combine_zone_names)}(Tuple(zone_max)))
end

# A combined file against the same file of a run on one GPU: grids, then every output and iteration saved in both
function combine_compare(path, serial_path)
    isfile(serial_path) || (println("$serial_path: not found, not compared"); return nothing)
    jldopen(path) do a
        jldopen(serial_path) do b
            first_output = first(filter(!=("t"), collect(keys(a["timeseries"]))))
            ga, gb = a[combine_grid_key(a, first_output)], b[combine_grid_key(b, first_output)]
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
            layout = combine_rank_layout(path)
            if isnothing(layout)
                println("  no rank files next to it: zones \"seam\" not marked")
            else
                println("  ranks: x sizes $(join(layout.nxs, " + ")), seams after i = $(join(layout.seams, ", ")); " *
                        "topology $(join(string.(layout.topologies), " | "))")
            end
            seams = isnothing(layout) ? Int[] : layout.seams
            coastal = combine_coastal_mask(gb)
            zone_maps = Dict{Tuple{Int, Int}, Matrix{Int}}()
            halos = Dict{String, Any}()   # each output's halo, from the one-GPU file's grid for it
            @printf("  %-4s %5s %10s %10s %7s %8s %-15s %-8s %10s %10s %-8s\n", "", "saves", "max |diff|", "max |value|",
                    "ratio", "worst(h)", "at (i, j, k)", "zone", "rms (last)", "1e-3 at(h)", "zone")
            for name in filter(!=("t"), collect(keys(a["timeseries"])))
                haskey(b, "timeseries/$name") || (println("  $name: not in the one-GPU run"); continue)
                common = intersect(combine_iterations(a["timeseries/$name"]), combine_iterations(b["timeseries/$name"]))
                sort!(common, by = k -> parse(Int, k))
                key = combine_grid_key(b, name)
                H = get!(() -> halo_size(b[key]), halos, key)
                hour = n -> b["timeseries/t/$n"] / 3600
                # Largest value over the run first: the threshold of the first exceedance is relative to it
                value = 0.0
                # Each file's arrays lose that file's own halo: the combined free-surface grid keeps the ranks' x halo
                # (32 at 15 km), the one-GPU file 7 (patch 327; before, η was skipped and shown as 0)
                Ha = get!(() -> halo_size(a[combine_grid_key(a, name)]), halos, "combined " * combine_grid_key(a, name))
                for n in common
                    y = b["timeseries/$name/$n"]
                    value = max(value, maximum(abs, Float64.(y[combine_interior(y, H)...]); init = 0.0))
                end
                compared = 0
                worst = (; d = 0.0, h = NaN, at = "", zone = "")
                first_over = (; h = NaN, zone = "")
                rms_last = NaN
                detail = name == combine_detail
                detail && @printf("\n  %s, save by save:\n  %8s %10s %-15s %-8s %10s %10s %10s %10s %10s\n", name, "hour",
                                  "max |diff|", "at (i, j, k)", "zone", "seam", "open", "coast", "interior", "rms")
                for n in common
                    x, y = a["timeseries/$name/$n"], b["timeseries/$name/$n"]
                    xi, yi = Float64.(x[combine_interior(x, Ha)...]), Float64.(y[combine_interior(y, H)...])
                    size(xi) == size(yi) || (println("  $name $n: interiors $(size(xi)) vs $(size(yi))"); continue)
                    compared += 1
                    shape = (size(xi, 1), size(xi, 2))
                    zone_map = get!(() -> combine_zone_map(shape..., seams, coastal), zone_maps, shape)
                    s = combine_save_statistics(xi, yi, zone_map)
                    rms_last = s.rms
                    s.d > worst.d && (worst = (; d = s.d, h = hour(n), at = s.at, zone = s.zone))
                    isnan(first_over.h) && s.d > 1e-3 * value && (first_over = (; h = hour(n), zone = s.zone))
                    detail && @printf("  %8.0f %10.3g %-15s %-8s %10.3g %10.3g %10.3g %10.3g %10.3g\n", hour(n), s.d,
                                      s.at, s.zone, s.zones.seam, s.zones.open, s.zones.coast, s.zones.interior, s.rms)
                end
                detail && println()
                compared == 0 && (println("  $name: no save compared (interiors differ in size)"); continue)
                @printf("  %-4s %5d %10.3g %10.3g %7.2g %8.0f %-15s %-8s %10.3g %10.0f %-8s\n", name, length(common),
                        worst.d, value, value > 0 ? worst.d / value : 0.0, worst.h, worst.at, worst.zone, rms_last,
                        first_over.h, first_over.zone)
            end
            println("  zones: seam = within 3 cells of a boundary between ranks; open = within 3 rows of j = 1 or Ny " *
                    "(the open sides); coast = within 2 cells of land (the one-GPU run's sea floor); interior = the rest. " *
                    "rms over cells where either run is non-zero. \"1e-3 at\": first save where max |diff| > 1e-3 × max |value|")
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
