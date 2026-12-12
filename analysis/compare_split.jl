# Compare a run on one GPU with the same run split over several ranks ([parallel] partition = [Px, 1]): the ranks'
# output files (arctic_ocean_rank0.jld2, ...) are put back together along x and compared, output by output and time by
# time, with the files of the run on one GPU (or with another run on one GPU, to see how far two identical runs drift).
#
#     julia --project=. analysis/compare_split.jl output/smoke_test_1gpu output/smoke_test_2gpus
#
# For each output: the largest difference, the largest value, their ratio, where the largest difference is (i, j, k of
# the whole grid), and the largest difference within 3 columns of a seam between ranks. A correct split agrees to
# round-off at first (the outputs are single precision, ~1e-7 relative); a bug at the seams shows there first.

using JLD2, Printf
using Oceananigans
using Oceananigans.Grids: inactive_node

# The grid of the run on one GPU, to leave out the cells inside the sea floor: their values are not used by the model
# and may differ between runs without meaning anything
function ocean_grid(serial_dir)
    try
        return FieldTimeSeries(joinpath(serial_dir, "arctic_ocean.jld2"), "T"; backend = OnDisk()).grid
    catch err
        @warn "No grid from $(serial_dir) ($(sprint(showerror, err))): cells inside the sea floor are compared too"
        return nothing
    end
end

# true at the wet points of a field of interior size sz (single-level fields, such as η and the sea ice: the top level)
function wet_mask(grid, sz)
    isnothing(grid) && return trues(sz)
    Nx, Ny, Nz = size(grid)
    ℓx = sz[1] == Nx + 1 ? Face() : Center()
    ℓy = sz[2] == Ny + 1 ? Face() : Center()
    levels = sz[3] == Nz ? (1:Nz) : (Nz:Nz)
    return [!inactive_node(i, j, k, grid, ℓx, ℓy, Center()) for i in 1:sz[1], j in 1:sz[2], k in levels]
end

function compare_split(serial_dir, split_dir; files = ("arctic_ocean", "arctic_sea_ice"))
    layout = nothing
    grid = ocean_grid(serial_dir)
    isnothing(grid) || println("Cells inside the sea floor left out (grid of $(serial_dir))")
    for name in files
        serial_file = joinpath(serial_dir, name * ".jld2")
        rank_files  = output_files_of(split_dir, name)
        isfile(serial_file) || (println("$serial_file: not found"); continue)
        isempty(rank_files) && (println("$(joinpath(split_dir, name)).jld2 or _rank*.jld2: not found"); continue)
        println("\n$name: $(basename(serial_file)) against $(join(basename.(rank_files), ", "))")
        layout = compare_files(serial_file, rank_files, layout, grid)
    end
end

# The ranks' files, or the single file of another run on one GPU
function output_files_of(dir, name)
    files = String[]
    while isfile(joinpath(dir, "$(name)_rank$(length(files)).jld2"))
        push!(files, joinpath(dir, "$(name)_rank$(length(files)).jld2"))
    end
    isempty(files) && isfile(joinpath(dir, "$name.jld2")) && push!(files, joinpath(dir, "$name.jld2"))
    return files
end

iterations_of(file, output) = sort(filter(k -> all(isdigit, k), keys(file["timeseries/$output"])), by = k -> parse(Int, k))

function compare_files(serial_file, rank_files, layout, grid)
    serial = jldopen(serial_file)
    ranks  = jldopen.(rank_files)
    try
        outputs = filter(!=("t"), keys(serial["timeseries"]))
        if isnothing(layout)   # from the first output (a centred field): the halo of the run on one GPU, and Nx
            first_path = "timeseries/$(first(outputs))/$(first(iterations_of(serial, first(outputs))))"
            layout = grid_layout(serial[first_path], [file[first_path] for file in ranks])
        end
        H, Nx, P = layout
        seams = cumsum(piece_sizes(Nx, P))[1:end-1]   # last x index of each piece but the last

        for output in outputs
            @printf("  %-4s %8s %11s %11s %9s %16s %11s\n", output, "time (h)", "max |diff|", "max |value|", "ratio",
                    "where (i, j, k)", "near seams")
            for iteration in iterations_of(serial, output)
                path = "timeseries/$output/$iteration"
                all(file -> haskey(file, path), ranks) || continue
                a = serial[path]
                pieces = [file[path] for file in ranks]
                face = size(a, 1) - 2H - Nx                     # 1 for a field on x faces, 0 for one at centres
                interiors = piece_sizes(Nx, P) .+ [r == P ? face : 0 for r in 1:P]
                b = cat((strip_halos(piece, (size(piece, 1) - n) ÷ 2, H) for (piece, n) in zip(pieces, interiors))...; dims = 1)
                a = strip_halos(a, H, H)
                size(a) == size(b) || (println("  $output $iteration: sizes differ, $(size(a)) and $(size(b))"); continue)
                d = abs.(a .- b) .* wet_mask(grid, size(a))
                diff, where = findmax(d)
                value = maximum(abs, a)
                near = isempty(seams) ? 0.0 :
                       maximum(maximum(d[max(1, s - 2):min(size(d, 1), s + 3 + face), :, :]) for s in seams)
                time = serial["timeseries/t/$iteration"] / 3600
                @printf("  %-4s %8.3f %11.3e %11.3e %9.2e %16s %11.3e\n", output, time, diff, value,
                        diff / max(value, eps(value)), string(Tuple(where)), near)
            end
        end
    finally
        close(serial)
        close.(ranks)
    end
    return layout
end

# The halo H of the run on one GPU (the same in every direction) and Nx, from one centred field: each piece, halos
# included, is longer in x by 2H than its interior. Against another run on one GPU (P = 1), H is taken as 7.
function grid_layout(whole, pieces)
    P = length(pieces)
    H = P == 1 ? 7 : (sum(piece -> size(piece, 1), pieces) - size(whole, 1)) ÷ (2 * (P - 1))
    return H, size(whole, 1) - 2H, P
end

# Sizes of the pieces in x (the last takes the remainder, as in distributed_conformal_conic_grid.jl)
piece_sizes(N, P) = (n = N ÷ P; [fill(n, P - 1); N - n * (P - 1)])

# Drop Hx points at both ends in x, and H at both ends of the other dimensions longer than 2H (not the single level of
# η or of the sea ice). The ranks' sea-ice fields have wider halos in x, for the substeps of the ice dynamics.
function strip_halos(a, Hx, H)
    x = Hx + 1:size(a, 1) - Hx
    rest = map(n -> n > 2H ? (H+1:n-H) : (1:n), size(a)[2:end])
    return a[x, rest...]
end

compare_split(ARGS[1], ARGS[2])
