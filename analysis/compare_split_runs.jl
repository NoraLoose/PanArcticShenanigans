# Compare two runs split over the same ranks, rank file by rank file (no stitching): e.g. a restarted run against the
# same run straight through, both on 2 GPUs.
#
#     empty!(Base.ARGS); append!(Base.ARGS, ["output/restart_split_10d", "output/restart_split_legs"])
#     @eval module CompareSplitRuns1; include("analysis/compare_split_runs.jl"); end
#
# For each output file (arctic_ocean, arctic_sea_ice) and each output and time saved in both runs (matched by
# iteration): the largest difference over the ranks' interiors (halos left out), the largest value, their ratio, where
# (rank, interior i, j, k; k = 1 is the bottom level), the largest difference within 6 columns of a seam between ranks,
# and, for 3D fields, the ratio below the top 5 levels. A restart that is not bitwise shows differences first at the
# surface and in the ice, after the restart time only; a seam problem shows in the "near seam" column first.
#
# Halos: the ocean's are taken as 7 in every direction (as compare_split.jl on one GPU); the sea ice's in x (wider, for
# the EVP substeps) from the size of its fields against the ocean's T. The interior sizes are printed: check that the
# last one is the run's Nz.

using JLD2, Printf

const split_runs_ocean_halo   = 7
const split_runs_seam_columns = 6
const split_runs_top_levels   = 5

function split_runs_files(dir, name)
    files = String[]
    while isfile(joinpath(dir, "$(name)_rank$(length(files)).jld2"))
        push!(files, joinpath(dir, "$(name)_rank$(length(files)).jld2"))
    end
    # A run on one GPU writes one file without a rank suffix (patch 313: the serial reference)
    isempty(files) && isfile(joinpath(dir, "$(name).jld2")) && push!(files, joinpath(dir, "$(name).jld2"))
    return files
end

split_runs_iterations(file, output) =
    sort(filter(k -> all(isdigit, k), keys(file["timeseries/$output"])), by = k -> parse(Int, k))

# Interior ranges of a saved array: Hx in x, H in the other directions longer than 2H (not the single level of η or of
# the sea ice)
split_runs_interior(a, Hx, H) = (Hx + 1:size(a, 1) - Hx, map(n -> n > 2H ? (H+1:n-H) : (1:n), size(a)[2:end])...)

# Interior x size of each rank's centred fields, from the ocean's T
function split_runs_nx(dir)
    files = split_runs_files(dir, "arctic_ocean")
    return map(files) do f
        jldopen(f) do file
            a = file["timeseries/T/$(first(split_runs_iterations(file, "T")))"]
            size(a, 1) - 2split_runs_ocean_halo
        end
    end
end

function split_runs_compare_file(dir_a, dir_b, name, nx)
    files_a = split_runs_files(dir_a, name)
    files_b = split_runs_files(dir_b, name)
    isempty(files_a) && (println("$(joinpath(dir_a, name))_rank*.jld2: not found"); return nothing)
    length(files_a) == length(files_b) ||
        (println("$name: $(length(files_a)) rank files in $dir_a, $(length(files_b)) in $dir_b"); return nothing)
    P = length(files_a)
    a_files = jldopen.(files_a)
    b_files = jldopen.(files_b)
    H = split_runs_ocean_halo
    first_differences = Dict{String, Float64}()
    try
        outputs = filter(!=("t"), keys(a_files[1]["timeseries"]))
        println("\n$name ($P ranks): $(dir_a) against $(dir_b)")
        for output in outputs
            @printf("  %-4s %8s %11s %11s %9s %22s %11s %11s\n", output, "time (h)", "max |diff|", "max |value|",
                    "ratio", "where (rank, i, j, k)", "near seam", "deep ratio")
            for iteration in split_runs_iterations(a_files[1], output)
                path = "timeseries/$output/$iteration"
                all(f -> haskey(f, path), b_files) || continue
                diff, value, near, deep = 0.0, 0.0, 0.0, 0.0
                where = ""
                for r in 1:P
                    a = a_files[r][path]
                    b = b_files[r][path]
                    size(a) == size(b) || (println("  $output $iteration rank $(r-1): sizes differ"); continue)
                    Hx = name == "arctic_ocean" ? H : (size(a, 1) - nx[r] - (size(a, 1) - nx[r]) % 2) ÷ 2
                    ranges = split_runs_interior(a, Hx, H)
                    d = Float64.(abs.(a[ranges...] .- b[ranges...]))
                    value = max(value, maximum(abs, a[ranges...]))
                    m, at = findmax(d)
                    m > diff && (diff = m; where = "($(r-1), " * join(Tuple(at), ", ") * ")")
                    n = size(d, 1)
                    r > 1 && (near = max(near, maximum(d[1:min(n, split_runs_seam_columns), :, :])))
                    r < P && (near = max(near, maximum(d[max(1, n - split_runs_seam_columns + 1):n, :, :])))
                    if ndims(d) == 3 && size(d, 3) > split_runs_top_levels
                        deep = max(deep, maximum(d[:, :, 1:end - split_runs_top_levels]))
                    end
                    iteration == first(split_runs_iterations(a_files[1], output)) && output == first(outputs) &&
                        println("  rank $(r-1): interior size $(size(d)) (halo $Hx in x, $H elsewhere)")
                end
                time = a_files[1]["timeseries/t/$iteration"] / 3600
                ratio = diff / max(value, eps())
                @printf("  %-4s %8.1f %11.3e %11.3e %9.2e %22s %11.3e %11.2e\n", output, time, diff, value, ratio,
                        where, near, deep / max(value, eps()))
                diff > 0 && !haskey(first_differences, output) && (first_differences[output] = time)
            end
        end
    finally
        close.(a_files)
        close.(b_files)
    end
    for (output, time) in sort(collect(first_differences))
        @printf("  first difference in %-4s at %.1f h (day %.2f)\n", output, time, time / 24)
    end
    isempty(first_differences) && println("  every output identical at every time")
    return nothing
end

function split_runs_compare(dir_a, dir_b)
    nx = split_runs_nx(dir_a)
    for name in ("arctic_ocean", "arctic_sea_ice")
        split_runs_compare_file(dir_a, dir_b, name, nx)
    end
end

split_runs_compare(Base.ARGS[1], Base.ARGS[2])
