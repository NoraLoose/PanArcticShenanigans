# Compare a run on one GPU with the same run split over several ranks ([parallel] partition = [Px, 1]): the ranks'
# output files (arctic_ocean_rank0.jld2, ...) are put back together along x and compared, output by output and time by
# time, with the single-GPU files.
#
#     julia --project=. analysis/compare_split.jl output/smoke_test_1gpu output/smoke_test_2gpus
#
# For each output: the largest difference, the largest value, and their ratio. A correct split agrees to round-off at
# first (the outputs are single precision, ~1e-7 relative), the differences growing slowly over the run.

using JLD2, Printf

function compare_split(serial_dir, split_dir; files = ("arctic_ocean", "arctic_sea_ice"))
    for name in files
        serial_file = joinpath(serial_dir, name * ".jld2")
        rank_files  = rank_files_of(split_dir, name)
        isfile(serial_file) || (println("$serial_file: not found"); continue)
        isempty(rank_files) && (println("$(joinpath(split_dir, name))_rank*.jld2: not found"); continue)
        println("\n$name: $(basename(serial_file)) against $(length(rank_files)) ranks")
        compare_files(serial_file, rank_files)
    end
end

function rank_files_of(dir, name)
    files = String[]
    while isfile(joinpath(dir, "$(name)_rank$(length(files)).jld2"))
        push!(files, joinpath(dir, "$(name)_rank$(length(files)).jld2"))
    end
    return files
end

function compare_files(serial_file, rank_files)
    serial = jldopen(serial_file)
    ranks  = jldopen.(rank_files)
    try
        for output in filter(!=("t"), keys(serial["timeseries"]))
            iterations = sort(filter(k -> all(isdigit, k), keys(serial["timeseries/$output"])), by = k -> parse(Int, k))
            @printf("  %-4s %10s %12s %12s %10s\n", output, "time (d)", "max |diff|", "max |value|", "ratio")
            for iteration in iterations
                path = "timeseries/$output/$iteration"
                all(file -> haskey(file, path), ranks) || continue
                a = serial[path]
                pieces = [file[path] for file in ranks]
                H = halo_width(a, pieces)
                b = cat(strip_halos.(pieces, H)...; dims = 1)
                a = strip_halos(a, H)
                size(a) == size(b) || (println("  $output $iteration: sizes differ, $(size(a)) and $(size(b))"); continue)
                diff  = maximum(abs, a .- b)
                value = maximum(abs, a)
                time  = serial["timeseries/t/$iteration"] / 86400
                @printf("  %-4s %10.3f %12.3e %12.3e %10.2e\n", output, time, diff, value, diff / max(value, eps(value)))
            end
        end
    finally
        close(serial)
        close.(ranks)
    end
end

# The halo width: the pieces, halos included, are longer in x than the whole grid by 2H for each seam
# (PanArcticShenanigans uses the same halo in every direction); 0 if the files hold no halos
function halo_width(whole, pieces)
    seams = length(pieces) - 1
    extra = sum(piece -> size(piece, 1), pieces) - size(whole, 1)
    return seams == 0 ? 0 : extra ÷ (2seams)
end

# Drop H points at both ends of every dimension longer than 2H (not the single level of η)
strip_halos(a, H) = H == 0 ? a : a[map(n -> n > 2H ? (H+1:n-H) : (1:n), size(a))...]

compare_split(ARGS[1], ARGS[2])
