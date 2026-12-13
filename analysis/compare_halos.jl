# Every stored field near the seams, halos included, on several GPUs against one GPU (from [test] halo_steps):
#
#     julia --project=. analysis/compare_halos.jl output/<1-GPU run> output/<split run> [step ...]
#
# For each field, the values each rank stores within `width` columns of a seam (its halo included) are compared with
# the 1-GPU run at the same global (i, j, k). Fields are listed by their largest relative difference; for each, the
# largest few with the rank, its local (i, j, k), the global one and whether the rank owns the cell or holds a halo
# copy. A halo copy that differs while the owner agrees is a halo read before it was current.

using JLD2, Printf

const width = 6           # columns on each side of a seam
const shown = 6           # differences listed per field
const tolerance = 1e-12   # relative to the field's largest value

function compare_halos(serial_dir, split_dir, step)
    serial = load(joinpath(serial_dir, "halos_step$step.jld2"))
    rank_files = sort(filter(f -> startswith(f, "halos_step$(step)_rank"), readdir(split_dir)),
                      by = f -> parse(Int, match(r"_rank(\d+)", f)[1]))
    ranks = [load(joinpath(split_dir, f)) for f in rank_files]
    seams = [r["i_offset"] for r in ranks[2:end]]   # the last column of the rank to the west of each seam
    near_seam(i) = any(s - width < i ≤ s + width for s in seams)

    println("== step $step: $(length(ranks)) ranks, seams after global columns $(join(seams, ", "))")
    names = sort(collect(keys(serial["fields"])))
    missing_names = filter(n -> !all(haskey(r["fields"], n) for r in ranks), names)
    isempty(missing_names) || println("   not in every rank file: ", join(missing_names, ", "))

    results = []
    for name in setdiff(names, missing_names)
        a, a₀ = serial["fields"][name]
        scale = max(maximum(abs, a), eps())
        found = Tuple{Float64, String}[]
        for (r, ranked) in enumerate(ranks)
            b, b₀ = ranked["fields"][name]
            ndims(b) == ndims(a) || continue
            offset, Nxl, Ny = ranked["i_offset"], ranked["Nx_local"], ranked["Ny"]
            for I in CartesianIndices(b)
                il, jl, kl = Tuple(I) .+ b₀ .- 1
                ig = il + offset
                near_seam(ig) || continue
                Ia = (ig, jl, kl) .- a₀ .+ 1
                all(1 .≤ Ia .≤ size(a)) || continue
                d = abs(b[I] - a[Ia...]) / scale
                d > tolerance || continue
                where = 1 ≤ il ≤ Nxl && 1 ≤ jl ≤ Ny ? "own" : "halo"
                push!(found, (d, @sprintf("rank %d local (%d, %d, %d) = global (%d, %d, %d) %s: %.2e",
                                          r - 1, il, jl, kl, ig, jl, kl, where, d)))
            end
        end
        push!(results, (name, found))
    end

    sort!(results, by = r -> isempty(r[2]) ? 0.0 : -maximum(first, r[2]))
    for (name, found) in results
        isempty(found) && continue
        sort!(found; by = first, rev = true)
        nown = count(f -> occursin(" own:", f[2]), found)
        println("   $name: $(length(found)) values ($nown own, $(length(found) - nown) halo); largest:")
        foreach(f -> println("      ", f[2]), found[1:min(shown, end)])
    end
    agree = [name for (name, found) in results if isempty(found)]
    println("   agree near the seams: ", isempty(agree) ? "none" : join(agree, ", "))
end

serial_dir, split_dir = ARGS[1], ARGS[2]
steps = length(ARGS) > 2 ? parse.(Int, ARGS[3:end]) : [0, 1]
foreach(step -> compare_halos(serial_dir, split_dir, step), steps)
