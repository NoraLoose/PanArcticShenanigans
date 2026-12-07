# Line coverage of the repository's code after `julia --code-coverage=@<repo> --project=. test/runtests.jl`: writes
# lcov.info (for Codecov) and prints a table per file, also to the GitHub job summary when run in GitHub Actions. Files
# that never ran count with all their lines missed. Needs CoverageTools, which is not a dependency of the project:
#
#   julia -e 'using Pkg; Pkg.activate(temp = true); Pkg.add("CoverageTools"); include("test/coverage.jl")'
#
# `--clean` (after the file name, or PANARCTIC_COVERAGE_CLEAN=true) also deletes the .cov files.

using CoverageTools, Printf

repo    = dirname(@__DIR__)
folders = ["analysis", "diagnostics", "plotting", "validation"]   # and the .jl files at the top
tracked = vcat(filter(f -> endswith(f, ".jl"), readdir(repo; join = true)),
               [f for folder in folders for f in readdir(joinpath(repo, folder); join = true) if endswith(f, ".jl")])

coverage = [process_file(file) for file in tracked]
LCOV.writefile(joinpath(repo, "lcov.info"), coverage)

rows = map(coverage) do fc
    covered, total = get_summary(fc)
    (file = relpath(fc.filename, repo), covered, total)
end
covered, total = sum(r.covered for r in rows), sum(r.total for r in rows)
percent(c, t) = t == 0 ? "–" : @sprintf("%.0f%%", 100c / t)

table = IOBuffer()
println(table, "| File | Lines run | Coverage |\n|---|---:|---:|")
for r in sort(rows, by = r -> r.total == 0 ? 2.0 : r.covered / r.total)
    println(table, "| `$(r.file)` | $(r.covered) / $(r.total) | $(percent(r.covered, r.total)) |")
end
println(table, "| **All** | **$covered / $total** | **$(percent(covered, total))** |")
report = "## Line coverage\n\n" * String(take!(table))
println(report)
haskey(ENV, "GITHUB_STEP_SUMMARY") && open(io -> println(io, report), ENV["GITHUB_STEP_SUMMARY"], "a")

if "--clean" in ARGS || get(ENV, "PANARCTIC_COVERAGE_CLEAN", "false") == "true"
    clean_folder(repo)   # recursive
end
