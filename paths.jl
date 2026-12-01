# The data, output, figure and validation folders, the same for every config file: your own in paths_local.toml (a copy
# of paths.toml, not in the repo), otherwise the defaults in paths.toml. Included by config.jl, and by the validation
# scripts, which need no config file (validation_config.jl).

using TOML

# PANARCTIC_PATHS, if set, names another file instead (the tests use it to keep their folders apart).
paths_file = haskey(ENV, "PANARCTIC_PATHS") ? abspath(ENV["PANARCTIC_PATHS"]) :
             joinpath(@__DIR__, isfile(joinpath(@__DIR__, "paths_local.toml")) ? "paths_local.toml" : "paths.toml")
paths = TOML.parsefile(paths_file)["paths"]
@info "Folders from $paths_file" paths

data_dir = paths["data_dir"]
dir_kw   = isempty(data_dir) ? (;) : (; dir = data_dir)

# The tests (test/runtests.jl) set PANARCTIC_SYNTHETIC_DATA, so that every script, and the scripts those start, read
# small synthetic GLORYS, JRA55 and WOA23 files instead of downloading the real ones (test/synthetic_data.jl)
get(ENV, "PANARCTIC_SYNTHETIC_DATA", "false") != "false" && !isdefined(Main, :SyntheticData) &&
    include(joinpath(@__DIR__, "test", "synthetic_data.jl"))
