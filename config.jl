# Reads the config file (first command-line argument; default config.toml) and the folders (paths.toml), and sets the
# paths. Output and figures go to a folder named after the experiment, inside output_dir and figure_dir.
# Included by setup.jl and by plotting scripts that don't need the grid.

using Pkg
Pkg.activate(@__DIR__)

using TOML

config_file = isempty(ARGS) ? joinpath(@__DIR__, "config.toml") : ARGS[1]
config = TOML.parsefile(config_file)
@info "Settings from $config_file" config

include("paths.jl")   # paths (paths.toml or paths_local.toml), data_dir, dir_kw
haskey(config, "paths") &&
    @warn "$config_file has a [paths] section, which is no longer read: the folders come from $paths_file"

# The atmosphere forcing the run, for its own dates: "jra55" (MultiYearJRA55). "era5" is still to add.
atmosphere_config = get(config, "atmosphere", Dict{String, Any}())
atmosphere_forcing = lowercase(get(atmosphere_config, "forcing", "jra55"))
atmosphere_forcing in ("jra55",) || error("Unknown [atmosphere] forcing \"$atmosphere_forcing\" in $config_file; use \"jra55\"")

experiment = get(config, "experiment", "")   # "" (or no setting): directly in output_dir and figure_dir

# Optional `--output-dir <folder>` after the config (analysis and plotting scripts): read the run from that folder
# directly, for example ../panarctic-ne-glorys/output/caa_10km_nemo_core, instead of output_dir/<experiment>, and write
# the reports, figures and derived diagnostics there too (also when diagnostics_dir is set), so everything about a run
# is in one folder (no links needed). Without it, as before. Figures comparing several runs (plotting/runs.jl) still go
# to figure_dir/compare_<experiment>_…: they belong to no single run.
config_output_option = findfirst(==("--output-dir"), ARGS)
if isnothing(config_output_option)
    output_dir = mkpath(joinpath(paths["output_dir"], experiment))   # model output
    figure_dir = mkpath(joinpath(paths["figure_dir"], experiment))   # figures and movies
else
    config_output_option == length(ARGS) && error("--output-dir needs a folder after it")
    output_dir = abspath(ARGS[config_output_option + 1])
    isdir(output_dir) || error("--output-dir: no folder $output_dir")
    figure_dir = output_dir
    @info "Run folder from --output-dir: reading and writing in $output_dir (figures too)"
end
run_config_file = joinpath(output_dir, "config.toml")   # copy of the config of the latest run, written by panarctic.jl
run_paths_file  = joinpath(output_dir, "paths.toml")    # and of its folders

# Output files, written by panarctic.jl and read by plotting/surface_movie.jl
ocean_output_file   = joinpath(output_dir, "arctic_ocean.jld2")
sea_ice_output_file = joinpath(output_dir, "arctic_sea_ice.jld2")
free_surface_output_file = joinpath(output_dir, "arctic_free_surface.jld2")   # [output] free_surface_hours
checkpoint_prefix   = "arctic_checkpoint"   # checkpoints in output_dir, written by panarctic.jl
transport_output_file         = joinpath(output_dir, "arctic_transports.jld2")           # online, by panarctic.jl
offline_transport_output_file = joinpath(output_dir, "arctic_transports_offline.jld2")   # by analysis/transports.jl

# Derived diagnostics of the run, small and worth keeping: in diagnostics_dir/<experiment> if set, else in output_dir;
# with --output-dir always in that folder
run_diagnostics_dir = !isnothing(config_output_option) || isempty(get(paths, "diagnostics_dir", "")) ? output_dir :
                      mkpath(joinpath(paths["diagnostics_dir"], experiment))

# by analysis/ocean_diagnostics.jl, for a region set (regions.jl)
ocean_content_file(set) = joinpath(run_diagnostics_dir, "ocean_content_$(lowercase(set)).jld2")
ts_profiles_file(set)   = joinpath(run_diagnostics_dir, "ts_profiles_$(lowercase(set)).jld2")
# by analysis/sea_ice_diagnostics.jl: the run's sea ice, and its concentration against the NOAA/NSIDC CDR's
sea_ice_file(set)       = joinpath(run_diagnostics_dir, "sea_ice_$(lowercase(set)).jld2")
sea_ice_cdr_file(set)   = joinpath(run_diagnostics_dir, "sea_ice_cdr_$(lowercase(set)).jld2")
