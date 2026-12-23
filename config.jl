# Reads the config file (first command-line argument; default config.toml) and the folders (paths.toml), and sets the
# paths. Output and figures go to a folder named after the experiment, inside output_dir and figure_dir.
# Included by setup.jl and by plotting scripts that don't need the grid.

using Pkg
Pkg.activate(@__DIR__)

using TOML

include("ranks.jl")   # launched_ranks, launched_rank; information from rank 0 only when split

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

# [atmosphere] wind_dir: a folder of JRA55-do 10 m wind files (uas, vas) whose values were replaced by ERA5's north of
# 43°N by forcing/era5_winds_as_jra55.jl; the model reads only its winds from there, everything else from JRA55-do as
# usual. "" (default): JRA55-do's own winds. A relative path is inside the folder JRA55-do is read from: data_dir if
# set, otherwise NumericalEarth's JRA55 download folder. atmosphere_wind_dir() resolves it (needs NumericalEarth loaded).
atmosphere_wind_setting = get(atmosphere_config, "wind_dir", "")
function atmosphere_wind_dir()
    d = atmosphere_wind_setting
    (isempty(d) || isabspath(d)) && return d
    jra55_dir = isempty(paths["data_dir"]) ?
        NumericalEarth.DataWrangling.default_download_directory(MultiYearJRA55()) : paths["data_dir"]
    return joinpath(jra55_dir, d)
end

experiment = get(config, "experiment", "")   # "" (or no setting): directly in output_dir and figure_dir
output_dir = mkpath(joinpath(paths["output_dir"], experiment))   # model output
figure_dir = mkpath(joinpath(paths["figure_dir"], experiment))   # figures and movies
run_config_file = joinpath(output_dir, "config.toml")   # copy of the config of the latest run, written by panarctic.jl
run_paths_file  = joinpath(output_dir, "paths.toml")    # and of its folders

# Output files, written by panarctic.jl and read by plotting/surface_movie.jl
ocean_output_file   = joinpath(output_dir, "arctic_ocean.jld2")
sea_ice_output_file = joinpath(output_dir, "arctic_sea_ice.jld2")
sea_ice_energetics_output_file = joinpath(output_dir, "arctic_sea_ice_energetics.jld2")   # [output] sea_ice_energetics
free_surface_output_file = joinpath(output_dir, "arctic_free_surface.jld2")   # [output] free_surface_hours
checkpoint_prefix   = "arctic_checkpoint"   # checkpoints in output_dir, written by panarctic.jl
transport_output_file         = joinpath(output_dir, "arctic_transports.jld2")           # online, by panarctic.jl
offline_transport_output_file = joinpath(output_dir, "arctic_transports_offline.jld2")   # by analysis/transports.jl

# Derived diagnostics of the run, small and worth keeping: in diagnostics_dir/<experiment> if set, else in output_dir
run_diagnostics_dir = isempty(get(paths, "diagnostics_dir", "")) ? output_dir :
                      mkpath(joinpath(paths["diagnostics_dir"], experiment))

# by analysis/ocean_diagnostics.jl, for a region set (regions.jl)
ocean_content_file(set) = joinpath(run_diagnostics_dir, "ocean_content_$(lowercase(set)).jld2")
ts_profiles_file(set)   = joinpath(run_diagnostics_dir, "ts_profiles_$(lowercase(set)).jld2")
# by analysis/sea_ice_diagnostics.jl: the run's sea ice, and its concentration against the NOAA/NSIDC CDR's
sea_ice_file(set)       = joinpath(run_diagnostics_dir, "sea_ice_$(lowercase(set)).jld2")
sea_ice_cdr_file(set)   = joinpath(run_diagnostics_dir, "sea_ice_cdr_$(lowercase(set)).jld2")
