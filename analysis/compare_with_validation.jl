# Everything needed to compare a run with the validation datasets, in one command (see validation/README.md):
#
#   julia +1.13 --project=. analysis/compare_with_validation.jl [config.toml]
#   julia +1.13 --project=. analysis/compare_with_validation.jl config_a.toml config_b.toml ...   (several runs)
#   julia +1.13 --project=. analysis/compare_with_validation.jl config_a.toml config_b.toml --colors red,royalblue
#   julia +1.13 --project=. analysis/compare_with_validation.jl config.toml --from 1993-01-01 --to 1993-02-01
#       (the period of the mean profiles; by default all of the runs' days)
#
# Runs only the steps whose results are missing or out of date, each with its own script (which can also be run alone):
#   1. the validation datasets' contents and profiles, if not there yet (analysis/validation_diagnostics.jl WOA23)
#   2. GLORYS on the run's days: contents and profiles (of its daily or monthly means, validation.toml) and transports
#      (analysis/validation_diagnostics.jl GLORYS --run)
#   3. the run's contents and profiles, if missing or older than its output (analysis/ocean_diagnostics.jl)
#   4. the figures (in figure_dir): plotting/ocean_content.jl, plotting/ts_profiles.jl, plotting/gateway_transports.jl,
#      and analysis/tsubouchi_comparison.jl if the run overlaps Tsubouchi et al.'s Sep 2005 - Aug 2006
# With several runs, all four steps are done for each run (its own figures), and then the regional figures show them all
# together (in a folder compare_<experiment>_<experiment>... in the figure folder). Needs no GPU. Each step is a separate Julia process, so a
# step that fails leaves the results of the others. With PANARCTIC_IN_PROCESS=true (the tests, test/runtests.jl), the
# steps run in this Julia process instead, each in a module of its own, so that the packages load and compile only once.

include("../config.jl")
include("../transports.jl")
include("../validation_config.jl")

using Dates

repo = joinpath(@__DIR__, "..")
config_files = filter(endswith(".toml"), ARGS)
figures_wanted = !("--no-figures" in ARGS)
period_options = [x for name in ("from", "to") if !isnothing(command_line_option(name))   # of the mean profiles
                  for x in ("--$name", command_line_option(name))]

in_process = get(ENV, "PANARCTIC_IN_PROCESS", "false") == "true"

# Run `script` (relative to the repository) with the command-line arguments `args`: in a Julia process of its own, or
# with PANARCTIC_IN_PROCESS=true in a new module of this process, with ARGS set to `args` while it runs
function run_script(script, args...)
    path = joinpath(repo, script)
    in_process || return run(`$(Base.julia_cmd()) --project=$repo $path $args`)
    arguments = copy(ARGS)
    empty!(ARGS); append!(ARGS, args)
    try
        mod = Module(Symbol(splitext(basename(script))[1]))
        Core.eval(mod, :(include(path) = Base.include($mod, path)))
        Base.include(mod, path)
    finally
        empty!(ARGS); append!(ARGS, arguments)
    end
    return nothing
end

function step(description, script, args...)
    @info "$description: $script $(join(args, " "))"
    run_script(script, args...)
end

set_names = region_set_names(validation)
has(dataset, set, period) = all(isfile(period_file(dataset, family, set, period)) for family in ("ocean_content", "ts_profiles"))

if length(config_files) > 1
    # Several runs: everything for each (this script, one run at a time), then the content and profile figures of all
    for file in config_files
        run_script("analysis/compare_with_validation.jl", file, (figures_wanted ? String[] : ["--no-figures"])...,
                   period_options...)
    end
    colors = command_line_option("colors")
    for script in ("ocean_content.jl", "ts_profiles.jl")
        run_script(joinpath("plotting", script), config_files..., (isnothing(colors) ? String[] : ["--colors", colors])...,
                   (script == "ts_profiles.jl" ? period_options : String[])...)
    end
    @info "Each run's figures in its figure folder; those of all $(length(config_files)) runs in the compare_... folder"
else
    run_days = Date(config["time"]["start_date"]):Day(1):Date(DateTime(config["time"]["end_date"]) - Millisecond(1))

    # 1. Datasets that do not depend on the run
    haskey(validation["datasets"], "WOA23") &&
        !all(has("WOA23", set, decade) for set in set_names, decade in keys(dataset_options("WOA23")["decades"])) &&
        step("WOA23 climatologies", "analysis/validation_diagnostics.jl", "WOA23")

    # 2. GLORYS on the run's days
    glorys_done = all(has(glorys_folder(), set, glorys_period_name(p))
                      for set in set_names, p in glorys_periods(run_days)) &&
                  all(isfile(joinpath(glorys_transport_dir(config), "$day.jld2")) for day in run_days)
    haskey(validation["datasets"], "GLORYS") && !glorys_done &&
        step("GLORYS on the run's days", "analysis/validation_diagnostics.jl", "GLORYS", "--run", config_file)

    # 3. The run's contents and profiles
    outdated(file) = !isfile(file) || mtime(file) < mtime(ocean_output_file)
    isfile(ocean_output_file) || error("No model output $ocean_output_file: run panarctic.jl $config_file first")
    any(outdated(file(set)) for set in set_names, file in (ocean_content_file, ts_profiles_file)) &&
        step("The run's contents and profiles", "analysis/ocean_diagnostics.jl", config_file)

    # 4. Figures
    if figures_wanted
        step("Content figures", "plotting/ocean_content.jl", config_file)
        step("Profile figures", "plotting/ts_profiles.jl", config_file, period_options...)
        isfile(transport_output_file) ? step("Gateway transports", "plotting/gateway_transports.jl", config_file) :
                                        @info "No online transports ($transport_output_file): no gateway figure"
        first(run_days) < Date(2006, 9, 1) && last(run_days) ≥ Date(2005, 9, 5) && isfile(transport_output_file) &&
            step("Against Tsubouchi et al. (2018)", "analysis/tsubouchi_comparison.jl", config_file)
        @info "Figures in $figure_dir"
    end
end
