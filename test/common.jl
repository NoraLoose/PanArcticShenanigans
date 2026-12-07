# Shared by test/runtests.jl and test/real_data.jl: the test folders, and running a script as a user would.

using Test, TOML, JLD2, Dates

const repo = dirname(@__DIR__)
work = ""   # set by setup_test_folders!

"""
    setup_test_folders!(dir; synthetic, keep_output = false)

Make `dir` the folder of everything the tests write: a paths file there (PANARCTIC_PATHS) with the data, output,
figure and validation folders in it, the last three cleared (the data, synthetic or downloaded, are kept between runs;
the output too with `keep_output`, for model output made by another job). `synthetic` is PANARCTIC_SYNTHETIC_DATA:
"true", or the datasets to fake (test/synthetic_data.jl).
"""
function setup_test_folders!(dir; synthetic, keep_output = false)
    global work = abspath(dir)
    for folder in (keep_output ? ("figures", "validation") : ("output", "figures", "validation"))
        rm(joinpath(work, folder); recursive = true, force = true)
    end
    paths_file = joinpath(mkpath(work), "paths.toml")
    open(paths_file, "w") do io
        TOML.print(io, Dict("paths" => Dict("data_dir"        => joinpath(work, "data"),
                                            "output_dir"      => joinpath(work, "output"),
                                            "figure_dir"      => joinpath(work, "figures"),
                                            "validation_dir"  => joinpath(work, "validation"),
                                            "diagnostics_dir" => "")))
    end
    ENV["PANARCTIC_PATHS"] = paths_file
    ENV["PANARCTIC_SYNTHETIC_DATA"] = synthetic
    @info "Tests in $work, synthetic data: $synthetic"
    return work
end

config(name)  = joinpath(@__DIR__, "configs", "$name.toml")
output(name)  = joinpath(work, "output", name)
figures(name) = joinpath(work, "figures", name)

"Run `script` (relative to the repository) with `args` in a Julia process of its own; true if it succeeds"
function julia(script, args...; env = ())
    command = `$(Base.julia_cmd()) --project=$repo $(joinpath(repo, script)) $args`
    @info "Running $script $(join(args, " "))"
    elapsed = @elapsed ok = success(pipeline(addenv(command, env...); stdout, stderr))
    @info "$script: $(ok ? "done" : "FAILED") in $(round(Int, elapsed)) s"
    return ok
end

# The iterations saved in an Oceananigans JLD2 output file, and a field at the last of them
saved_iterations(file) = jldopen(f -> sort(filter(!=("serialized"), keys(f["timeseries/t"])), by = s -> parse(Int, s)), file)
saved_times(file) = length(saved_iterations(file))
last_saved(file, name) = jldopen(f -> f["timeseries/$name/$(last(saved_iterations(file)))"], file)
all_finite(file, name) = jldopen(f -> all(all(isfinite, f["timeseries/$name/$i"]) for i in saved_iterations(file)), file)
