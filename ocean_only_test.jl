# A test of the ocean alone ([test] ocean_only = true), included by panarctic.jl once the nested ocean is built: no sea
# ice, atmosphere or land, so no surface fluxes. Runs to end_date with the [output] averages of T, S, u, v and η, then
# stops. For comparing a split run with a run on one GPU without the sea ice (analysis/compare_split.jl).

#
# [test] steps = N: instead, instantaneous output after each of the first N steps, the barotropic transports U and V
# included, then stop. Compared step by step (analysis/compare_split.jl), it shows which fields differ first: η, U and V
# (the free surface and its open sides) or u, v, T and S alone (the baroclinic step).

ocean.stop_time = stop_time
(; u, v) = child.velocities
outputs = (; T = child.tracers.T, S = child.tracers.S, u, v, η = child.free_surface.displacement)
schedule = AveragedTimeInterval(config["output"]["average_hours"] * hours)

steps = get(config["test"], "steps", nothing)
if !isnothing(steps)
    ocean.stop_iteration = steps
    outputs = merge(outputs, child.free_surface.barotropic_velocities)   # U, V
    schedule = IterationInterval(1)
end

# Every rank must take the same number of barotropic substeps as the run on one GPU
println("[rank $rank] barotropic substeps: $(length(child.free_surface.substepping.averaging_weights))")

ocean.output_writers[:ocean] = JLD2Writer(child, outputs; filename = ocean_output_file, schedule, overwrite_files = true)
@info "Ocean only ([test] ocean_only): " * (isnothing(steps) ? "to $(end_date)" : "$steps steps, every step saved") *
      ", no sea ice, atmosphere or land"
run!(ocean)
@info "Ocean-only test done"
isdefined(Main, :end_of_test) ? end_of_test() : exit()   # in a session (session.sh): end the request, keep Julia up
