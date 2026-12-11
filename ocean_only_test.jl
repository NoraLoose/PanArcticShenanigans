# A test of the ocean alone ([test] ocean_only = true), included by panarctic.jl once the nested ocean is built: no sea
# ice, atmosphere or land, so no surface fluxes. Runs to end_date with the [output] averages of T, S, u, v and η, then
# stops. For comparing a split run with a run on one GPU without the sea ice (analysis/compare_split.jl).

ocean.stop_time = stop_time
(; u, v) = child.velocities
ocean.output_writers[:ocean] = JLD2Writer(child, (; T = child.tracers.T, S = child.tracers.S, u, v,
                                                    η = child.free_surface.displacement);
                                          filename = ocean_output_file,
                                          schedule = AveragedTimeInterval(config["output"]["average_hours"] * hours),
                                          overwrite_files = true)
@info "Ocean only ([test] ocean_only): to $(end_date), no sea ice, atmosphere or land"
run!(ocean)
@info "Ocean-only test done"
exit()
