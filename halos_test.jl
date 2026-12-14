# [test] halo_steps = N: save every field of the coupled model, halos included, after the initialization (step 0) and
# after each of the first N steps, then stop. Run on 1 GPU and on several, then compare the stored values near the
# seams, halos included, at the same global (i, j, k): analysis/compare_halos.jl. A halo value read before it is
# current shows there before the interior differs. Included by panarctic.jl in place of run!.

using JLD2
using Oceananigans.Fields: Field
using Oceananigans.Grids: AbstractGrid
using Oceananigans.DistributedComputations: all_reduce

# Every Field inside x (named tuples and structs, to `depth` levels), as (array with halos, first indices)
function collect_fields!(out, prefix, x, depth)
    if x isa Field
        out[prefix] = (Array(parent(x.data)), first.(axes(x.data)))
    elseif x isa AbstractArray && !(x isa Oceananigans.Fields.AbstractField) && ndims(x) == 3 && Base.has_offset_axes(x)
        # grid arrays with halos (bottom height, z-star σ); not ZeroField and the like, which have no axes of their own
        out[prefix] = (Array(parent(x)), first.(axes(x)))
    elseif depth > 0 && x isa Union{NamedTuple, Tuple}
        for (name, value) in pairs(x)
            collect_fields!(out, "$prefix.$name", value, depth - 1)
        end
    elseif depth > 0 && isstructtype(typeof(x)) && !(x isa Union{AbstractGrid, AbstractArray, Number, Function, Module, Symbol, String})
        for name in fieldnames(typeof(x))
            isdefined(x, name) && collect_fields!(out, "$prefix.$name", getfield(x, name), depth - 1)
        end
    end
    return out
end

function stored_fields()
    out = Dict{String, Any}()
    collect_fields!(out, "ocean", merge(child.velocities, child.tracers, (; η = child.free_surface.displacement)), 1)
    collect_fields!(out, "ocean.closure", child.closure_fields, 2)   # CATKE: κu, κc, κe, Jᵇ, Jʳ (also in the halos)
    collect_fields!(out, "ocean.transport", child.transport_velocities, 1)   # advecting velocities (z-star)
    collect_fields!(out, "ocean.free_surface", child.free_surface, 3)   # barotropic U, V, η and their filtered state
    collect_fields!(out, "ocean.G", child.timestepper.Gⁿ, 1)            # the tendencies of the last stage
    collect_fields!(out, "ocean.pressure", child.pressure, 1)           # hydrostatic pressure anomaly
    grid = child.grid                                                   # static and z-star grid fields, halos included
    collect_fields!(out, "ocean.grid.bottom", grid.immersed_boundary, 1)
    collect_fields!(out, "ocean.grid.z", grid.underlying_grid.z, 1)
    ice = sea_ice.model
    collect_fields!(out, "ice", merge(ice.velocities, (; h = ice.ice_thickness, ℵ = ice.ice_concentration)), 1)
    collect_fields!(out, "ice.dynamics", ice.dynamics, 3)   # auxiliaries (stresses) and external stresses
    interfaces = coupled_model.interfaces
    for name in (:atmosphere_ocean_interface, :atmosphere_sea_ice_interface, :sea_ice_ocean_interface)
        interface = getproperty(interfaces, name)
        isnothing(interface) || collect_fields!(out, "$name.fluxes", interface.fluxes, 2)
    end
    collect_fields!(out, "net_fluxes", interfaces.net_fluxes, 3)
    collect_fields!(out, "atmosphere_state", interfaces.exchanger.atmosphere.state, 2)   # atmosphere on the ocean grid
    return out
end

# Global x index of the rank's first column (split in x only)
Nx_local = size(child.grid, 1)
if arch isa Distributed
    widths = zeros(Int, prod(arch.ranks))
    widths[rank + 1] = Nx_local
    widths = all_reduce(+, widths, arch)
    i_offset = sum(widths[1:rank])
else
    i_offset = 0
end

function save_stored_fields(step)
    suffix = arch isa Distributed ? "_rank$rank" : ""
    file = joinpath(output_dir, "halos_step$(step)$(suffix).jld2")
    fields = stored_fields()
    jldsave(file; fields, i_offset, Nx_local, Ny = size(child.grid, 2), Nz = size(child.grid, 3))
    @info "[test] halo_steps: step $step, $(length(fields)) fields saved to $(file)"
end

# [test] halo_substeps = true: also save inside each RK stage of the first step, as steps 101, 102, ... (labels in the log)
substep_saves = Ref(-1)   # -1: not saving
function save_substep(model, label)
    (model === child && substep_saves[] ≥ 0) || return nothing
    substep_saves[] += 1
    n = 100 + substep_saves[]
    @info "[test] halo_substeps: $n = stage $(model.clock.stage), after $label"
    save_stored_fields(n)
    return nothing
end
halo_substeps = get(config["test"], "halo_substeps", false)
halo_substeps && Base.include(Oceananigans.Models.HydrostaticFreeSurfaceModels, joinpath(@__DIR__, "halo_substeps.jl"))

halo_steps = config["test"]["halo_steps"]
Oceananigans.initialize!(simulation)   # computes the fluxes for the first step
save_stored_fields(0)
for step in 1:halo_steps
    substep_saves[] = (step == 1 && halo_substeps) ? 0 : -1
    time_step!(simulation)
    substep_saves[] = -1
    save_stored_fields(step)
end
isdefined(Main, :end_of_test) ? end_of_test() : exit()   # in a session (session.sh): end the request, keep Julia up
