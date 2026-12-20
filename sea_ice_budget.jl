# Ice volume budget of the whole domain ([output] sea_ice_budget = true): a check that the sea ice conserves its volume.
#
# Every time step, after the step:
#   ΔV         change of the ice volume Σ h ℵ A (m³)
#   thermo     volume made (+) or melted (−) by the thermodynamic step, Σ mass_fluxes.thermodynamics.ice / ρᵢ A Δt
#   boundary   volume carried in (+) through the open sides by the transport (the remapping's face transports, m³ per
#              step, on the domain's outer faces; zero on closed sides)
#   residual   ΔV − thermo − boundary: ice lost or created by anything else (clipping of negative volume, the cut-off of
#              nearly empty cells, masking, open-boundary halos). Ridging conserves volume and is not in it.
# Cumulative values are written once a day to sea_ice_volume_budget.csv in the run's folder (km³), with the volume
# itself, so the residual can be compared with the total and with the two terms.
#
# Needs IncrementalRemapping (the face transports); the sums are over the interior, on the device.
#
# On a split grid ([parallel] partition = [Px, 1], patch 316): each rank sums its own cells, and the three sums of a step
# go through one all_reduce, so every rank holds the domain's values and rank 0 writes the file. The x faces counted as
# the domain's edges are rank 1's first and rank Px's last (the faces between ranks are seams, not edges); the y faces
# (the open sides) are every rank's first and last, as the grid is not split in y. On one GPU this is the serial budget.

using Oceananigans.Operators: Azᶜᶜᶜ
using Oceananigans.Fields: ConstantField
using Oceananigans.DistributedComputations: Distributed, all_reduce

mutable struct SeaIceVolumeBudget{A}
    area       :: A        # cell areas on the device (this rank's Nx × Ny)
    volume     :: Float64  # volume after the previous step (m³, whole domain)
    initial    :: Float64
    thermo     :: Float64  # cumulative (m³)
    boundary   :: Float64
    residual   :: Float64
    worst_step :: Float64  # largest |residual| of a single step (m³)
    file       :: String
    next_write :: Float64  # model time (s) of the next line
end

# Whether this rank holds the domain's west (first) and east (last) x faces: always on one GPU
domain_x_edges(arch) = (true, true)
domain_x_edges(arch::Distributed) = (arch.local_index[1] == 1, arch.local_index[1] == arch.ranks[1])

# This rank's ice volume (m³)
local_sea_ice_volume(budget, model) =
    Float64(sum(interior(model.ice_thickness, :, :, 1) .* interior(model.ice_concentration, :, :, 1) .* budget.area))

# This rank's part of the volume carried in through the domain's outer faces (m³ per step)
function local_boundary_inflow(model, (west, east))
    𝔉x = interior(model.advection.transports.x.𝓋, :, :, 1)
    𝔉y = interior(model.advection.transports.y.𝓋, :, :, 1)
    inflow = Float64(sum(view(𝔉y, :, 1)) - sum(view(𝔉y, :, size(𝔉y, 2))))
    west && (inflow += Float64(sum(view(𝔉x, 1, :))))
    east && (inflow -= Float64(sum(view(𝔉x, size(𝔉x, 1), :))))
    return inflow
end

function add_sea_ice_budget!(simulation, sea_ice, output_dir; restart = false)
    model = sea_ice.model
    model.advection isa IncrementalRemapping || error("[output] sea_ice_budget needs IncrementalRemapping")
    grid = model.grid
    arch = architecture(grid)
    writer = !(arch isa Distributed) || arch.local_rank == 0
    edges = domain_x_edges(arch)
    cpu_grid = on_architecture(CPU(), grid)
    Nx, Ny, Nz = size(grid)
    area = on_architecture(architecture(grid), [Azᶜᶜᶜ(i, j, Nz, cpu_grid) for i in 1:Nx, j in 1:Ny])

    file = joinpath(output_dir, "sea_ice_volume_budget.csv")
    budget = SeaIceVolumeBudget(area, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, file, 0.0)
    budget.volume = budget.initial = all_reduce(+, local_sea_ice_volume(budget, model), arch)
    budget.next_write = model.clock.time + 86400

    if writer && !(restart && isfile(file))
        open(file, "w") do io
            println(io, "# Sea-ice volume budget (sea_ice_budget.jl), cumulative from the start of this run segment, km³")
            println(io, "time_days,volume,delta_volume,thermodynamics,boundary,residual,worst_step_residual")
        end
    end
    @info @sprintf("Sea-ice volume budget: %.1f km³ at the start, written daily to %s", budget.initial / 1e9, file)

    # The ice density: a ConstantField by default (no interior), else a field
    ρ = model.sea_ice_density isa ConstantField ? model.sea_ice_density.constant : interior(model.sea_ice_density, :, :, 1)

    function step_budget!(sim)
        m = interior(model.mass_fluxes.thermodynamics.ice, :, :, 1)
        local_sums = [local_sea_ice_volume(budget, model),
                      Float64(sum(m ./ ρ .* budget.area)) * sim.Δt,
                      local_boundary_inflow(model, edges)]
        V, thermo, boundary = all_reduce(+, local_sums, arch)   # every rank enters, every step
        residual = (V - budget.volume) - thermo - boundary

        budget.thermo += thermo
        budget.boundary += boundary
        budget.residual += residual
        budget.worst_step = max(budget.worst_step, abs(residual))
        budget.volume = V

        if model.clock.time ≥ budget.next_write
            writer && open(budget.file, "a") do io
                @printf(io, "%.4f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n", model.clock.time / 86400, V / 1e9,
                        (V - budget.initial) / 1e9, budget.thermo / 1e9, budget.boundary / 1e9, budget.residual / 1e9,
                        budget.worst_step / 1e9)
            end
            budget.next_write += 86400
        end
        return nothing
    end

    add_callback!(simulation, step_budget!, IterationInterval(1); name = :sea_ice_budget)
    return budget
end
