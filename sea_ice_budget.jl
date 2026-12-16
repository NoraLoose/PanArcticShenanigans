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

using Oceananigans.Operators: Azᶜᶜᶜ
using Oceananigans.Fields: ConstantField

mutable struct SeaIceVolumeBudget{A}
    area       :: A        # cell areas on the device (Nx × Ny)
    volume     :: Float64  # volume after the previous step (m³)
    initial    :: Float64
    thermo     :: Float64  # cumulative (m³)
    boundary   :: Float64
    residual   :: Float64
    worst_step :: Float64  # largest |residual| of a single step (m³)
    file       :: String
    next_write :: Float64  # model time (s) of the next line
end

function sea_ice_volume(budget, model)
    h = interior(model.ice_thickness, :, :, 1)
    ℵ = interior(model.ice_concentration, :, :, 1)
    return Float64(sum(h .* ℵ .* budget.area))
end

function boundary_inflow(model)
    𝔉x = interior(model.advection.transports.x.𝓋, :, :, 1)
    𝔉y = interior(model.advection.transports.y.𝓋, :, :, 1)
    return Float64(sum(view(𝔉x, 1, :)) - sum(view(𝔉x, size(𝔉x, 1), :)) +
                   sum(view(𝔉y, :, 1)) - sum(view(𝔉y, :, size(𝔉y, 2))))
end

function add_sea_ice_budget!(simulation, sea_ice, output_dir; restart = false)
    model = sea_ice.model
    model.advection isa IncrementalRemapping || error("[output] sea_ice_budget needs IncrementalRemapping")
    grid = model.grid
    cpu_grid = on_architecture(CPU(), grid)
    Nx, Ny, Nz = size(grid)
    area = on_architecture(architecture(grid), [Azᶜᶜᶜ(i, j, Nz, cpu_grid) for i in 1:Nx, j in 1:Ny])

    file = joinpath(output_dir, "sea_ice_volume_budget.csv")
    budget = SeaIceVolumeBudget(area, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, file, 0.0)
    budget.volume = budget.initial = sea_ice_volume(budget, model)
    budget.next_write = model.clock.time + 86400

    if !(restart && isfile(file))
        open(file, "w") do io
            println(io, "# Sea-ice volume budget (sea_ice_budget.jl), cumulative from the start of this run segment, km³")
            println(io, "time_days,volume,delta_volume,thermodynamics,boundary,residual,worst_step_residual")
        end
    end
    @info @sprintf("Sea-ice volume budget: %.1f km³ at the start, written daily to %s", budget.initial / 1e9, file)

    # The ice density: a ConstantField by default (no interior), else a field
    ρ = model.sea_ice_density isa ConstantField ? model.sea_ice_density.constant : interior(model.sea_ice_density, :, :, 1)

    function step_budget!(sim)
        V = sea_ice_volume(budget, model)
        Δt = sim.Δt
        m = interior(model.mass_fluxes.thermodynamics.ice, :, :, 1)
        thermo = Float64(sum(m ./ ρ .* budget.area)) * Δt
        boundary = boundary_inflow(model)
        residual = (V - budget.volume) - thermo - boundary

        budget.thermo += thermo
        budget.boundary += boundary
        budget.residual += residual
        budget.worst_step = max(budget.worst_step, abs(residual))
        budget.volume = V

        if model.clock.time ≥ budget.next_write
            open(budget.file, "a") do io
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
