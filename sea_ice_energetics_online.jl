# The sea ice's kinetic-energy budget computed in the run ([output] sea_ice_energetics = true): every time step, each
# force of ClimaSeaIce's momentum equation dotted with the ice velocity, as the model itself evaluates it, averaged
# over `average_hours` and written to arctic_sea_ice_energetics.jld2 (W/m², J/m² for the kinetic energy). The exact
# version of analysis/sea_ice_energetics.jl (daily means of offline terms, 309), and the check that the budget closes.
#
# ClimaSeaIce's split-explicit (mEVP) step moves u towards the solution of, at each u face (and likewise for v):
#
#   mᵢ (u − uⁿ)/Δt = ℵ(−τ_top + τ_bottom) + ∂ⱼσ₁ⱼ − mᵢ g ∂ₓη − mᵢ (f × u)ₓ − c_basal u
#
# with the parts of τ_top, τ_bottom that depend on u treated implicitly (explicit_τx − implicit_τx_coefficient · u,
# sea_ice_external_stress.jl) and uⁿ the velocity at the start of the step (the rheology's auxiliary field). After the
# step, each term times u:
#
#   wind_work         ℵ(−τ_top)·u           the wind's work on the ice (Pₐ)
#   ocean_drag_work   ℵ τ_bottom·u          the ocean's drag on the ice (−P_io, negative)
#   ocean_work        −ℵ τ_bottom·uₒ        what the ice's stress does on the ocean's top cell (P_o); P_io − P_o = D_bl
#   internal_work     (∂ⱼσᵢⱼ)·u              the rheology (−D_int plus the divergence of σ·u, which sums to the work at
#                                           the coasts and open sides over a region)
#   tilt_work         −mᵢ g ∇η·u            the sea-surface tilt
#   coriolis_work     −mᵢ (f × u)·u         zero in the continuous equations; on the C grid it is not exactly
#   basal_work        −c_basal |u|²         the landfast basal stress (zero where none)
#   acceleration_work mᵢ (u − uⁿ)/Δt · u    the change of the ice's momentum over the step, dotted with u
#   kinetic_energy    ½ mᵢ |u|²             J/m²
#
# If the mEVP has converged, acceleration_work = the sum of the seven forces' work; the difference is the
# non-convergence (and the cells set to free drift or zero below the minimum mass or concentration). That difference is
# the budget's closure: a large one would be an energy error. The face values are split half to each neighbouring
# cell, so regional sums are sums over faces. Computed from the velocities, stresses and σ after the step (the last
# substep's), on the device; ~nine 2D fields, cheap next to the EVP.

using ClimaSeaIce: ice_mass
using ClimaSeaIce.SeaIceDynamics: explicit_τx, explicit_τy, implicit_τx_coefficient, implicit_τy_coefficient,
                                   basal_τx_coefficient, basal_τy_coefficient, x_f_cross_U_2D, y_f_cross_U_2D
using ClimaSeaIce.Rheologies: ∂ⱼ_σ₁ⱼ, ∂ⱼ_σ₂ⱼ, immersed_∂ⱼ_σ₁ⱼ, immersed_∂ⱼ_σ₂ⱼ
using Oceananigans.Architectures: architecture
using Oceananigans.Operators: ℑxᶠᵃᵃ, ℑyᵃᶠᵃ, ∂xᶠᶜᶜ, ∂yᶜᶠᶜ
using Oceananigans.Utils: launch!
using Oceananigans.Utils.KernelAbstractions: @kernel, @index

const sea_ice_energetics_names = (:wind_work, :ocean_drag_work, :ocean_work, :internal_work, :tilt_work,
                                  :coriolis_work, :basal_work, :acceleration_work, :kinetic_energy)

# The nine terms at u face (i, j), as a tuple in the order of sea_ice_energetics_names
@inline function sea_ice_energetics_x(i, j, grid, d, fields, clock, uₒ, Nzₒ, Δt)
    k  = size(grid, 3)
    mᵢ = ℑxᶠᵃᵃ(i, j, k, grid, ice_mass, fields.h, fields.ℵ, fields.ρ)
    ℵᵢ = ℑxᶠᵃᵃ(i, j, k, grid, fields.ℵ)
    u  = @inbounds fields.u[i, j, k]
    U  = (u = fields.u, v = fields.v)
    F_top  = ℵᵢ * (- explicit_τx(i, j, k, grid, d.top, clock, fields) + implicit_τx_coefficient(i, j, k, grid, d.top, clock, fields) * u)
    F_bot  = ℵᵢ * (  explicit_τx(i, j, k, grid, d.bottom, clock, fields) - implicit_τx_coefficient(i, j, k, grid, d.bottom, clock, fields) * u)
    F_int  = ∂ⱼ_σ₁ⱼ(i, j, k, grid, d.rheology, clock, fields, d.u_bc) + immersed_∂ⱼ_σ₁ⱼ(i, j, k, grid, d.u_bc, d.rheology, clock, fields)
    F_tilt = - mᵢ * d.free_surface.g * ∂xᶠᶜᶜ(i, j, k, grid, d.free_surface.η)
    F_cor  = - mᵢ * x_f_cross_U_2D(i, j, k, grid, d.coriolis, U)
    F_bas  = - basal_τx_coefficient(i, j, k, grid, d.basal, fields) * u
    a      = mᵢ * (u - @inbounds(fields.uⁿ[i, j, k])) / Δt
    uo     = @inbounds uₒ[i, j, Nzₒ]
    terms  = (F_top * u, F_bot * u, - F_bot * uo, F_int * u, F_tilt * u, F_cor * u, F_bas * u, a * u, mᵢ * u^2 / 2)
    return ifelse(mᵢ > 0, terms, map(zero, terms))
end

@inline function sea_ice_energetics_y(i, j, grid, d, fields, clock, vₒ, Nzₒ, Δt)
    k  = size(grid, 3)
    mᵢ = ℑyᵃᶠᵃ(i, j, k, grid, ice_mass, fields.h, fields.ℵ, fields.ρ)
    ℵᵢ = ℑyᵃᶠᵃ(i, j, k, grid, fields.ℵ)
    v  = @inbounds fields.v[i, j, k]
    U  = (u = fields.u, v = fields.v)
    F_top  = ℵᵢ * (- explicit_τy(i, j, k, grid, d.top, clock, fields) + implicit_τy_coefficient(i, j, k, grid, d.top, clock, fields) * v)
    F_bot  = ℵᵢ * (  explicit_τy(i, j, k, grid, d.bottom, clock, fields) - implicit_τy_coefficient(i, j, k, grid, d.bottom, clock, fields) * v)
    F_int  = ∂ⱼ_σ₂ⱼ(i, j, k, grid, d.rheology, clock, fields, d.v_bc) + immersed_∂ⱼ_σ₂ⱼ(i, j, k, grid, d.v_bc, d.rheology, clock, fields)
    F_tilt = - mᵢ * d.free_surface.g * ∂yᶜᶠᶜ(i, j, k, grid, d.free_surface.η)
    F_cor  = - mᵢ * y_f_cross_U_2D(i, j, k, grid, d.coriolis, U)
    F_bas  = - basal_τy_coefficient(i, j, k, grid, d.basal, fields) * v
    a      = mᵢ * (v - @inbounds(fields.vⁿ[i, j, k])) / Δt
    vo     = @inbounds vₒ[i, j, Nzₒ]
    terms  = (F_top * v, F_bot * v, - F_bot * vo, F_int * v, F_tilt * v, F_cor * v, F_bas * v, a * v, mᵢ * v^2 / 2)
    return ifelse(mᵢ > 0, terms, map(zero, terms))
end

@kernel function _sea_ice_energetics!(out, grid, d, fields, clock, uₒ, vₒ, Nzₒ, Δt)
    i, j = @index(Global, NTuple)
    x⁻ = sea_ice_energetics_x(i,     j,     grid, d, fields, clock, uₒ, Nzₒ, Δt)
    x⁺ = sea_ice_energetics_x(i + 1, j,     grid, d, fields, clock, uₒ, Nzₒ, Δt)
    y⁻ = sea_ice_energetics_y(i,     j,     grid, d, fields, clock, vₒ, Nzₒ, Δt)
    y⁺ = sea_ice_energetics_y(i,     j + 1, grid, d, fields, clock, vₒ, Nzₒ, Δt)
    p  = map((a, b, c, e) -> (a + b + c + e) / 2, x⁻, x⁺, y⁻, y⁺)
    @inbounds begin
        out.wind_work[i, j, 1]         = p[1]
        out.ocean_drag_work[i, j, 1]   = p[2]
        out.ocean_work[i, j, 1]        = p[3]
        out.internal_work[i, j, 1]     = p[4]
        out.tilt_work[i, j, 1]         = p[5]
        out.coriolis_work[i, j, 1]     = p[6]
        out.basal_work[i, j, 1]        = p[7]
        out.acceleration_work[i, j, 1] = p[8]
        out.kinetic_energy[i, j, 1]    = p[9]
    end
end

"""
    add_sea_ice_energetics!(simulation, sea_ice, ocean_child, output_file; average_hours, restart)

Every time step, the sea ice's energy terms (see the top of sea_ice_energetics_online.jl) into nine 2D fields, written
as averages over `average_hours` to `output_file`.
"""
function add_sea_ice_energetics!(simulation, sea_ice, ocean_child, output_file; average_hours, restart)
    model    = sea_ice.model
    grid     = model.grid
    dynamics = model.dynamics
    out = NamedTuple{sea_ice_energetics_names}(Tuple(Field{Center, Center, Nothing}(grid) for _ in sea_ice_energetics_names))
    d = (; top = dynamics.external_momentum_stresses.top, bottom = dynamics.external_momentum_stresses.bottom,
           rheology = dynamics.rheology, coriolis = dynamics.coriolis, basal = dynamics.basal_stress,
           free_surface = dynamics.free_surface,
           u_bc = model.velocities.u.boundary_conditions.immersed, v_bc = model.velocities.v.boundary_conditions.immersed)
    uₒ, vₒ = ocean_child.velocities.u, ocean_child.velocities.v
    Nzₒ = size(ocean_child.grid, 3)
    size(ocean_child.grid)[1:2] == size(grid)[1:2] ||
        error("The sea ice's grid ($(size(grid))) and the ocean's ($(size(ocean_child.grid))) differ horizontally")

    function step_sea_ice_energetics!(sim)
        fields = merge(dynamics.auxiliaries.fields, model.velocities,
                       (; h = model.ice_thickness, ℵ = model.ice_concentration, ρ = model.sea_ice_density,
                          free_surface = dynamics.free_surface))
        launch!(architecture(grid), grid, :xy, _sea_ice_energetics!,
                out, grid, d, fields, model.clock, uₒ, vₒ, Nzₒ, sim.Δt)
        return nothing
    end

    add_callback!(simulation, step_sea_ice_energetics!, IterationInterval(1); name = :sea_ice_energetics)
    simulation.output_writers[:sea_ice_energetics] = JLD2Writer(model, out; filename = output_file,
                                                                schedule = AveragedTimeInterval(average_hours * hours),
                                                                overwrite_files = !restart)
    @info "Sea-ice energetics every time step, averaged over $average_hours h: $output_file"
    return out
end
