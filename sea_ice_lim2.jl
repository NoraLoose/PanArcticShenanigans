# Sea-ice options that bring ClimaSeaIce closer to GLORYS12's LIM2, loaded by panarctic.jl when either is set. Two pieces:
#
# 1. [sea_ice] lead_closing_thickness (m): the thickness h₀ of new ice in the lead-closing rule. ClimaSeaIce raises the
#    concentration on freezing as ∂t ℵ = (1 − ℵ)/hᶜ ∂t 𝓋 (Hibler 1979) with hᶜ its consolidation thickness (0.05 m), so
#    leads close as if new ice were 5 cm thick. LIM2 uses hiccrit: 0.3 m in NEMO's reference namelist and ORCA2 (its
#    comment recommends 1.0 m); GLORYS12's value is not published. LeadClosingEvolution keeps ClimaSeaIce's rule (and its
#    melting branch, ℵ/(2h) ∂t 𝓋) with h₀ in place of hᶜ, so the consolidation thickness (which decides when the slab's
#    surface temperature is solved) is unchanged (ClimaSeaIce.jl #224). LIM2's own closing rate is (1 − ℵ²)^½ / h₀ applied
#    to the heat budget of the leads only; ClimaSeaIce has one volume tendency for the whole cell, so its (1 − ℵ) form is
#    kept. The snow branch's fixed point (layered kernel) still uses hᶜ to choose between melting and freezing; the update
#    itself uses h₀.
#
# 2. [sea_ice] ice_ocean_heat_flux = "lim2": LIM2's ice–ocean heat flux (limthd_2.F90, McPhee 1992), a bulk flux
#    ρ c_p 0.006 u★ (T − T_f(S)) against the top ocean cell (NumericalEarth's IceBathHeatFlux), with u★ = √Cᴰ |uⁱ − uᵒ|
#    (LIM2's ust2s, from the ice–ocean drag) clamped to 0.005–0.02 m/s. NumericalEarth's default is the three-equation
#    flux with Γ_T = 0.0095 and a constant u★ = 0.002 m/s: an exchange velocity of 1.9e-5 m/s, against LIM2's 3e-5 at its
#    minimum and ~6e-5 for typical slips.

using Oceananigans.Architectures: Adapt
using ClimaSeaIce: SeaIceModel
using ClimaSeaIce.SeaIceThermodynamics: SeaIceThermodynamics, SlabThermodynamics, ProportionalEvolution
using NumericalEarth.EarthSystemModels: IceBathHeatFlux
using NumericalEarth.EarthSystemModels: InterfaceComputations

#####
##### Lead closing with its own thickness
#####

struct LeadClosingEvolution{FT}
    lead_closing_thickness :: FT
end

@inline SeaIceThermodynamics.concentration_thermodynamic_step(e::LeadClosingEvolution, ∂t_𝓋, ℵⁿ, hⁿ, hᶜ, Δt) =
    SeaIceThermodynamics.concentration_thermodynamic_step(ProportionalEvolution(), ∂t_𝓋, ℵⁿ, hⁿ, e.lead_closing_thickness, Δt)

# The sea-ice simulation with its slab thermodynamics' concentration rule replaced. NumericalEarth builds the
# thermodynamics itself (no keyword for the rule), so the model is rebuilt around the same fields, and the simulation
# around the new model (it has no callbacks yet).
function with_lead_closing_thickness(sea_ice, h₀)
    model = sea_ice.model
    thermodynamics = model.ice_thermodynamics
    FT = eltype(model.grid)
    new_thermodynamics = SlabThermodynamics(thermodynamics.top_surface_temperature,
                                            thermodynamics.heat_boundary_conditions,
                                            thermodynamics.internal_heat_flux,
                                            LeadClosingEvolution(convert(FT, h₀)))
    field_values = [name === :ice_thermodynamics ? new_thermodynamics : getfield(model, name)
                    for name in fieldnames(typeof(model))]
    new_model = SeaIceModel(field_values...)
    return Simulation(new_model; Δt = sea_ice.Δt, stop_time = sea_ice.stop_time, verbose = false)
end

#####
##### LIM2's ice–ocean heat flux
#####

struct ClampedDragFrictionVelocity{U, V, I, J, FT}
    uᵒ :: U
    vᵒ :: V
    uⁱ :: I
    vⁱ :: J
    drag_coefficient :: FT
    minimum_friction_velocity :: FT
    maximum_friction_velocity :: FT
    kᴺ :: Int
end

Adapt.adapt_structure(to, f::ClampedDragFrictionVelocity) =
    ClampedDragFrictionVelocity(Adapt.adapt(to, f.uᵒ), Adapt.adapt(to, f.vᵒ), Adapt.adapt(to, f.uⁱ), Adapt.adapt(to, f.vⁱ),
                                f.drag_coefficient, f.minimum_friction_velocity, f.maximum_friction_velocity, f.kᴺ)

@inline clamped_Δu²(i, j, f) = @inbounds (f.uⁱ[i, j, 1] - f.uᵒ[i, j, f.kᴺ])^2
@inline clamped_Δv²(i, j, f) = @inbounds (f.vⁱ[i, j, 1] - f.vᵒ[i, j, f.kᴺ])^2

# As LIM2's ust2s: half the drag coefficient times the sum of the squared slips on the cell's four faces
@inline function InterfaceComputations.get_friction_velocity(f::ClampedDragFrictionVelocity, i, j, grid, τˣ, τʸ, ρᵒᶜ)
    Δ² = (clamped_Δu²(i, j, f) + clamped_Δu²(i + 1, j, f) + clamped_Δv²(i, j, f) + clamped_Δv²(i, j + 1, f)) / 2
    return clamp(sqrt(f.drag_coefficient * Δ²), f.minimum_friction_velocity, f.maximum_friction_velocity)
end

# NumericalEarth's IceBathHeatFlux has no Adapt method (ThreeEquationHeatFlux has one), so a friction velocity that
# holds fields reaches the GPU kernel as CPU-side Fields ("GPU compilation of … _compute_sea_ice_ocean_fluxes!").
# Same on NumericalEarth main: worth an upstream fix.
Adapt.adapt_structure(to, f::IceBathHeatFlux) =
    IceBathHeatFlux(f.heat_transfer_coefficient, Adapt.adapt(to, f.friction_velocity))

function lim2_heat_flux(sea_ice, ocean_model)
    uⁱ, vⁱ = sea_ice.model.velocities.u, sea_ice.model.velocities.v
    Cᴰ = sea_ice.model.dynamics.external_momentum_stresses.bottom.Cᴰ
    FT = typeof(Cᴰ)
    u★ = ClampedDragFrictionVelocity(ocean_model.velocities.u, ocean_model.velocities.v, uⁱ, vⁱ,
                                     Cᴰ, convert(FT, 0.005), convert(FT, 0.02), size(ocean_model.grid, 3))
    @info "Ice–ocean heat flux: LIM2 bulk, ρ c_p 0.006 u★ (T − T_f), u★ = √Cᴰ |uⁱ − uᵒ| in 0.005–0.02 m/s, Cᴰ = $Cᴰ"
    return IceBathHeatFlux(FT; heat_transfer_coefficient = 0.006, friction_velocity = u★)
end
