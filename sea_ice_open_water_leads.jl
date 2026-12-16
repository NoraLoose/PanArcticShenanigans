# Hibler's (1979) lead closing: only the ice that forms in open water closes leads ([sea_ice] lead_closing = "open_water").
#
# ClimaSeaIce raises the concentration on freezing as ∂t ℵ = (1 − ℵ)/hᶜ ∂t 𝓋, with ∂t 𝓋 the whole cell's volume tendency
# (growth under the ice included) and hᶜ its consolidation thickness (0.05 m). Hibler's rule is
#
#     ∂t ℵ = (1 − ℵ) f(0) / h₀ ,
#
# with f(0) the growth rate of open water and h₀ the thickness of new ice ("lead closing parameter"). In the coupled model
# open water loses its heat to the ocean, which forms frazil once it reaches the freezing point; NumericalEarth hands
# that heat to the ice as the frazil heat flux (per cell, < 0 when ice forms). That flux is the cell's open-water
# growth, (1 − ℵ) f(0) ρᵢ ℒ, so here
#
#     ∂t ℵ = max(0, −Q_frazil) / (ρᵢ ℒ h₀)       on freezing (at most the cell's net growth),
#     ∂t ℵ = ℵ/(2h) ∂t 𝓋                         on melting (ClimaSeaIce's rule, Hibler's),
#
# and growth under the ice only thickens it. Values of h₀: Hibler 0.5 m; NEMO's LIM2 reference namelist and IPSL's ORCA2
# hiccrit 0.3 m; ORCA-LIM (Timmermann et al. 2005) 1.0 m. GLORYS12's value is not published.
#
# The thermodynamic kernel is ClimaSeaIce v0.7.4's `_layered_thermodynamic_time_step!` (snow on ice) with the
# concentration update replaced; everything else (surface solve, snow melt, flooding, mass fluxes) is unchanged. The
# frazil flux is copied from the sea ice–ocean interface after every time step (add_frazil_copy!), so the ice step uses
# the flux of the same coupling step as its bottom heat flux. Upstream: a ClimaSeaIce option (issue first; #224).

using ClimaSeaIce: ClimaSeaIce, SeaIceModel
using ClimaSeaIce.SeaIceThermodynamics: SlabThermodynamics

@eval ClimaSeaIce.SeaIceThermodynamics begin

struct OpenWaterLeadClosing{FT, F}
    lead_closing_thickness :: FT
    frazil_heat :: F   # W m⁻² per cell, < 0 when ice forms (copied from the sea ice–ocean interface)
end

Adapt.adapt_structure(to, e::OpenWaterLeadClosing) =
    OpenWaterLeadClosing(e.lead_closing_thickness, Adapt.adapt(to, e.frazil_heat))

const OpenWaterLeadsSlab = SlabThermodynamics{<:Any, <:Any, <:Any, <:OpenWaterLeadClosing}

thermodynamic_time_step!(model, ::OpenWaterLeadsSlab, ::Nothing, Δt) =
    error("lead_closing = \"open_water\" is written for ice with snow (NumericalEarth's default)")

function thermodynamic_time_step!(model, ice_thermodynamics::OpenWaterLeadsSlab, snow_thermodynamics::SlabThermodynamics, Δt)
    grid = model.grid
    arch = architecture(grid)

    launch!(arch, grid, :xy,
            _open_water_layered_thermodynamic_time_step!,
            model.ice_thickness,
            model.ice_concentration,
            grid, Δt,
            model.clock,
            model.ice_consolidation_thickness,
            ice_thermodynamics,
            snow_thermodynamics,
            model.phase_transitions,
            model.sea_ice_density,
            model.snow_density,
            model.external_heat_fluxes.top,
            model.external_heat_fluxes.bottom,
            model.snow_thickness,
            model.snowfall,
            model.mass_fluxes,
            fields(model))

    return nothing
end

# Volume and concentration after a thermodynamic step: leads close only by open-water growth `Fʷ` (m/s, per cell),
# as new ice `h₀` thick; growth under the ice thickens it; melting follows ClimaSeaIce's ℵ/(2h) rule.
@inline function open_water_volume_update(∂t_𝓋, Fʷ, hⁿ, ℵⁿ, h₀, Δt)
    𝓋ⁿ = hⁿ * ℵⁿ
    𝓋⁺ = max(zero(𝓋ⁿ), 𝓋ⁿ + Δt * ∂t_𝓋)
    ∂t_𝓋 = (𝓋⁺ - 𝓋ⁿ) / Δt
    melting = ∂t_𝓋 < 0

    ℵᵐ = ℵⁿ + Δt * ifelse(hⁿ > 0, ℵⁿ / (2 * hⁿ), zero(hⁿ)) * ∂t_𝓋
    Fᵒ = clamp(Fʷ, zero(Fʷ), max(∂t_𝓋, zero(∂t_𝓋)))   # open-water growth, at most the net growth
    ℵᶠ = ℵⁿ + Δt * Fᵒ / h₀
    ℵ⁺ = max(zero(ℵⁿ), ifelse(melting, ℵᵐ, ℵᶠ))

    # Ice appearing without frazil in an ice-free cell (should not happen): spread as h₀-thick ice
    ℵ⁺ = ifelse((ℵ⁺ == 0) & (𝓋⁺ > 0), 𝓋⁺ / h₀, ℵ⁺)
    h⁺ = ifelse(ℵ⁺ > 0, 𝓋⁺ / ℵ⁺, zero(𝓋⁺))
    ℵ⁺ = ifelse(h⁺ == 0, zero(ℵ⁺), ℵ⁺)

    # Ridging by the thermodynamic step: cap ℵ at 1 and fold the excess into h, conserving 𝓋
    h⁺ = ifelse(ℵ⁺ > 1, 𝓋⁺, h⁺)
    ℵ⁺ = min(ℵ⁺, one(ℵ⁺))

    return h⁺, ℵ⁺
end

@kernel function _open_water_layered_thermodynamic_time_step!(ice_thickness,
                                                              ice_concentration,
                                                              grid,
                                                              Δt,
                                                              clock,
                                                              ice_consolidation_thickness,
                                                              ice_thermodynamics,
                                                              snow_thermodynamics,
                                                              phase_transitions,
                                                              sea_ice_density,
                                                              snow_density,
                                                              top_external_heat_flux,
                                                              bottom_external_heat_flux,
                                                              snow_thickness,
                                                              snowfall,
                                                              mass_fluxes,
                                                              model_fields)

    i, j = @index(Global, NTuple)

    @inbounds hiⁿ = ice_thickness[i, j, 1]
    @inbounds ℵⁿ  = ice_concentration[i, j, 1]
    @inbounds hᶜ  = ice_consolidation_thickness[i, j, 1]
    @inbounds hsⁿ = snow_thickness[i, j, 1]

    Viⁿ = hiⁿ * ℵⁿ
    Vsⁿ = hsⁿ * ℵⁿ

    consolidated_ice = hiⁿ ≥ hᶜ

    liquidus = phase_transitions.liquidus
    bottom_bc = ice_thermodynamics.heat_boundary_conditions.bottom
    @inbounds Si = model_fields.S[i, j, 1]

    Tb = bottom_temperature(i, j, grid, bottom_bc, phase_transitions, model_fields)
    Tm = melting_temperature(liquidus, Si)

    combined_flux = IceSnowConductiveFlux(snow_thermodynamics.internal_heat_flux, ice_thermodynamics.internal_heat_flux)
    Qic = internal_flux_function(combined_flux, phase_transitions, bottom_bc)

    snow_top_bc = snow_thermodynamics.heat_boundary_conditions.top
    Tu = snow_thermodynamics.top_surface_temperature
    Qu = top_external_heat_flux

    Tm = ifelse(hsⁿ > 0, zero(Tm), Tm)

    if !isa(snow_top_bc, PrescribedTemperature)
        if consolidated_ice
            @inbounds Tu⁻ = Tu[i, j, 1]
            Tuⁿ = top_surface_temperature(i, j, grid, snow_top_bc, Tu⁻, Qic, Qu, clock, model_fields)
            Tuⁿ = min(Tuⁿ, Tm)
        else
            Tuⁿ = Tb
        end
        @inbounds Tu[i, j, 1] = Tuⁿ
    end

    @inbounds Tus = Tu[i, j, 1]

    Tsi = interface_temperature(i, j, grid, combined_flux, bottom_bc, phase_transitions, Tus, model_fields)
    @inbounds ice_thermodynamics.top_surface_temperature[i, j, 1] = Tsi

    Qis = ifelse(consolidated_ice, getflux(Qic, i, j, grid, Tus, clock, model_fields), zero(grid))
    Qui = getflux(Qu, i, j, grid, Tus, clock, model_fields)

    Qui_per_ice = ifelse(ℵⁿ > 0, Qui / ℵⁿ, zero(Qui))

    δQ = Qui_per_ice - Qis
    melt_energy = max(zero(δQ), -δQ)

    @inbounds ρs = snow_density[i, j, 1]
    ℒs = phase_transitions.reference_latent_heat

    snow_energy_capacity = ρs * ℒs * hsⁿ / Δt
    Qs  = min(melt_energy, snow_energy_capacity)
    Gs⁻ = Qs / (ρs * ℒs)

    @inbounds ρi = sea_ice_density[i, j, 1]
    ρiℒ = ρi * ℒs
    Qbi = getflux(bottom_external_heat_flux, i, j, grid, Tus, clock, model_fields)

    # Open-water growth (frazil), m/s per cell
    h₀ = ice_thermodynamics.concentration_evolution.lead_closing_thickness
    @inbounds Qᶠ = ice_thermodynamics.concentration_evolution.frazil_heat[i, j, 1]
    Fʷ = max(zero(Qᶠ), -Qᶠ) / ρiℒ

    # Snow-melt energy goes with the new concentration (ClimaSeaIce's fixed point, see thermodynamic_time_step.jl);
    # on freezing the new concentration no longer depends on ∂t𝓋, so that branch is explicit
    α = (Qui - Qbi) / ρiℒ
    β = Qs / ρiℒ

    Cᵐ = ifelse(hiⁿ > zero(hiⁿ), ℵⁿ / (2 * hiⁿ), zero(hiⁿ))
    Kᵐ = Δt * Cᵐ
    ε  = eps(typeof(β))
    Dᵐ = 1 - Kᵐ * β
    ℵᵐ = ifelse(abs(Dᵐ) > ε, (ℵⁿ + Kᵐ * α) / Dᵐ, ℵⁿ + Kᵐ * α)
    ℵᶠ = min(one(ℵⁿ), ℵⁿ + Δt * Fʷ / h₀)

    ∂t_𝓋ᵐ   = α + β * ℵᵐ
    melting = ∂t_𝓋ᵐ < zero(∂t_𝓋ᵐ)
    ℵtmp    = ifelse(melting, ℵᵐ, ℵᶠ)

    Quiᵉᶠᶠ = Qui + Qs * ℵtmp
    ∂t_𝓋 = ice_melt_freeze_tendency(i, j, 1, grid,
                                    phase_transitions,
                                    sea_ice_density,
                                    Tsi,
                                    Quiᵉᶠᶠ, Qbi,
                                    clock, model_fields)

    hiⁿ⁺¹, ℵⁿ⁺¹ = open_water_volume_update(∂t_𝓋, Fʷ, hiⁿ, ℵⁿ, h₀, Δt)

    hsⁿ = ifelse(ℵⁿ⁺¹ > 0, hsⁿ * ℵⁿ / ℵⁿ⁺¹, zero(hsⁿ))

    Gs⁺ = snow_accumulation(i, j, snowfall, ρs, ℵⁿ⁺¹, clock)
    hs⁺ = hsⁿ + Δt * (Gs⁺ - Gs⁻)
    hs⁺ = max(zero(hs⁺), hs⁺)

    hiⁿ⁺¹, hs⁺ = snow_ice_formation(hiⁿ⁺¹, hs⁺, ρi, ρs, phase_transitions.liquid_density)

    hs⁺ = ifelse(ℵⁿ⁺¹ ≤ 0, zero(hs⁺), hs⁺)

    @inbounds ice_concentration[i, j, 1] = ℵⁿ⁺¹
    @inbounds ice_thickness[i, j, 1]     = hiⁿ⁺¹
    @inbounds snow_thickness[i, j, 1]    = hs⁺

    Psᵃᵇˢ = ρs * Gs⁺ * ℵⁿ⁺¹

    @inbounds begin
        mass_fluxes.thermodynamics.ice[i, j, 1]  = ρi * (hiⁿ⁺¹ * ℵⁿ⁺¹ - Viⁿ) / Δt
        mass_fluxes.thermodynamics.snow[i, j, 1] = ρs * (hs⁺ * ℵⁿ⁺¹ - Vsⁿ) / Δt - Psᵃᵇˢ
        mass_fluxes.intercepted_snowfall[i, j, 1] = Psᵃᵇˢ
    end
end

end # @eval

using ClimaSeaIce.SeaIceThermodynamics: OpenWaterLeadClosing

# The sea-ice simulation with its slab thermodynamics' concentration rule replaced by Hibler's, reading the frazil heat
# from `frazil_heat` (a Field on the sea-ice grid, filled by add_frazil_copy!). As with_lead_closing_thickness
# (sea_ice_lim2.jl), the model is rebuilt around the same fields, and the simulation around the new model.
function with_open_water_lead_closing(sea_ice, h₀, frazil_heat)
    model = sea_ice.model
    thermodynamics = model.ice_thermodynamics
    FT = eltype(model.grid)
    new_thermodynamics = SlabThermodynamics(thermodynamics.top_surface_temperature,
                                            thermodynamics.heat_boundary_conditions,
                                            thermodynamics.internal_heat_flux,
                                            OpenWaterLeadClosing(convert(FT, h₀), frazil_heat))
    field_values = [name === :ice_thermodynamics ? new_thermodynamics : getfield(model, name)
                    for name in fieldnames(typeof(model))]
    new_model = SeaIceModel(field_values...)
    return Simulation(new_model; Δt = sea_ice.Δt, stop_time = sea_ice.stop_time, verbose = false)
end

# Copy the frazil heat of the sea ice–ocean interface into `frazil_heat` now and after every time step (the fluxes are
# computed at the end of each coupled step, in update_state!, and used by the next sea-ice step)
function add_frazil_copy!(simulation, coupled_model, frazil_heat)
    source = coupled_model.interfaces.sea_ice_ocean_interface.fluxes.frazil_heat
    copy_frazil!(sim) = (interior(frazil_heat) .= interior(source); nothing)
    copy_frazil!(simulation)
    add_callback!(simulation, copy_frazil!, IterationInterval(1); name = :copy_frazil_heat)
    return nothing
end
