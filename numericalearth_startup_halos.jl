# NumericalEarth/NumericalEarth.jl#792 (Enrique Curchitser, open), ported to the pinned NumericalEarth (fjp/net-inflow-glorys):
# remove this file and its include in panarctic.jl once a NumericalEarth with #792 reaches PanArctic.
#
# The coupled model raises the initial ocean temperature to the freezing point where it is below it (interior cells only)
# and does not fill the halos again; the first interface fluxes, computed over the halo columns too, then read the old
# temperature there. On a split grid the seam's halo columns differ from one GPU (2026-12-15: ocean T at (34–36, 59–62, 20),
# and the wind stress at the seam face, net_fluxes.ocean.u, in 5 owned cells, which seeds the 1- vs 2-GPU difference in
# step 1). #792 fills the temperature halos after the change, and the sea ice state's halos before the first fluxes.

@eval NumericalEarth.EarthSystemModels function above_freezing_ocean_temperature!(ocean, grid, sea_ice)
    Tᵒᶜ = ocean_temperature(ocean)
    Sᵒᶜ = ocean_salinity(ocean)
    ℵˢⁱ = sea_ice_concentration(sea_ice)
    liquidus = sea_ice.model.phase_transitions.liquidus

    arch = architecture(grid)
    launch!(arch, grid, :xy, _above_freezing_ocean_temperature!, Tᵒᶜ, grid, Sᵒᶜ, ℵˢⁱ, liquidus)
    fill_halo_regions!(Tᵒᶜ, ocean.model.clock, Oceananigans.fields(ocean.model))

    return nothing
end

@eval NumericalEarth.SeaIces function Oceananigans.initialize!(::ComponentExchanger, grid, sea_ice::Simulation{<:SeaIceModel})
    model = sea_ice.model
    ice_state = (model.ice_concentration, model.ice_thickness, model.velocities.u, model.velocities.v)
    $(Oceananigans.BoundaryConditions.fill_halo_regions!)(ice_state, model.clock, Oceananigans.fields(model))
    return nothing
end
