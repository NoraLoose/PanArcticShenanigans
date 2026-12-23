# LIM2's sub-grid conduction factor ([sea_ice] conduction_factor = "lim2")
#
# Fichefet and Morales Maqueda (1997, JGR 102, 12 609, eqs. 1–3 and appendix): within a cell the snow and ice are
# taken as uniformly distributed between zero and twice their mean, so the mean conductive flux exceeds the flux
# through the mean thickness by
#
#     G = 1 + ½ ln(2hₑ / (e ε)),   G = 1 for hₑ < e ε / 2,   ε = 0.1 m,
#
# with the effective thickness hₑ = kₛ kᵢ / (kₛ + kᵢ) (hₛ / kₛ + hᵢ / kᵢ). G multiplies the conduction through snow and
# ice together. Snow-free ice gets G > 1 above about 1 m; 3 m of ice under 0.3 m of snow gets 1.8, the value of
# ClimaSeaIce's UniformThicknessDistribution (constant at every thickness). Without it LIM2 loses ~30 % of its Arctic
# ice volume and ~1 m of thickness at the maximum (their experiment E4).
#
# How: both ConductiveFluxes (ice and snow) carry a LIM2ConductionFactor as their `itd_shape`. Each layer alone keeps
# factor 1 (so the snow–ice interface temperature, a ratio of the two resistances, is unchanged), and the resistance of
# the snow + ice column, R = hₛ/kₛ + hᵢ/kᵢ, is divided by G. That R is what ClimaSeaIce's growth and melt and
# NumericalEarth's surface temperature (SkinTemperature) use. Needs the snow layer (always there in our runs).
# Not included: NumericalEarth's ThreeEquationHeatFlux uses the ice alone (effective_conductivity: factor 1), as now.
# Upstream: a ClimaSeaIce itd_shape (its itd_factor sees one layer's thickness only, so this needs both).

using ClimaSeaIce: ClimaSeaIce
using ClimaSeaIce.SeaIceThermodynamics: ConductiveFlux, IceSnowConductiveFlux

struct LIM2ConductionFactor{FT}
    ε :: FT   # m: below hₑ = e ε / 2, G = 1
end

# FT::DataType: an untyped positional argument would replace the default constructor LIM2ConductionFactor(ε), and the
# call below would recurse forever
LIM2ConductionFactor(FT::DataType = Float64; ε = 0.1) = LIM2ConductionFactor(convert(FT, ε))

const LIM2ConductiveFlux = ConductiveFlux{<:Any, <:LIM2ConductionFactor}

@inline ClimaSeaIce.SeaIceThermodynamics.itd_factor(::LIM2ConductionFactor, h) = one(h)

@inline function lim2_conduction_factor(flux::IceSnowConductiveFlux, hi, hs)
    kᵢ = flux.ice.conductivity
    kₛ = flux.snow.conductivity
    ε  = flux.ice.itd_shape.ε
    hₑ = kₛ * kᵢ / (kₛ + kᵢ) * (hs / kₛ + hi / kᵢ)
    return 1 + log(max(2hₑ / (ℯ * ε), 1)) / 2
end

@inline ClimaSeaIce.SeaIceThermodynamics.thermal_resistance(flux::IceSnowConductiveFlux{<:LIM2ConductiveFlux, <:LIM2ConductiveFlux}, hi, hs) =
    (hs / flux.snow.conductivity + hi / flux.ice.conductivity) / lim2_conduction_factor(flux, hi, hs)
