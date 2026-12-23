# The inverse-barometer sea level's halos on a split grid (patch 337), for NumericalEarth's nested ocean (pin 1017a62,
# `ocean_inverse_barometer.jl`). Included into NumericalEarth.NestedModels (setup.jl); to go upstream with the
# inverse barometer itself.
#
# The Flather exterior sea level of an open side is GLORYS's plus ηᴵᴮ = (⟨pᵃ/ρ₀⟩ − pᵃ/ρ₀) / g, read at the boundary row
# with the along-boundary index clamped to `along`. On a rank seam `along` reaches the band's whole halo (−6 … N + 7),
# and the barotropic substeps (LocalHaloFilling over the Connected x halos) read ηᴵᴮ there. But ηᴵᴮ is copied from the
# pressure potential, whose halos are only interpolated one cell deep (interface kernel 0:N+1): beyond it the potential
# is 0 and ηᴵᴮ = ⟨pᵃ/ρ₀⟩/g ≈ +10 m. Flather then pushes water in through the open-row halo columns at the seam: on
# 22 Dec the 2-GPU runs gained 11 cm/day with pressure on and were healthy with pressure off (336); one GPU has no seam,
# `along` = 1 … N, and is unchanged. Fix: fill ηᴵᴮ's halos (seam exchange from the neighbour's interior) once computed.

function update_inverse_barometer!(model, ib::InverseBarometer)
    ηᴵᴮ = parent(ib.sea_level)
    ηᴵᴮ .= parent(ib.potential)

    Σ = mapreduce(*, +, interior(ib.sea_level), interior(ib.wet_surface_area))
    mean_potential = all_reduce(+, Σ, architecture(model.grid)) / ib.total_wet_surface_area

    ηᴵᴮ .= (mean_potential .- ηᴵᴮ) ./ ib.gravitational_acceleration
    Oceananigans.BoundaryConditions.fill_halo_regions!(ib.sea_level)   # patch 337: the seam halos from the neighbour

    model.clock.iteration == 0 && add_initial_inverse_barometer!(model, ib)

    return nothing
end
