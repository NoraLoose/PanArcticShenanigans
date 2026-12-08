# [atmosphere] pressure = false: no air pressure on the nested ocean. Since NumericalEarth 7e86edc (18 Nov 2026) the
# coupled model forwards the atmosphere's pressure potential to a nested ocean's child (nested_component.jl), and the
# child's ocean_simulation always has a BarotropicPotentialForcing, so without this file the pressure acts whatever the
# setting. Returning `nothing` for the nested model leaves the child's potential at zero, as before 7e86edc.

NumericalEarth.Oceans.forcing_barotropic_potential(model::NumericalEarth.NestedModels.NestedModel) = nothing
