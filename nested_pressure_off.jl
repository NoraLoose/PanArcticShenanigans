# [atmosphere] pressure = false: no air pressure on the nested ocean. NumericalEarth's coupled model hands the
# atmosphere's sea-level pressure to the ocean through `forcing_barotropic_potential`, and since NumericalEarth 7e86edc
# (#676) a nested ocean forwards it to its child, whose ocean_simulation always has a BarotropicPotentialForcing. So the
# pressure acts unless this method returns `nothing`, which leaves the child's potential at zero. Julia warns that the
# method is overwritten; that is expected.

NumericalEarth.Oceans.forcing_barotropic_potential(model::NumericalEarth.NestedModels.NestedModel) = nothing
