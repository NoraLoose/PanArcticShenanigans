# Pan-Arctic coupled ocean–sea ice simulation (test configuration).
# Settings are read from a TOML file: `julia +1.13 --project=. panarctic.jl [config.toml]`. See README.
# Figures and movies: scripts in plotting/ (one per figure).

include("setup.jl")
include("jra55_read_fix.jl")
# The atmospheric pressure on the nested ocean ([atmosphere] pressure, off by default; see config.toml). NumericalEarth
# applies it to a nested ocean by itself, so switching it off needs nested_pressure_off.jl
get(config["atmosphere"], "pressure", false) || include("nested_pressure_off.jl")
# The inverse-barometer sea level at the open sides follows from the dataset (NumericalEarth #676: GLORYS's η has none,
# so the model's own response to the pressure is added, zero when pressure = false); there is no switch for it
haskey(config["atmosphere"], "inverse_barometer") &&
    error("[atmosphere] inverse_barometer is gone: NumericalEarth adds the inverse barometer to GLORYS's sea level " *
          "whenever pressure = true (and it is zero when pressure = false). Remove the line from $config_file")

# The bottom jets of partial cells (Oceananigans issue #6532) are fixed in Oceananigans itself since #6538 (on its main,
# pinned in Project.toml); the run-time override of #6533 (partial_cell_fix.jl) is gone with it.
haskey(config["grid"], "partial_cell_fix") &&
    @warn "[grid] partial_cell_fix is ignored: the partial-cell fix is now in Oceananigans (#6538)"
include("transports.jl")
include("volume_control.jl")
include("monitor.jl")

# Keep the config and folders of this run with its output (replacing those of an earlier run of the same experiment);
# on a split grid, rank 0 does it
if rank == 0
    isfile(run_config_file) && samefile(config_file, run_config_file) || cp(config_file, run_config_file; force = true)
    isfile(run_paths_file) && samefile(paths_file, run_paths_file) || cp(paths_file, run_paths_file; force = true)
    cp(joinpath(@__DIR__, "sections.toml"), joinpath(output_dir, "sections.toml"); force = true)   # the transport sections
end
@info "Experiment \"$experiment\": output in $output_dir, config, folders and sections copied to $output_dir"

using Oceananigans.BoundaryConditions: ObliqueRadiation, TracerReservoir
using Oceananigans.ImmersedBoundaries: immersed_inactive_node, mask_immersed_field_xy!
using Oceananigans.Operators: Azᶜᶜᶜ
using Oceananigans.DistributedComputations: all_reduce   # sums over the ranks of a split grid (the value itself on one)
using Printf
using ClimaSeaIce: IncrementalRemapping, snow_slab_thermodynamics, PrescribedTemperature
using ClimaSeaIce.Rheologies: ElastoViscoPlasticRheology
using ClimaSeaIce.SeaIceDynamics: SplitExplicitSolver, SeaIceMomentumEquation
using ClimaSeaIce: ClimaSeaIce
Base.include(ClimaSeaIce.SeaIceDynamics, joinpath(@__DIR__, "distributed_sea_ice_substeps.jl"))   # EVP on a split grid
using NumericalEarth.SeaIces: sea_ice_dynamics
using NumericalEarth.Radiations: SeaIceAlbedo, SurfaceRadiationProperties
using NumericalEarth.EarthSystemModels: reference_density, heat_capacity
using NumericalEarth.EarthSystemModels.InterfaceComputations: LargeYeagerTransferCoefficients, atmosphere_sea_ice_stability_functions

# ## Ocean, nested in GLORYS
#
# nested_ocean_simulation (NumericalEarth.jl#676) reads GLORYS on strips along the open sides, the Atlantic
# (j = 1) and Pacific (j = Ny) edges, and starts the ocean from GLORYS on start_date. On the open sides:
# velocities: oblique radiation (Raymond & Kuo 1984), nudged toward GLORYS on inflow, on both the normal and
# the tangential component. Tracers: reservoirs (as in MOM6) that relax toward GLORYS over a length scale on
# inflow. Barotropic transport: Flather. Near the open sides, the bathymetry is blended toward GLORYS's
# seafloor, and T, S and the baroclinic velocities can relax toward GLORYS in a band (relaxation_hours).
# The net inflow through the two open sides together is pinned (volume_control.jl): by default it follows GLORYS's
# domain-mean η.
# The child grid is a copy of `grid` with Open sides and the blended bathymetry: use child.grid below.

bc = config["boundaries"]

# Vertical mixing ([ocean] vertical_mixing_closure): "CATKE" (the default) or "NEMO", the base scheme of NEMO's TKE closure (zdftke.F90;
# no Langmuir or TKE-penetration terms, which NEMO switches off under sea ice), as GLORYS12 runs it. The closure is in
# nemo_tke_vertical_diffusivity.jl, its parameter sets in nemo_tke_presets.jl. With "NEMO":
#   nemo_parameters = "reference"       "reference" (NEMO 3.6–4.x reference namelist) or "glorys12" (the defaults of the
#                                       NEMO 3.1 TKE code GLORYS12 runs: surface TKE 3.75 u★², surface mixing length
#                                       0.4 m, background viscosity and diffusivity 1e-4 and 1e-5 m²/s)
#   nemo_surface_tke                    surface TKE = this × u★² (rn_ebb; default: the preset's, 67.83 or 3.75)
#   nemo_convective_diffusivity = 100   tracer diffusivity (m²/s) where N² < 0 (rn_evd; 0 = off)
ocean_settings = get(config, "ocean", Dict{String, Any}())
sea_ice_settings = get(config, "sea_ice", Dict{String, Any}())
haskey(ocean_settings, "closure") &&
    error("[ocean] closure is now [ocean] vertical_mixing_closure (other closures, e.g. GM/Redi, may come later)")
closure_name = get(ocean_settings, "vertical_mixing_closure", "CATKE")
closure_name in ("CATKE", "NEMO") ||
    error("[ocean] vertical_mixing_closure must be \"CATKE\" or \"NEMO\", not \"$closure_name\"")
closure_name == "NEMO" && include("nemo_tke_presets.jl")   # on its own line: loads the closure into Oceananigans first
closure = if closure_name == "CATKE"
    CATKEVerticalDiffusivity()
else
    nemo_parameters = get(ocean_settings, "nemo_parameters", "reference")
    nemo_preset_surface_tke = get(nemo_tke_preset(nemo_parameters).tke_equation, :Cᵉᵇ, 67.83)   # also checks the name
    nemo_surface_tke = Float64(get(ocean_settings, "nemo_surface_tke", nemo_preset_surface_tke))
    nemo_convective_diffusivity = Float64(get(ocean_settings, "nemo_convective_diffusivity", 100.0))
    @info "Vertical mixing: NEMO's TKE scheme, $nemo_parameters parameters (surface TKE $nemo_surface_tke u★², " *
          "convective diffusivity $nemo_convective_diffusivity m²/s)"
    nemo_tke_closure(nemo_parameters; κᵉᵛᵈ = nemo_convective_diffusivity, Cᵉᵇ = nemo_surface_tke)
end
closure_name == "CATKE" && @info "Vertical mixing: CATKE"
# CATKE's convective flux Jᵇ in the halos of a split grid (also used on one GPU, so both read the same halos)
closure_name == "CATKE" && Base.include(Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities,
                                        joinpath(@__DIR__, "distributed_catke_convective_flux.jl"))
# The hydrostatic pressure's halos below the bottom and above the top in the halo columns of a split grid
# (z-star's pressure gradient reads them at the seams; also used on one GPU, where interior columns are unchanged)
Base.include(Oceananigans.Models.NonhydrostaticModels, joinpath(@__DIR__, "distributed_hydrostatic_pressure_halos.jl"))
# ... and its local halos filled again after the momentum buffer recompute (asynchronous split grids only)
Base.include(Oceananigans.Models.HydrostaticFreeSurfaceModels, joinpath(@__DIR__, "distributed_hydrostatic_pressure_buffer_halos.jl"))
# The velocity halos read by the implicit bottom drag filled before each implicit step (Oceananigans#6182)
include(joinpath(@__DIR__, "oceananigans_implicit_velocity_halos.jl"))

Δt = config["time"]["dt_minutes"] * minutes
time_discretization = AdaptiveVerticallyImplicitDiscretization(cfl=0.5)
net_inflow = net_inflow_setting(bc)
net_inflow_depth_exponent = get(bc, "net_inflow_depth_exponent", 0)
@info "Open boundaries: net inflow " * (net_inflow isa Ref ? "follows GLORYS's volume, pin ∝ H^$net_inflow_depth_exponent" :
                                        isnothing(net_inflow) ? "free (Flather only)" :
                                        "$(net_inflow / 1e6) Sv, pin ∝ H^$net_inflow_depth_exponent")

# The barotropic substeps (patch 336). SplitExplicitFreeSurface(grid; cfl, fixed_Δt) counts them from this rank's own
# smallest spacing (Oceananigans 0.118.3 does not reduce it over the ranks), so on a split grid the ranks could take
# different counts, averaging weights and extended x halos (Hx = substeps + 2). Here every rank takes the largest
# count, computed exactly as Oceananigans does (N = ceil(2Δt / Δt_barotropic), before the averaging weights are
# trimmed): on one GPU the free surface is the same as before. Not NumericalEarth's default_free_surface(::DistributedGrid):
# it reduces length(averaging_weights), the trimmed count (~0.7 N: 42 → 30), and rebuilding from that runs fewer
# substeps than one GPU (30 → 21; Oceananigans #4348).
barotropic_Δt = Oceananigans.Models.HydrostaticFreeSurfaceModels.SplitExplicitFreeSurfaces.FixedTimeStepSize(grid; cfl = 0.7).Δt_barotropic
local_barotropic_substeps = ceil(Int, 2 * Δt / barotropic_Δt)
barotropic_substeps = all_reduce(max, local_barotropic_substeps, arch)
@info "Barotropic substeps from the CFL: $(all_reduce(min, local_barotropic_substeps, arch)) to $barotropic_substeps over the " *
      "ranks (Δt_barotropic $(all_reduce(min, barotropic_Δt, arch)) to $(all_reduce(max, barotropic_Δt, arch)) s); every rank takes $barotropic_substeps"
# [parallel] barotropic_extended_halos (patch 338; default false since 339, on one GPU too so that 1- and 2-GPU runs
# use the same scheme): false gives Oceananigans' CompleteHaloFilling: no extended halos, the barotropic halos exchanged
# before every substep. With extended halos (LocalHaloFilling at our Open sides) each rank steps its 32-wide x halos
# itself between exchanges, with open-row boundary data that reaches only 7 columns past the seam (the band's halo): a
# 1-vs-2-GPU residual at the seam × open row (337: T 0.09 °C, η 0.7 cm on day 1). With false (338): ~5e-6 relative,
# and no measurable cost (1.25 s per step on 2 GPUs, 1.22 on one). true: Oceananigans' default, as before 338.
barotropic_extended_halos = get(get(config, "parallel", Dict{String, Any}()), "barotropic_extended_halos", false)
@info "Barotropic halos: " * (barotropic_extended_halos ? "extended (Oceananigans default)" : "not extended, exchanged every substep")
panarctic_free_surface = SplitExplicitFreeSurface(grid; substeps = barotropic_substeps, extend_halos = barotropic_extended_halos)

ocean = nested_ocean_simulation(grid, dataset;
                                dates = (start_date, end_date),
                                dir_kw...,
                                Δt,
                                open_sides = (:south, :north),
                                normal_velocity_scheme = ObliqueRadiation(inflow_timescale = bc["velocity_inflow_days"] * days),
                                tracer_scheme = TracerReservoir(inflow_length_scale = bc["tracer_inflow_km"] * kilometers),
                                relaxation_rate = bc["relaxation_hours"] > 0 ? 1 / (bc["relaxation_hours"] * hours) : nothing,
                                net_inflow, net_inflow_depth_exponent,
                                free_surface = panarctic_free_surface,
                                momentum_advection = WENOVectorInvariant(; order=5, time_discretization),
                                tracer_advection = WENO(; order=7, time_discretization, minimum_buffer_upwind_order=1),
                                closure)

child = ocean.model.child   # the regional ocean model; ocean.model also holds the GLORYS parent

# The free surface as built (patch 336): executed substeps (after trimming), halo strategy, the free-surface grid's halos,
# substeps between halo exchanges, and the barotropic kernels' range. Numbers as min to max over the ranks (rank 0 prints).
let fs = child.free_surface, fs_grid = child.free_surface.displacement.grid
    executed = length(fs.substepping.averaging_weights)
    Hx, Hy, _ = Oceananigans.Grids.halo_size(fs_grid)
    interval = Oceananigans.Models.HydrostaticFreeSurfaceModels.SplitExplicitFreeSurfaces.halo_exchange_interval(fs, fs_grid, executed)
    span(v) = "$(all_reduce(min, v, arch)) to $(all_reduce(max, v, arch))"
    @info "Free surface: $(typeof(fs).parameters[1]), $(summary(fs.substepping)); executed substeps $(span(executed)), " *
          "halos (x $(span(Hx)), y $(span(Hy))), exchange every $(span(interval)) substeps; rank 0 kernels $(fs.kernel_parameters)"
end
# [test] log_net_inflow = true: log the net-inflow pin's sums each time the boundary bands are sampled (net_inflow_log.jl,
# patch 334; the override stays in a session server: restart it afterwards)
get(get(config, "test", Dict{String, Any}()), "log_net_inflow", false) &&
    Base.include(NumericalEarth.NestedModels, joinpath(@__DIR__, "net_inflow_log.jl"))

# [test] ocean_only = true: run the ocean alone and stop (ocean_only_test.jl)
get(get(config, "test", Dict{String, Any}()), "ocean_only", false) && include("ocean_only_test.jl")

# ## Sea ice
#
# Ice enters and leaves through the open sides, with GLORYS thickness and concentration on inflow, and starts
# from GLORYS on start_date.
# EVP dynamics (default). Incremental remapping (Lipscomb & Hunke 2004) transports ice area and volume together, so
# the thickness h = volume / area stays bounded where the concentration is small; it needs forward-Euler steps
# (the NumericalEarth default) and an ice Courant number below one. WENO advected h and ℵ separately and inflated
# h to hundreds of metres in nearly ice-free cells (#29).
#
# [sea_ice] settings, each with NumericalEarth's or ClimaSeaIce's value as the default (GLORYS12's LIM2, ORCA-LIM, in
# brackets where it differs; GLORYS12's own values are not published, these are LIM2's reference values):
#   ice_salinity = 4                    salinity of sea ice, g/kg (6)
#   ice_ocean_drag_coefficient = 5.5e-3 ice–ocean drag (5e-3), against the top cell
#   ice_ocean_roughness = z₀            instead: C_w from the under-ice roughness z₀ (m) and the top cell (ice_ocean_drag.jl)
#   ice_compressive_strength = 27500    P*, N/m² (20 000)
#   minimum_plastic_stress = 2e-9       the EVP's minimum deformation rate Δ, s⁻¹ (LIM2's creep limit 1e-8)
#   evp_substeps = 150                  EVP substeps per time step
#   ice_conductivity = 2                W m⁻¹ K⁻¹ (2.034)
#   snow_conductivity = 0.31            W m⁻¹ K⁻¹ (0.22)
#   albedo = "constant"                 0.7, or "ccsm3": NumericalEarth's SeaIceAlbedo (Briegleb et al. 2004), lower for
#                                       melting ice and snow and for thin ice, closer to LIM2's state-dependent albedo
#   conduction_factor = "none"          conduction through the mean snow and ice thickness, or "lim2": LIM2's sub-grid
#                                       factor G(hₑ) (sea_ice_conduction_factor.jl) [LIM2 has it]
#   basal_stress = "lemieux"            NumericalEarth's default landfast basal stress (Lemieux et al. 2015: ice grounded
#                                       where thicker than H ℵ / 8 in water shallower than 30 m), or "none" [LIM2: none]
ice_salinity               = get(sea_ice_settings, "ice_salinity", 4)
include("ice_ocean_drag.jl")   # ice_ocean_drag_coefficient or ice_ocean_roughness (log law over the top cell, patch 321)
ice_ocean_drag_coefficient = ice_ocean_drag(config)
ice_compressive_strength   = get(sea_ice_settings, "ice_compressive_strength", 27500)
minimum_plastic_stress     = get(sea_ice_settings, "minimum_plastic_stress", 2e-9)
evp_substeps               = get(sea_ice_settings, "evp_substeps", 150)
ice_conductivity           = get(sea_ice_settings, "ice_conductivity", 2)
snow_conductivity          = get(sea_ice_settings, "snow_conductivity", nothing)   # nothing: NumericalEarth's snow (0.31)
albedo                     = get(sea_ice_settings, "albedo", "constant")
albedo in ("constant", "ccsm3") || error("[sea_ice] albedo must be \"constant\" or \"ccsm3\", not \"$albedo\"")
conduction_factor          = get(sea_ice_settings, "conduction_factor", "none")
conduction_factor in ("none", "lim2") ||
    error("[sea_ice] conduction_factor must be \"none\" or \"lim2\", not \"$conduction_factor\"")
basal_stress_setting       = get(sea_ice_settings, "basal_stress", "lemieux")
basal_stress_setting in ("lemieux", "none") ||
    error("[sea_ice] basal_stress must be \"lemieux\" or \"none\", not \"$basal_stress_setting\"")
basal_stress_kw = basal_stress_setting == "none" ? (; basal_stress = nothing) : (;)   # "lemieux": NumericalEarth's default

dynamics = sea_ice_dynamics(child.grid, ocean; sea_ice_ocean_drag_coefficient = ice_ocean_drag_coefficient,
                            rheology = ElastoViscoPlasticRheology(; ice_compressive_strength, minimum_plastic_stress),
                            solver = SplitExplicitSolver(child.grid; substeps = evp_substeps), basal_stress_kw...)
@info "Sea ice: basal (landfast) stress $(basal_stress_setting == "none" ? "off" : "on (Lemieux, NumericalEarth's default)")"

# The ice slides down the slope of the sea surface (−g∇η). [sea_ice] ocean_surface_tilt:
#   "total"    NumericalEarth's: the ocean's η, which with [atmosphere] pressure = true includes the inverse-barometer
#              response ηᴵᴮ = −(pₐ − ⟨pₐ⟩)/(ρ₀ g). The ice gets no atmospheric pressure gradient, so it feels +∇pₐ/ρ₀
#              (~2e-6 m/s² for 20 hPa over 1000 km, a few % of the wind's push), toward high pressure
#   "dynamic"  η − ηᴵᴮ: the slope that carries a pressure gradient in the water (the inverse barometer balances pₐ and
#              moves nothing). The same as "total" when pressure = false (ηᴵᴮ = 0)
ocean_surface_tilt = get(sea_ice_settings, "ocean_surface_tilt", "total")
ocean_surface_tilt in ("total", "dynamic") ||
    error("[sea_ice] ocean_surface_tilt must be \"total\" or \"dynamic\", not \"$ocean_surface_tilt\"")

# η and ηᴵᴮ enter as their data arrays: as Fields, η's location (Center, Center, Face) with its one level Nz + 1 has no
# index intersection with the two-dimensional result (MethodError in restrict_index_on_location, 16 Dec)
@inline dynamic_sea_level(i, j, k, grid, η, ηᴵᴮ) = @inbounds η[i, j, size(grid, 3) + 1] - ηᴵᴮ[i, j, 1]

if ocean_surface_tilt == "dynamic"
    inverse_barometers = [cb.parameters for cb in ocean.model.child_callbacks
                          if cb.parameters isa NumericalEarth.NestedModels.InverseBarometer]
    if isempty(inverse_barometers)
        @warn "[sea_ice] ocean_surface_tilt = \"dynamic\": the ocean has no inverse-barometer sea level; using η"
    else
        ηᴵᴮ = only(inverse_barometers).sea_level
        η_dynamic = Field(KernelFunctionOperation{Center, Center, Nothing}(dynamic_sea_level, child.grid,
                                                                           child.free_surface.displacement.data, ηᴵᴮ.data))
        # The same momentum equation with η − ηᴵᴮ as its surface height (recomputed by ClimaSeaIce every time step)
        dynamics = SeaIceMomentumEquation(dynamics.coriolis, dynamics.rheology, dynamics.auxiliaries, dynamics.solver,
                                          dynamics.free_drift, dynamics.external_momentum_stresses, dynamics.basal_stress,
                                          (; η = η_dynamic, η₀ = η_dynamic, g = dynamics.free_surface.g),
                                          dynamics.minimum_concentration, dynamics.minimum_mass)
    end
end
@info "Sea ice: ocean surface tilt from $(ocean_surface_tilt == "dynamic" ? "η − ηᴵᴮ" : "η")"

# NumericalEarth's default snow (sea_ice_simulation.jl), with another conductivity or LIM2's conduction factor
conduction_factor == "lim2" && include("sea_ice_conduction_factor.jl")
itd_shape = conduction_factor == "lim2" ? LIM2ConductionFactor() : nothing
snow_kw = isnothing(snow_conductivity) && isnothing(itd_shape) ? (;) :
    (; snow_thermodynamics = snow_slab_thermodynamics(child.grid; conductivity = Float64(something(snow_conductivity, 0.31)),
             itd_shape, top_heat_boundary_condition = PrescribedTemperature(Field{Center, Center, Nothing}(child.grid).data)))
conduction_kw = isnothing(itd_shape) ? (; conductivity = Float64(ice_conductivity)) :
    (; internal_heat_flux = ConductiveFlux(; conductivity = Float64(ice_conductivity), itd_shape))
conduction_factor == "lim2" && @info "Sea ice: LIM2's sub-grid conduction factor G(hₑ)"

@info "Sea ice: salinity $ice_salinity, ice–ocean drag $(ice_ocean_drag_description(config)), P* $ice_compressive_strength N/m², " *
      "minimum Δ $minimum_plastic_stress s⁻¹, EVP substeps $evp_substeps, conductivity $ice_conductivity W/m/K (ice), " *
      "$(something(snow_conductivity, 0.31)) W/m/K (snow), albedo $albedo"

sea_ice = nested_sea_ice_simulation(ocean, dataset; dates = (start_date, end_date), dir_kw...,
                                    advection = IncrementalRemapping(), timestepper = :ForwardEuler,
                                    ice_salinity, dynamics, conduction_kw..., snow_kw...)

# Lead closing and the ice–ocean heat flux, off by default:
#   [sea_ice] lead_closing = "climaseaice" ClimaSeaIce's rule, ∂t ℵ = (1 − ℵ)/h₀ ∂t 𝓋 on freezing with the cell's whole
#                                          volume tendency (default); "open_water": Hibler's, only the ice formed in
#                                          open water (frazil) closes leads, ∂t ℵ = (1 − ℵ) f(0)/h₀
#                                          (sea_ice_open_water_leads.jl)
#   [sea_ice] lead_closing_thickness       m: h₀, the thickness of new ice in that rule. Default: ClimaSeaIce's
#                                          consolidation thickness, 0.05 m, with "climaseaice" (sea_ice_lim2.jl when
#                                          set); 0.5 m (Hibler) with "open_water". LIM2: hiccrit 0.3 m (NEMO reference,
#                                          IPSL ORCA2); ORCA-LIM 1.0 m
#   [sea_ice] ice_ocean_heat_flux = "lim2" LIM2's bulk ice–ocean heat flux ρ c_p 0.006 u★ (T − T_f), u★ from the ice–ocean
#                                          slip, instead of NumericalEarth's three-equation flux ("three_equation")
lead_closing           = get(sea_ice_settings, "lead_closing", "climaseaice")
lead_closing in ("climaseaice", "open_water") ||
    error("[sea_ice] lead_closing must be \"climaseaice\" or \"open_water\", not \"$lead_closing\"")
lead_closing_thickness = get(sea_ice_settings, "lead_closing_thickness", nothing)
ice_ocean_heat_flux    = get(sea_ice_settings, "ice_ocean_heat_flux", "three_equation")
ice_ocean_heat_flux in ("three_equation", "lim2") ||
    error("[sea_ice] ice_ocean_heat_flux must be \"three_equation\" or \"lim2\", not \"$ice_ocean_heat_flux\"")
((lead_closing == "climaseaice" && !isnothing(lead_closing_thickness)) || ice_ocean_heat_flux == "lim2") &&
    include("sea_ice_lim2.jl")
lead_closing == "open_water" && include("sea_ice_open_water_leads.jl")

if lead_closing == "open_water"
    h₀ = Float64(something(lead_closing_thickness, 0.5))
    frazil_heat = Field{Center, Center, Nothing}(child.grid)   # filled from the interface (add_frazil_copy!, below)
    sea_ice = with_open_water_lead_closing(sea_ice, h₀, frazil_heat)
    @info "Lead closing: Hibler's, by open-water (frazil) growth only, new ice $h₀ m thick"
elseif !isnothing(lead_closing_thickness)
    sea_ice = with_lead_closing_thickness(sea_ice, lead_closing_thickness)
    @info "Lead closing: ClimaSeaIce's rule with new ice $(lead_closing_thickness) m thick (consolidation thickness unchanged)"
end

# nested_sea_ice_simulation sets the GLORYS NaN (land, open water) to zero. Also make the concentration lie in
# [0, 1], and thickness and concentration either both zero or both positive.
h = Array(interior(sea_ice.model.ice_thickness))
ℵ = Array(interior(sea_ice.model.ice_concentration))
@info @sprintf("GLORYS ice: max h %.2f m, max ℵ %.3f", maximum(h), maximum(ℵ))
clamp!(ℵ, 0, 1)
h .= max.(h, 0)
no_ice = (h .== 0) .| (ℵ .== 0)
h[no_ice] .= 0
ℵ[no_ice] .= 0
set!(sea_ice.model, h = h, ℵ = ℵ)

# GLORYS's ice also lands on cells that are land on the model's grid (the inpainted fill, coasts that differ). ClimaSeaIce
# zeroes it in its first update_state!, during the first step, so it left the ice budget as a one-off residual. Remove
# it here with the same masking, and say how much there was (patch 271; on a split grid each rank masks its own cells
# and the volumes are summed over the ranks, patch 316).
panarctic_cpu_ice_grid = on_architecture(CPU(), sea_ice.model.grid)
panarctic_ice_cell_area = [Azᶜᶜᶜ(i, j, Nz, panarctic_cpu_ice_grid) for i in 1:Nx, j in 1:Ny]
panarctic_initial_ice_volume() =
    all_reduce(+, sum(Array(interior(sea_ice.model.ice_thickness, :, :, 1)) .*
                      Array(interior(sea_ice.model.ice_concentration, :, :, 1)) .* panarctic_ice_cell_area), arch)
panarctic_ice_volume_with_land = panarctic_initial_ice_volume()
for ice_field in (sea_ice.model.ice_thickness, sea_ice.model.ice_concentration, sea_ice.model.snow_thickness)
    mask_immersed_field_xy!(ice_field, k = Nz)
end
@info @sprintf("Initial sea ice: %.1f km³; %.2f km³ of it on land cells, removed", panarctic_initial_ice_volume() / 1e9,
               (panarctic_ice_volume_with_land - panarctic_initial_ice_volume()) / 1e9)

# [test] initial_temperature_perturbation = A (°C, patch 339): add a fixed pseudo-random pattern of amplitude A to the
# initial temperature on wet cells, for a noise-floor twin (plan step 4). The pattern depends only on the whole grid's
# (i, j, k), so it is the same on any split. Before the stability check and the coupled model.
temperature_perturbation = get(get(config, "test", Dict{String, Any}()), "initial_temperature_perturbation", 0.0)
if temperature_perturbation != 0
    perturbation_grid = on_architecture(CPU(), child.grid)
    perturbation = [immersed_inactive_node(i, j, k, perturbation_grid, Center(), Center(), Center()) ? 0.0 :
                    temperature_perturbation * (2 * mod(sin(12.9898 * (i₀ + i) + 78.233 * (j₀ + j) + 37.719 * k) * 43758.5453, 1) - 1)
                    for i in 1:Nx, j in 1:Ny, k in 1:Nz]
    perturbation_device = similar(interior(child.tracers.T))
    copyto!(perturbation_device, perturbation)
    interior(child.tracers.T) .+= perturbation_device
    Oceananigans.BoundaryConditions.fill_halo_regions!(child.tracers.T)
    @info @sprintf("Initial temperature perturbed: ±%.1e °C (fixed pattern on wet cells; [test] initial_temperature_perturbation)",
                   temperature_perturbation)
end

# Warn about unstable stratification (N² < -1e-6 s⁻² between wet cells) in the initial state.

cpu_grid = on_architecture(CPU(), child.grid)
wet = [!immersed_inactive_node(i, j, k, cpu_grid, Center(), Center(), Center()) for i in 1:Nx, j in 1:Ny, k in 1:Nz]
b = Field(Oceananigans.Models.buoyancy_operation(child))
compute!(b)
N² = Array(interior(compute!(Field(∂z(b)))))
unstable = [(i, j, k) for i in 1:Nx, j in 1:Ny, k in 2:Nz if wet[i, j, k-1] && wet[i, j, k] && N²[i, j, k] < -1e-6]

if isempty(unstable)
    @info "Initial state is gravitationally stable (no N² < -1e-6 s⁻² between wet cells)"
else
    @warn "$(length(unstable)) faces with N² < -1e-6 s⁻² in the initial state$(arch isa Distributed ? " (this rank's piece)" : ""); " *
          "the five most unstable (i, j, k of the whole grid):"
    for (i, j, k) in first(sort(unstable, by = c -> N²[c...]), 5)
        @warn @sprintf("   (%d, %d, %d)   N² = %.2e s⁻²", i₀ + i, j₀ + j, k, N²[i, j, k])
    end
end

# ## Atmosphere and coupled model

# The atmosphere ([atmosphere] forcing, config.jl), for the run's own dates, so the winds match the GLORYS initial and
# boundary data. Its time, like the model's, counts from start_date; one extra day at the end covers the last time step.

jra55 = (; dataset = MultiYearJRA55(), start_date, end_date = end_date + Day(1))   # atmosphere_forcing == "jra55"

atmosphere    = JRA55PrescribedAtmosphere(arch; jra55..., dir_kw...)

# [atmosphere] wind_dir (config.jl): the 10 m winds from JRA55-do files with ERA5's winds in them
# (forcing/era5_winds_as_jra55.jl), everything else from JRA55-do. The same reader and time series settings as
# JRA55PrescribedAtmosphere; checked first, so a missing file is never downloaded from JRA55-do into wind_dir.
wind_dir = atmosphere_wind_dir()
if !isempty(wind_dir)
    wind_metadata(name) = NumericalEarth.DataWrangling.Metadata(name; jra55..., dir = wind_dir, region = nothing)
    wind_paths(name) = (p = NumericalEarth.DataWrangling.metadata_path(wind_metadata(name)); p isa AbstractString ? [p] : unique(p))
    for name in (:eastward_velocity, :northward_velocity), path in wind_paths(name)
        isfile(path) || error("[atmosphere] wind_dir: no $path; write it with forcing/era5_winds_as_jra55.jl $config_file")
        NumericalEarth.DataWrangling.NCDatasets.Dataset(path) do ds
            get(ds.attrib, "panarctic_winds", "") == "ERA5" ||
                error("[atmosphere] wind_dir: $path was not written by forcing/era5_winds_as_jra55.jl")
            from, to = DateTime(ds.attrib["panarctic_winds_from"]), DateTime(ds.attrib["panarctic_winds_to"])
            year = parse(Int, split(basename(path), "_gr_")[2][1:4])   # e.g. uas_…_gr_200501010000-200512312100.nc
            run_from = max(start_date, DateTime(year, 1, 1))
            run_to   = min(end_date + Day(1), DateTime(year, 12, 31, 21))
            (from <= run_from && run_to <= to) ||
                error("[atmosphere] wind_dir: $path has ERA5 winds from $from to $to, the run needs $run_from to $run_to; rerun forcing/era5_winds_as_jra55.jl $config_file")
        end
    end
    wind_kw = (; time_indexing = Oceananigans.OutputReaders.Cyclical(), time_indices_in_memory = 10)   # as JRA55PrescribedAtmosphere
    atmosphere.velocities = (; u = FieldTimeSeries(wind_metadata(:eastward_velocity), arch; wind_kw...),
                               v = FieldTimeSeries(wind_metadata(:northward_velocity), arch; wind_kw...))
    Oceananigans.TimeSteppers.update_state!(atmosphere)
    @info "Atmosphere: 10 m winds from $wind_dir (ERA5 north of 43°N), the rest from JRA55-do"
else
    @info "Atmosphere: JRA55-do, its own winds"
end
# The CCSM3 albedo needs the exposed surface temperature: the snow's top surface (also the ice's where there is no snow).
# With snow, the ice's top_surface_temperature is the snow–ice interface (as in NumericalEarth's one_degree_simulation).
exposed_surface_temperature = isnothing(sea_ice.model.snow_thermodynamics) ?
    sea_ice.model.ice_thermodynamics.top_surface_temperature : sea_ice.model.snow_thermodynamics.top_surface_temperature
radiation_kw  = albedo == "constant" ? (;) :
    (; sea_ice_surface = SurfaceRadiationProperties(SeaIceAlbedo(sea_ice.model.ice_thickness, sea_ice.model.snow_thickness,
                                                                 exposed_surface_temperature), 1.0))
radiation     = JRA55PrescribedRadiation(arch; jra55..., dir_kw..., radiation_kw...)
# Halos filled after the start-up changes to the ocean temperature and before the first fluxes (NumericalEarth#792)
include(joinpath(@__DIR__, "numericalearth_startup_halos.jl"))
# River and iceberg mouths spread over every rank's cells within their footprint, as on one GPU (NumericalEarth)
Base.include(NumericalEarth.Lands, joinpath(@__DIR__, "distributed_river_routing.jl"))
# [test] land = false: no land, so no river or iceberg runoff (to test the split grid without the river routing)
land          = get(get(config, "test", Dict{String, Any}()), "land", true) ?
                JRA55PrescribedLand(child.grid; jra55..., dir_kw...) : nothing

# Turbulent air–sea and air–ice fluxes. The defaults are NumericalEarth's: Monin–Obukhov similarity, over open water with
# a constant Charnock parameter of 0.02 (15–30 % more wind stress than CORE above 4 m/s) and over sea ice with the same
# roughness, so the drag grows with the wind. "core" uses the NCAR/CORE bulk formulae of Large & Yeager (2004, 2009)
# instead, as NEMO's CORE bulk in GLORYS12 and the OMIP-2 protocol (JRA55-do):
#   [ocean]   air_sea_fluxes = "core"         over open water: neutral drag 2.7/U + 0.142 + 0.0764 U (×1e-3, capped above
#                                             33 m/s), L&Y's Stanton and Dalton numbers, stability corrections, 5 iterations
#   [sea_ice] air_ice_fluxes = "core"         over sea ice: constant transfer coefficients for momentum, heat and vapour,
#   [sea_ice] air_ice_transfer_coefficient    1.63e-3 by default (CORE/CICE; NEMO 3.6's sbcblk_core has 1.4e-3, as LIM2)
# Heat and vapour coefficients change too, not only the drag.
#   [sea_ice] air_ice_momentum_transfer_coefficient   optional: the momentum (drag) coefficient alone, for sensitivity
#                                             tests of the wind stress on the ice; default air_ice_transfer_coefficient
#   [sea_ice] air_ice_fluxes = "roughness"    over sea ice: similarity theory with NumericalEarth's sea-ice stability
#   [sea_ice] air_ice_roughness               functions (SHEBA stable, Paulson unstable) and a fixed momentum roughness
#                                             length, 5e-4 m by default (CICE's iceruf): the drag is CORE's 1.63e-3 in
#                                             neutral air at 10 m and falls in stable air (cold ice under warmer air,
#                                             autumn and winter). The default "similarity" uses the ocean's Charnock
#                                             roughness over the ice too. Heat and vapour: the default scalar roughness.
air_sea_fluxes = get(ocean_settings, "air_sea_fluxes", "similarity")
air_ice_fluxes = get(sea_ice_settings, "air_ice_fluxes", "similarity")
air_sea_fluxes in ("similarity", "core") || error("[ocean] air_sea_fluxes must be \"similarity\" or \"core\", not \"$air_sea_fluxes\"")
air_ice_fluxes in ("similarity", "core", "roughness") ||
    error("[sea_ice] air_ice_fluxes must be \"similarity\", \"core\" or \"roughness\", not \"$air_ice_fluxes\"")
air_ice_transfer_coefficient = Float64(get(sea_ice_settings, "air_ice_transfer_coefficient", 1.63e-3))
air_ice_momentum_coefficient = Float64(get(sea_ice_settings, "air_ice_momentum_transfer_coefficient", air_ice_transfer_coefficient))
air_ice_roughness = Float64(get(sea_ice_settings, "air_ice_roughness", 5e-4))

interface_kw = (;)   # the flux formulations for EarthSystemModel; empty: NumericalEarth's defaults
ice_ocean_heat_flux == "lim2" && (interface_kw = merge(interface_kw, (; sea_ice_ocean_heat_flux = lim2_heat_flux(sea_ice, child))))
if air_sea_fluxes == "core"
    core_ocean_fluxes = CoefficientBasedFluxes(eltype(child.grid);
                                               transfer_coefficients = LargeYeagerTransferCoefficients(eltype(child.grid)),
                                               solver_stop_criteria = FixedIterations(5))
    interface_kw = merge(interface_kw, (; atmosphere_ocean_fluxes = core_ocean_fluxes))
end
if air_ice_fluxes == "core"
    core_ice_fluxes = CoefficientBasedFluxes(eltype(child.grid);
                                             transfer_coefficients = (air_ice_momentum_coefficient,     # momentum
                                                                      air_ice_transfer_coefficient,     # heat
                                                                      air_ice_transfer_coefficient))    # vapour
    interface_kw = merge(interface_kw, (; atmosphere_sea_ice_fluxes = core_ice_fluxes))
end
if air_ice_fluxes == "roughness"
    ice_flux_FT = eltype(child.grid)
    roughness_ice_fluxes = SimilarityTheoryFluxes(ice_flux_FT; stability_functions = atmosphere_sea_ice_stability_functions(ice_flux_FT),
                                                  momentum_roughness_length = air_ice_roughness)
    interface_kw = merge(interface_kw, (; atmosphere_sea_ice_fluxes = roughness_ice_fluxes))
end
@info "Air–sea fluxes: $air_sea_fluxes; air–ice fluxes: $air_ice_fluxes" *
      (air_ice_fluxes == "core" ? " (transfer coefficients: momentum $air_ice_momentum_coefficient, " *
                                  "heat and vapour $air_ice_transfer_coefficient)" :
       air_ice_fluxes == "roughness" ? " (momentum roughness length $air_ice_roughness m, sea-ice stability functions)" : "")

coupled_model = EarthSystemModel(; ocean, sea_ice, land, atmosphere, radiation, interface_kw...)

# ## Simulation

simulation = Simulation(coupled_model; Δt, stop_time)

lead_closing == "open_water" && add_frazil_copy!(simulation, coupled_model, frazil_heat)

wall_time = Ref(time_ns())

function progress(sim)
    T = child.tracers.T
    S = child.tracers.S
    u, v, w = child.velocities
    h = sea_ice.model.ice_thickness
    msg = @sprintf("time: %s, iter: %d, extrema(T, S): (%.1f, %.1f) °C (%.1f, %.1f) psu, extrema(u) (%.2e, %.2e, %.2e) max(h): %.2f m, wall: %s",
                   prettytime(sim), iteration(sim),
                   extrema(T)..., extrema(S)..., maximum(abs, u), maximum(abs, v), maximum(abs, w), maximum(h),
                   prettytime(1e-9 * (time_ns() - wall_time[])))
    @info msg
    wall_time[] = time_ns()
    return nothing
end

add_callback!(simulation, progress, TimeInterval(1hours))

function ice_progress(sim)
    uᵢ, vᵢ = sim.model.sea_ice.model.velocities
    @info @sprintf("    ice: max |u| = %.2f m/s, max |v| = %.2f m/s", maximum(abs, uᵢ), maximum(abs, vᵢ))
    return nothing
end
add_callback!(simulation, ice_progress, TimeInterval(1hours))

# GLORYS's free surface over the whole domain (2D, small), for the volume control and the monitor; the run itself
# holds GLORYS only on strips along the open sides
monitor_hours = get(config["output"], "monitor_hours", 0)
# The monitor and the online transports need the whole grid on one rank (global indices and sums): off when it is split
if arch isa Distributed && monitor_hours > 0
    @warn "[output] monitor_hours: the monitor does not run on a split grid yet; it is off for this run"
    monitor_hours = 0
end
monitor_hours > 0 && (parent_η = parent_free_surface(grid, dataset, (start_date, end_date + Day(1)); dir_kw...))

# The net inflow follows GLORYS's domain-mean η: set before every time step (volume_control.jl)
if net_inflow isa Ref
    add_glorys_volume_target!(simulation, net_inflow, child, dataset, (start_date, end_date + Day(1)),
                              bc["volume_relaxation_days"] * days; tendency = get(bc, "follow_glorys_tendency", false), dir_kw...)
end

# Transports through the open sides, mean η against GLORYS's, the volume budget and the fastest point (monitor.jl)
monitor_hours > 0 && add_monitor!(simulation, child, output_dir, parent_η; schedule = TimeInterval(monitor_hours * hours))

# ## Output: time averages and checkpoints
#
# Averages over `average_hours` (daily by default) of the 3D ocean state, the free surface and the sea ice,
# in single precision. Checkpoints of the full model state every `checkpoint_days`, for restarts.

output  = config["output"]
restart = output["restart"]

(; u, v) = child.velocities
η = child.free_surface.displacement
ocean_outputs   = (; T = child.tracers.T, S = child.tracers.S, u, v, η)
sea_ice_outputs = (; h = sea_ice.model.ice_thickness, ℵ = sea_ice.model.ice_concentration,
                     uᵢ = sea_ice.model.velocities.u, vᵢ = sea_ice.model.velocities.v)

# [output] sea_ice_growth_fields = true (patch 344): the terms of the ice's thermodynamic growth, averaged like the rest
# of arctic_sea_ice.jld2, for the growth question (G) — where the volume is made or melted, and with what heat:
#   growth     ρᵢ⁻¹ × ClimaSeaIce's mass_fluxes.thermodynamics.ice: volume made (+) or melted (−) per area, m/s (the
#              sea_ice_volume_budget.csv "thermodynamics" column, cell by cell)
#   Q_top      the heat flux at the ice's top surface (ClimaSeaIce external_heat_fluxes.top), W/m²
#   Q_bottom   the heat flux at the ice's base, from the ocean (external_heat_fluxes.bottom: interface + frazil), W/m²
#   Q_frazil   the frazil (open-water freezing) heat flux at the ocean's surface (NumericalEarth frazil_heat_flux), W/m²
#   Q_interface the ice–ocean interface heat flux under the ice (three-equation or LIM2's bulk), W/m²
# Signs as the libraries define them; the analysis reads them against the growth (frazil part ≈ Q_frazil / (ρᵢ L)).
if get(output, "sea_ice_growth_fields", false)
    sea_ice_outputs = merge(sea_ice_outputs,   # ρᵢ is a Field in ClimaSeaIce 0.7.4: the quotient is computed on output
                            (; growth      = sea_ice.model.mass_fluxes.thermodynamics.ice / sea_ice.model.sea_ice_density,
                               Q_top       = sea_ice.model.external_heat_fluxes.top,
                               Q_bottom    = sea_ice.model.external_heat_fluxes.bottom,
                               Q_frazil    = NumericalEarth.Diagnostics.frazil_heat_flux(coupled_model),
                               Q_interface = coupled_model.interfaces.sea_ice_ocean_interface.fluxes.interface_heat))
    @info "Sea-ice output: growth terms too (growth, Q_top, Q_bottom, Q_frazil, Q_interface; [output] sea_ice_growth_fields)"
end

# Attached to the coupled simulation, whose run loop accumulates the averages every time step.
# On a restart, append to the existing files instead of overwriting them.
simulation.output_writers[:ocean] = JLD2Writer(child, ocean_outputs;
                                         filename = ocean_output_file,
                                         schedule = AveragedTimeInterval(output["average_hours"] * hours),
                                         overwrite_files = !restart)

simulation.output_writers[:sea_ice] = JLD2Writer(sea_ice.model, sea_ice_outputs;
                                                 filename = sea_ice_output_file,
                                                 schedule = AveragedTimeInterval(output["average_hours"] * hours),
                                                 overwrite_files = !restart)

# The free surface alone, averaged over `free_surface_hours` (e.g. hourly, for tide gauges: storm surges last hours to
# days, which daily means smooth out). One 2D field, so cheap: ~0.8 MB per output at 15 km. Off (0) by default.
free_surface_hours = get(output, "free_surface_hours", 0)
if free_surface_hours > 0
    simulation.output_writers[:free_surface] = JLD2Writer(child, (; η);
                                                          filename = free_surface_output_file,
                                                          schedule = AveragedTimeInterval(free_surface_hours * hours),
                                                          overwrite_files = !restart)
end

# Transports through the sections in [transports] and the open boundaries (transports.jl): computed every time step and
# averaged over the same interval, so they include the covariance of velocity and tracers within each average, which
# transports computed offline from the averaged fields (analysis/transports.jl) miss.
online_transports = get(transport_settings(config), "online", false)
if online_transports && arch isa Distributed
    @warn "[transports] online: the online transports do not run on a split grid yet; they are off for this run"
    online_transports = false
end
if online_transports
    # On the child's grid, which the model runs on (Open sides, bathymetry blended toward GLORYS near them)
    sections = vcat(gateway_sections(child.grid, config), boundary_sections(child.grid))
    ρ₀, cₚ = reference_density(ocean), heat_capacity(ocean)
    transports = section_transports(child.grid, u, v, child.tracers.T, child.tracers.S, sections;
                                    reference_values(config)..., reference_density = ρ₀, heat_capacity = cₚ)

    simulation.output_writers[:transports] = JLD2Writer(child, transports;
                                                        filename = transport_output_file,
                                                        schedule = AveragedTimeInterval(output["average_hours"] * hours),
                                                        init = (file, model) -> save_transport_metadata!(file, config, sections;
                                                                   reference_density = ρ₀, heat_capacity = cₚ),
                                                        overwrite_files = !restart)
end

simulation.output_writers[:checkpointer] = Checkpointer(coupled_model;
                                                        schedule = TimeInterval(output["checkpoint_days"] * days),
                                                        dir = output_dir,
                                                        prefix = checkpoint_prefix)

# Continue from the latest checkpoint: it replaces the initial conditions and sets all clocks.
# @allowscalar: Oceananigans restores the open-boundary radiation buffers with an element-wise copy into
# GPU arrays (small boundary rows, so this is cheap).
restart && CUDA.@allowscalar set!(simulation; checkpoint = :latest)

# The sea-ice volume budget ([output] sea_ice_budget = true, sea_ice_budget.jl): a conservation check, written daily to
# sea_ice_volume_budget.csv. Started here, after a restart has set the state. On a split grid its sums go through an
# all_reduce every step and rank 0 writes the file (patch 316).
if get(output, "sea_ice_budget", false)
    include("sea_ice_budget.jl")
    add_sea_ice_budget!(simulation, sea_ice, output_dir; restart)
end

# The sea ice's energy budget, every time step ([output] sea_ice_energetics = true, sea_ice_energetics_online.jl):
# each force's work on the ice as the model computes it, averaged like the other output, to
# arctic_sea_ice_energetics.jld2 (analysis/sea_ice_energetics_online.jl). A diagnostic: the run itself is unchanged.
if get(output, "sea_ice_energetics", false)
    include("sea_ice_energetics_online.jl")
    add_sea_ice_energetics!(simulation, sea_ice, child, sea_ice_energetics_output_file;
                            average_hours = output["average_hours"], restart)
end

# [test] halo_steps = N: save every field, halos included, after the first N steps and stop (halos_test.jl)
haskey(get(config, "test", Dict{String, Any}()), "halo_steps") && include("halos_test.jl")

run!(simulation)
