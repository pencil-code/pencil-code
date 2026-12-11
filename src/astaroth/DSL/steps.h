#include "../shock/kernels.ac"
#include "../density/mass_conservation.h"
#include "../selfgravity.h"
#include "../magnetic/before_boundary.h"
#include "../alphadisk/after_timestep.h"
#include "../gravitational_waves.h"
#include "../hydro/hydro_after_boundary_conservative.h"
#include "../hydro/hydro_after_boundary_gr.h"
#include "../z4c.h"
#include "../viscosity.h"
#include "../ioncalc.h"
#include "../newton_cooling.h"
#include "../polymer.h"
#include "../sld"
#include "../entropy/after_boundary.h"
#include "../implicit_diffusion.h"



input real AC_dt
input int AC_timestep_number
input PC_SUB_STEP_NUMBER AC_step_num
input bool AC_lrmv
input real AC_t
input bool AC_lsubstepping_in_time


ComputeSteps AC_rhs(boundconds)
{
	shock_1_divu(AC_step_num)
	shock_2_max(AC_step_num)
	shock_3_smooth(AC_step_num)
        twopass_solve_intermediate(AC_step_num,AC_dt,AC_t,AC_lrmv)
        twopass_solve_final(AC_step_num,AC_t,AC_dt)
}

ComputeSteps AC_GW_rhs(boundconds)
{
	GW_rhs(AC_t,AC_dt)
}

ComputeSteps AC_calculate_timestep(boundconds)
{
	shock_1_divu(AC_step_num)
	shock_2_max(AC_step_num)
	shock_3_smooth(AC_step_num)
	twopass_solve_intermediate(PC_SUB_STEP_NUMBER(AC_num_substeps__mod__cdata-1),AC_dt,AC_t,AC_lrmv)
}

ComputeSteps AC_calc_selfgravity_rhs(boundconds)
{
	selfgravity_calc_rhs()
}
ComputeSteps AC_calc_final_potential(boundconds)
{
	calc_final_potential(AC_t,AC_ascale_potself)
}

ComputeSteps AC_sor_step(boundconds)
{
	selfgravity_sor_step(0)
	selfgravity_sor_step(1)
}

#if LSOLAR_CORONA && Lmagnetic_MODULE
ComputeSteps AC_solar_corona_mag_driver(boundconds)
{
	solar_corona_mag_driver(AC_dt)
}
#endif

#if LCORONAE
ComputeSteps AC_coronae_bottom_driver(boundconds)
{
	coronae_bottom_driver(AC_step_num,AC_dt)
}
#endif

ComputeSteps AC_before_boundary_steps(boundconds)
{
	get_current_total_mass(AC_lrmv)
	fix_mass_drift(AC_lrmv)
	hydro_before_boundary_reductions(AC_lrmv)
	hydro_before_boundary(AC_lrmv,AC_step_num,AC_t)
	magnetic_before_boundary_reductions(AC_lrmv)
	magnetic_before_boundary(AC_lrmv)
	magnetic_calc_bb_comaux()
	z4c_before_boundary()
	bfield_get_j()
	bfield_get_e()
	viscosity_after_boundary()
	hydro_after_boundary_conservative(AC_t)
	hydro_after_boundary_gr()
	calc_axion_integral(AC_t)
	prep_ode_right_kernel()
	calc_poly_fr()
	sld_calc_char_speed(AC_step_num)
	entropy_reductions()
	entropy_mean_derivs_x()
	entropy_mean_derivs_z()
	entropy_smooth(AC_lrmv)
	kinematic_flow(AC_step_num,AC_dt,AC_t,AC_lrmv)
}

ComputeSteps AC_initialize_sums(boundconds)
{
	initial_prep_ode()
#if LKLEIN_GORDON
	initial_bubbles()
#endif
}


ComputeSteps AC_before_boundary_steps_including_halos(boundconds)
{
	ioncalc()
	entropy_update_running_average(AC_t,AC_dt)
}

//Ionization fraction also in the halos after the halo exchange (for the opacity of radTransfer)
ComputeSteps AC_ioncalc_including_halos(boundconds)
{
	ioncalc()
}

ComputeSteps AC_after_timestep(boundconds)
{
	after_timestep_alphadisk()
}
ComputeSteps AC_gravitational_waves_solve_and_stress(boundconds)
{
	gravitational_waves_solve_and_stress(AC_t,AC_dt)
}

ComputeSteps AC_integrate_tau(boundconds)
{
  calc_kappar_and_dtau()
  integrate_tau_down()
  integrate_tau_up()
  calc_tau()
}

#if Lradiation_ray_MODULE
#include "../radiation/opacity.h"
#include "../radiation/source_function.h"
#include "../radiation/integrate.h"
#include "../radiation/steps.h"
#include "../stdlib/radiation_ray.h"
#endif

BoundConds boundconds{
  #include "boundconds.h"
#if LENTROPY
   ac_fixed_fields(BOUNDARY_XYZ)
#endif
#if LNEWTON_COOLING
  ac_const_bc(BOUNDARY_Y_BOT,TAU_BELOW,0.0)
  ac_const_bc(BOUNDARY_Y_TOP,TAU_ABOVE,0.0)
#endif
#if LRADIATION
//Boundary intensities of the vertical rays from bc_rad (only the upstream end of each ray matters)
  rad_intensity_bc_z(BOUNDARY_Z,Q_UP)
  rad_intensity_bc_z(BOUNDARY_Z,Q_DOWN)
#endif
}


