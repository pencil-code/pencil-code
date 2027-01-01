#include "../../PC_moduleflags.h"

#define REAL_MAX AC_REAL_MAX

#if LENTROPY
#define LENERGY 1
#endif
const bool AC_lpencil_check__mod__cdata = false
const bool AC_lpencil_check_at_work__mod__cdata = false

#include "../typedefs.h"

#define IN_DSL 1
#include "cparam.h"
#undef AC_bot
#undef AC_top
#include "../../../cparam_c.h"
const int AC_xtop__mod__equationofstate=nx
#include "../../../cparam_pencils.inc_c.h"

#undef AC_nx
#undef AC_ny
#undef AC_nz

#define AC_nx nx
#define AC_ny ny
#define AC_nz nz

#define AC_nxgrid nxgrid
#define AC_nygrid nygrid
#define AC_nzgrid nzgrid

#define AC_nxgrid__mod__cparam nxgrid
#define AC_nygrid__mod__cparam nygrid
#define AC_nzgrid__mod__cparam nzgrid

#undef AC_mx
#undef AC_my
#undef AC_mz

#define AC_mx mx 
#define AC_my my 
#define AC_mz mz 

#define AC_n1 n1
#define AC_m1 m1
#define AC_l1 l1

#define nhless AC_nhless__mod__hydro
#define n_odevars AC_n_odevars__mod__cdata

#include "PC_nghost.h"

#define NGHOST_VAL NGHOST
const int prof_nz = 150
#define mreactions AC_mreactions__mod__chemistry
#define nreactions AC_nreactions__mod__chemistry

#define ks_modes AC_ks_modes__mod__forcing

#define AC_pretend_lnTT AC_pretend_lntt__mod__cdata

#define hcond_prof_size AC_hcond_prof_size__mod__energy
#define chit_prof_size AC_chit_prof_size__mod__energy
#define chit_prof_fluct_stored_size AC_chit_prof_fluct_stored_size__mod__energy

#define AC_l2 AC_l2__mod__cdata
#define AC_n2 AC_n2__mod__cdata
#define AC_m2 AC_m2__mod__cdata

#define AC_dx2_bound AC_dx2_bound__mod__cdata
#define AC_dy2_bound AC_dy2_bound__mod__cdata
#define AC_dz2_bound AC_dz2_bound__mod__cdata


#define AC_maux__mod__cparam maux__mod__cparam
#define iphF_UU F_PHIUU

#define AC_n2__mod__cparam AC_nx+NGHOST_VAL+1 
#define AC_m2__mod__cparam AC_ny+NGHOST_VAL+1 
#define AC_l2__mod__cparam AC_nz+NGHOST_VAL+1 

#define AC_NGHOST_VAL__mod__cparam NGHOST_VAL

#define AC_dsx AC_ds.x
#define AC_dsy AC_ds.y
#define AC_dsz AC_ds.z

#define n__mod__cdata ((NGHOST-AC_nmin.z)+vertexIdx.z+1)
#define m__mod__cdata ((NGHOST-AC_nmin.y)+vertexIdx.y+1)
#define AC_n__mod__cdata n__mod__cdata
#define AC_m__mod__cdata m__mod__cdata

// Hooks for the grid coarsening near the poles (lcoarse), see coarse_grid.h
#define AC_COARSE_Z_POINT pc_coarse_z_point()
#define AC_COARSE_Z_IDX(k) (PC_COARSE_TABLE(AC_coarse_zinds__mod__cdata,NGHOST+(k))-1)
#define AC_COARSE_Z_FAC AC_nphis1__mod__cdata[AC_m__mod__cdata-1]
#define AC_COARSE_Z_CROSS_ROW pc_coarse_cross_row()
#define AC_RK_SKIP_POINT pc_coarse_skip_point()
#define AC_COARSE_Z_ACTIVE (AC_ncoarse__mod__cdata > 1)
#define AC_COARSE_Z_SKIP_POINT pc_coarse_skip_point()
#define AC_COARSE_Z_IPOL_IDX(k) pc_coarse_ipol_idx(k)
#define AC_COARSE_Z_IPOL_W(k) pc_coarse_ipol_w(k)

#include "$AC_HOME/acc-runtime/stdlib/math"
#include "$AC_HOME/acc-runtime/stdlib/cg.h"
#include "$AC_HOME/acc-runtime/stdlib/general_grid"
#define AC_NGHOST__mod__cparam nghost
#include "PC_modulepardecs.h"
//coarse_grid.h needs the pushed parameters, the derivatives need coarse_grid.h
#include "../coarse_grid.h"
#include "$AC_HOME/acc-runtime/stdlib/general_derivs.h"
#include "$AC_HOME/acc-runtime/stdlib/coarse_z_interp.h"
//#include "$AC_HOME/acc-runtime/stdlib/pc_derivs.h"
#include "$AC_HOME/acc-runtime/stdlib/general_operators.h"
#include "$AC_HOME/acc-runtime/stdlib/optimized_integrators.h"
#include "$AC_HOME/acc-runtime/stdlib/slope_limited_diffusion.h"

#include "../fieldecs.h"
#include "$AC_HOME/acc-runtime/stdlib/smooth_max.h"

#if Ltimestep_rkf_lowsto_MODULE
enum PC_SUB_STEP_NUMBER
{
	PC_FIRST_SUB_STEP,
	PC_SECOND_SUB_STEP,
	PC_THIRD_SUB_STEP,
	PC_FOURTH_SUB_STEP,
	PC_FIFTH_SUB_STEP
}
#else
// up to 13 substeps: itorder=5 (5-stage low-storage RK4, AC_rk_order 5) and itorder=13 (YRK135, AC_rk_order 13)
enum PC_SUB_STEP_NUMBER
{
	PC_FIRST_SUB_STEP,
	PC_SECOND_SUB_STEP,
	PC_THIRD_SUB_STEP,
	PC_FOURTH_SUB_STEP,
	PC_FIFTH_SUB_STEP,
	PC_SIXTH_SUB_STEP,
	PC_SEVENTH_SUB_STEP,
	PC_EIGHTH_SUB_STEP,
	PC_NINTH_SUB_STEP,
	PC_TENTH_SUB_STEP,
	PC_ELEVENTH_SUB_STEP,
	PC_TWELFTH_SUB_STEP,
	PC_THIRTEENTH_SUB_STEP
}
#endif

#define AC_lfirst__mod__cdata (step_num == 0)
#define AC_llast__mod__cdata (step_num == AC_num_substeps__mod__cdata-1)
maxval(real x) {return x}
maxval(real[] arr) 
{
	real res = -AC_REAL_MAX
	for i in 0:size(arr)
	{
		res = max(res,arr[i])
	}
	return res
}
maxval(real3 vec)
{
	return max(vec)
}
minval(real x) {return x}
minval_positive(real[] x) 
{
  res = 1e+30
  for i in 0:size(x)
  {
    if(x[i] > 0) res = min(res,x[i])
  }
  return res
}

#define notanumber(x) (false)

global output real  AC_dt1_max
global output float AC_dt1_max_single_precision

#define AC_gamma1__mod__energy  AC_gamma1__mod__equationofstate 
#define AC_gamma1__mod__magnetc AC_gamma1__mod__equationofstate 
#define AC_lupdate_courant_dt__mod__cdata (AC_lfirst__mod__cdata && lcourant_dt)
#define lproc_print__mod__cdata (false)
#define AC_allproc_print__mod__cdata (false)
#define lfirstpoint__mod__cdata (false)
#define AC_headt__mod__cdata (false)


output real uux_initial_max
output real uuy_initial_max
output real uuz_initial_max
       
output real aax_initial_max
output real aay_initial_max
output real aaz_initial_max

output real rho_initial_max
output real ss_initial_max

output real ecr_initial_max
output real fcrx_initial_max
output real fcry_initial_max
output real fcrz_initial_max


ac_unused_real_array_1d(index) {suppress_unused_warning(index); return 0.0}
ac_unused_real_array_2d(index1,index2) {suppress_unused_warning(index1); suppress_unused_warning(index2); return 0.0}
ac_unused_real_array_3d(index1,index2,index3) {suppress_unused_warning(index1); suppress_unused_warning(index2); suppress_unused_warning(index3); return 0.0}
const real ac_unused_real_array_2d_dummy_value = 0.0
const real ac_unused_real_scalar = 0.0
const real ac_real_unused_scalar = 0.0
#define epsi AC_REAL_EPSILON
#define maux__mod__cparam maux

global output real AC_Arms
#include "../forcing"
#define ikx (vertexIdx.x-NGHOST+1)
#define iky (vertexIdx.y-NGHOST+1)
#define ikz (vertexIdx.z-NGHOST+1)
#define AC_ipx__mod__cdata (AC_domain_coordinates.x)
#define AC_ipy__mod__cdata (AC_domain_coordinates.y)
#define AC_ipz__mod__cdata (AC_domain_coordinates.z)
const int AC_0 = 0
#define AC_impossible__mod__cparam impossible
#define AC_tini__mod__cparam tini

const int ij_table = [
					[1,4,6],
					[4,2,5],
					[6,5,3]
				       ]

const real AC_arms__mod__magnetic = 0.0

#if LDUSTVELOCITY
#else
gmem real AC_reac_dust__mod__cdata[1]
#endif

#if Lchemistry_MODULE
#else
gmem real AC_reac_chem__mod__cdata[1]
#endif

const real AC_ascale__mod__cdata = 0.0

#define fbcx AC_fbcx__mod__cdata
#define fbcy AC_fbcy__mod__cdata
#define fbcz AC_fbcz__mod__cdata
#define AC_ldensity_nolog AC_ldensity_nolog__mod__cdata
#define AC_cs20 AC_cs20__mod__equationofstate
#define AC_gamma_m1 AC_gamma_m1__mod__equationofstate
#define AC_gamma AC_gamma__mod__equationofstate
#define AC_lnrho0 AC_lnrho0__mod__equationofstate
#define AC_cv1 AC_cv1__mod__equationofstate
#define AC_lheatc_chiconst AC_lheatc_chiconst__mod__energy
#define AC_chi AC_chi__mod__energy
#define AC_lheatc_kramers AC_lheatc_kramers__mod__energy
#define nkramers AC_nkramers__mod__energy
#define AC_cp AC_cp__mod__equationofstate
#define AC_cv AC_cv__mod__equationofstate
#define hcond0_kramers  AC_hcond0_kramers__mod__energy
#define AC_pretend_lntt  AC_pretend_lntt__mod__cdata
#define AC_cs2bot AC_cs2bot__mod__equationofstate
#define cs2top AC_cs2top__mod__equationofstate
#define AC_lreference_state AC_lreference_state__mod__cdata
#define ltemperature_nolog AC_ltemperature_nolog__mod__cdata
#define AC_lread_oldsnap AC_lread_oldsnap__mod__cdata

#include "$AC_HOME/acc-runtime/stdlib/bc.h"
#include "../bcs/funcs.h"
#include "../bcs/funcs_overload.h"
#include "../hydro/before_boundary.h"

#ifndef LDISP_CURRENT
const bool AC_lphi_hom__mod__disp_current = false
const bool AC_lphi_linear_regime__mod__disp_current = false
const bool AC_lnoncollinear_eb__mod__disp_current = false
const bool AC_lnoncollinear_eb_aver__mod__disp_current = false
const bool AC_lcollinear_eb__mod__disp_current = false
const bool AC_lcollinear_eb_aver__mod__disp_current = false
const bool AC_lallow_bprime_zero__mod__disp_current = false
#endif

#define AC_iproc_world__mod__cdata (0)

#include "../axionSU2back.h"
#include "../backreact_infl.h"

#if LZ4C
//Volume average of Khat for lapse_type='1+log-mean' (Khm in special/z4c), reduced in z4c_before_boundary
output global real AC_khm__mod__z4c
#endif

#if LPOLYMER
#else
const real AC_trelax_poly__mod__cdata = 0.0
#endif
#if Leos_ionization_MODULE
const real yhmin = AC_REAL_MIN
const real yhmax = 1-AC_REAL_EPSILON
#endif

//Crucially lmultithread has to be false from the point of view GPU that we don't do some things twice
const bool AC_lmultithread__mod__cdata = false
#if Lentropy_MODULE
Profile<X> AC_ssmx__mod__energy
Profile<X> AC_del2ssmx__mod__energy

Profile<Z> AC_ssmz__mod__energy
Profile<Z> AC_del2ssmz__mod__energy
#endif
#if LHYDRO && Lhydro_MODULE
Profile<Z> AC_uumz_x__mod__hydro
Profile<Z> AC_uumz_y__mod__hydro
Profile<Z> AC_uumz_z__mod__hydro
#endif

#if LDUSTVELOCITY
const real ueta = 0.0
const real teta = 0.0
const real ul0  = 0.0
const real tl0  = 0.0
const real tl01  = tl0/(tl0+tini)
const real teta1 = teta/(teta+tini)
#endif

#if LTRAINING
#include "../training/train.h"
#endif

//No-op
sum(real x) {return x}

//div(phi*B) of special/disp_current (div_phib there).
//TODO: dummy for now, to be implemented
div_phib()
{
	return 0.0
}

#if STENCIL_ORDER > 2
//Unit-weight shift stencils for getcell (Kurganov-Tadmor). Going through stencils,
//rather than indexing the field directly, lets the compiler see the accesses,
//so the halos are communicated correctly.
Stencil getcell_xm2 {[0][0][-2] = 1.0}
Stencil getcell_xm1 {[0][0][-1] = 1.0}
Stencil getcell_xp1 {[0][0][ 1] = 1.0}
Stencil getcell_xp2 {[0][0][ 2] = 1.0}
Stencil getcell_ym2 {[0][-2][0] = 1.0}
Stencil getcell_ym1 {[0][-1][0] = 1.0}
Stencil getcell_yp1 {[0][ 1][0] = 1.0}
Stencil getcell_yp2 {[0][ 2][0] = 1.0}
Stencil getcell_zm2 {[-2][0][0] = 1.0}
Stencil getcell_zm1 {[-1][0][0] = 1.0}
Stencil getcell_zp1 {[ 1][0][0] = 1.0}
Stencil getcell_zp2 {[ 2][0][0] = 1.0}

//Value of f at offset (-2..2) cells from the current vertex along direction idir (1,2,3)
getcell(Field f, int offset, int idir)
{
	if(offset == 0) return value(f)
	if(idir == 1)
	{
		if(offset == -2) return getcell_xm2(f)
		if(offset == -1) return getcell_xm1(f)
		if(offset ==  1) return getcell_xp1(f)
		return getcell_xp2(f)
	}
	if(idir == 2)
	{
		if(offset == -2) return getcell_ym2(f)
		if(offset == -1) return getcell_ym1(f)
		if(offset ==  1) return getcell_yp1(f)
		return getcell_yp2(f)
	}
	if(offset == -2) return getcell_zm2(f)
	if(offset == -1) return getcell_zm1(f)
	if(offset ==  1) return getcell_zp1(f)
	return getcell_zp2(f)
}
#else
getcell(Field f, int offset, int idir)
{
	suppress_unused_warning(f)
	suppress_unused_warning(offset)
	suppress_unused_warning(idir)
	fatal_error_message(true,"getcell needs at least STENCIL_ORDER >= 4!\n");
	return 0.0
}
#endif
const real cs_kt=0.57735026919
const real tiny_kt=1e-30

run_const bool3 lactive_dimension = (bool3)
		{
	          nxgrid > 1,
		  nygrid > 1,
		  nzgrid > 1
		}

#if LPARTICLES_DUST
//Fields deposited by the particles (see particles.h): drag force per unit gas mass on the gas (0:2), rhop (3), np (4)
const int PAR_NDEP = 5
gmem real AC_par_dep[PAR_NDEP][AC_mlocal.x][AC_mlocal.y][AC_mlocal.z]
#endif
