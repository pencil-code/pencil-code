#if LCHEMISTRY
const int chemistry_field_sizes = nchemspec
#else
const int chemistry_field_sizes =  0
#endif
#if LPSCALAR
const int pscalar_field_sizes = npscalar
#else
const int pscalar_field_sizes = 0
#endif
Field F_CVEC[pscalar_field_sizes]
Field F_CHEMISTRY_SPECIES[chemistry_field_sizes]
Field F_CHEMISTRY_REACTIONS[chemistry_field_sizes]
Field AC_cv_r_spec_full__mod__chemistry[chemistry_field_sizes]
Field rhs_y_full__mod__chemistry[chemistry_field_sizes]
Field AC_xx_full__mod__chemistry[chemistry_field_sizes]
Field AC_diff_full__mod__chemistry[chemistry_field_sizes]
Field AC_diff_full_add__mod__chemistry[chemistry_field_sizes]


#if LDUSTVELOCITY
const int dust_velocity_size = ndustspec
#else
const int dust_velocity_size =  0
#endif

#if LDUSTDENSITY
const int dust_density_size = ndustspec
#else
const int dust_density_size =  0
#endif

Field3 F_DUST_VELOCITY[dust_velocity_size]
Field  F_DUST_DENSITY[dust_density_size]

Field  F_DUST_MASS[dust_density_size]
Field  F_DUST_ICE_MASS[dust_density_size]

field_order(AC_iux__mod__cdata-1) Field F_UX
field_order(AC_iuy__mod__cdata-1) Field F_UY
field_order(AC_iuz__mod__cdata-1) Field F_UZ

field_order(AC_ivx__mod__cdata-1) Field VX
field_order(AC_ivy__mod__cdata-1) Field VY
field_order(AC_ivz__mod__cdata-1) Field VZ

#if LHYDRO
field_order(AC_itij__mod__hydro != 0 ? AC_itij__mod__hydro+0-1 : -1) Field F_TIJ_0
field_order(AC_itij__mod__hydro != 0 ? AC_itij__mod__hydro+1-1 : -1) Field F_TIJ_1
field_order(AC_itij__mod__hydro != 0 ? AC_itij__mod__hydro+2-1 : -1) Field F_TIJ_2
field_order(AC_itij__mod__hydro != 0 ? AC_itij__mod__hydro+3-1 : -1) Field F_TIJ_3
field_order(AC_itij__mod__hydro != 0 ? AC_itij__mod__hydro+4-1 : -1) Field F_TIJ_4
field_order(AC_itij__mod__hydro != 0 ? AC_itij__mod__hydro+5-1 : -1) Field F_TIJ_5
#if LZ4C && LDENSITY
//with lgr_metric (FgrE registered), Tij holds all nine mixed components T^j_i
field_order(AC_ifgre__mod__density != 0 ? AC_itij__mod__hydro+6-1 : -1) Field F_TIJ_6
field_order(AC_ifgre__mod__density != 0 ? AC_itij__mod__hydro+7-1 : -1) Field F_TIJ_7
field_order(AC_ifgre__mod__density != 0 ? AC_itij__mod__hydro+8-1 : -1) Field F_TIJ_8
#endif
#endif

#if LVISCOSITY
field_order(AC_isij__mod__viscosity != 0 ? AC_isij__mod__viscosity+0-1 : -1) Field F_SIJ_0
field_order(AC_isij__mod__viscosity != 0 ? AC_isij__mod__viscosity+1-1 : -1) Field F_SIJ_1
field_order(AC_isij__mod__viscosity != 0 ? AC_isij__mod__viscosity+2-1 : -1) Field F_SIJ_2
field_order(AC_isij__mod__viscosity != 0 ? AC_isij__mod__viscosity+3-1 : -1) Field F_SIJ_3
field_order(AC_isij__mod__viscosity != 0 ? AC_isij__mod__viscosity+4-1 : -1) Field F_SIJ_4
field_order(AC_isij__mod__viscosity != 0 ? AC_isij__mod__viscosity+5-1 : -1) Field F_SIJ_5
#endif

field_order(AC_ilamra__mod__advective_gauge-1) Field F_LAMRA

field_order(AC_iunx__mod__cdata-1) Field F_UNX
field_order(AC_iuny__mod__cdata-1) Field F_UNY
field_order(AC_iunz__mod__cdata-1) Field F_UNZ

field_order(AC_iglobal_gg__mod__cdata != 0 ? AC_iglobal_gg__mod__cdata-1+0 : -1) Field F_GLOBAL_GX
field_order(AC_iglobal_gg__mod__cdata != 0 ? AC_iglobal_gg__mod__cdata-1+1 : -1) Field F_GLOBAL_GY
field_order(AC_iglobal_gg__mod__cdata != 0 ? AC_iglobal_gg__mod__cdata-1+2 : -1) Field F_GLOBAL_GZ

const Field3 F_GLOBAL_GVEC = {F_GLOBAL_GX,F_GLOBAL_GY,F_GLOBAL_GZ}

field_order(AC_icool_prof__mod__cdata-1) Field F_COOL_PROF



field_order(AC_ilnrho__mod__cdata-1) Field F_RHO 
field_order(AC_ilnrhon__mod__cdata-1) Field F_RHON


field_order(AC_iax__mod__cdata-1) Field F_AX
field_order(AC_iay__mod__cdata-1) Field F_AY
field_order(AC_iaz__mod__cdata-1) Field F_AZ

field_order(AC_iss__mod__cdata-1) Field F_SS

field_order(AC_iggt__mod__cdata -1) Field F_GGT
field_order(AC_iggx__mod__cdata -1) Field F_GGX
field_order(AC_iggtim__mod__cdata -1) Field F_GGTIM
field_order(AC_iggxim__mod__cdata -1) Field F_GGXIM

field_order(AC_ihht__mod__cdata -1) Field F_HHT
field_order(AC_ihhx__mod__cdata -1) Field F_HHX
field_order(AC_ihhtim__mod__cdata -1) Field F_HHTIM
field_order(AC_ihhxim__mod__cdata -1) Field F_HHXIM

field_order(AC_istress_ij__mod__cdata != 0 ? AC_istress_ij__mod__cdata+0-1 : -1) Field F_STRESS_0
field_order(AC_istress_ij__mod__cdata != 0 ? AC_istress_ij__mod__cdata+1-1 : -1) Field F_STRESS_1
field_order(AC_istress_ij__mod__cdata != 0 ? AC_istress_ij__mod__cdata+2-1 : -1) Field F_STRESS_2
field_order(AC_istress_ij__mod__cdata != 0 ? AC_istress_ij__mod__cdata+3-1 : -1) Field F_STRESS_3
field_order(AC_istress_ij__mod__cdata != 0 ? AC_istress_ij__mod__cdata+4-1 : -1) Field F_STRESS_4
field_order(AC_istress_ij__mod__cdata != 0 ? AC_istress_ij__mod__cdata+5-1 : -1) Field F_STRESS_5

field_order(AC_istresst__mod__cdata-1) Field F_STRESST
field_order(AC_istressx__mod__cdata-1) Field F_STRESSX
field_order(AC_istresstim__mod__cdata-1) Field F_STRESSTIM
field_order(AC_istressxim__mod__cdata-1) Field F_STRESSXIM


field_order(AC_ipoly__mod__cdata != 0 ? AC_ipoly__mod__cdata+0-1 : -1) Field F_POLY_0
field_order(AC_ipoly__mod__cdata != 0 ? AC_ipoly__mod__cdata+1-1 : -1) Field F_POLY_1
field_order(AC_ipoly__mod__cdata != 0 ? AC_ipoly__mod__cdata+2-1 : -1) Field F_POLY_2
field_order(AC_ipoly__mod__cdata != 0 ? AC_ipoly__mod__cdata+3-1 : -1) Field F_POLY_3
field_order(AC_ipoly__mod__cdata != 0 ? AC_ipoly__mod__cdata+4-1 : -1) Field F_POLY_4
field_order(AC_ipoly__mod__cdata != 0 ? AC_ipoly__mod__cdata+5-1 : -1) Field F_POLY_5

const Field F_POLY = [
			F_POLY_0,
			F_POLY_1,
			F_POLY_2,
			F_POLY_3,
			F_POLY_4,
			F_POLY_5
		     ]

field_order(AC_ipoly_fr__mod__cdata-1) Field F_POLY_FR


field_order(AC_ishock__mod__cdata-1) Field SHOCK // shock
	    //



Field F_PHIUU
Field F_U0X, F_U0Y, F_U0Z
field_order(AC_ilorentz__mod__cdata-1) Field F_LORENTZ
Field F_GUIJ11,F_GUIJ21,F_GUIJ31,F_GUIJ12,F_GUIJ22,F_GUIJ32,F_GUIJ13,F_GUIJ23,F_GUIJ33
Field F_OX, F_OY, F_OZ
field_order(AC_iuu_sphr__mod__hydro-1) Field F_UU_SPHR
field_order(AC_iuu_spht__mod__hydro-1) Field F_UU_SPHT
field_order(AC_iuu_sphp__mod__hydro-1) Field F_UU_SPHP

field_order(AC_ibb_sphr__mod__magnetic-1) Field F_BB_SPHR
field_order(AC_ibb_spht__mod__magnetic-1) Field F_BB_SPHT
field_order(AC_ibb_sphp__mod__magnetic-1) Field F_BB_SPHP

Field F_HLESS
Field F_EOSVAR2
field_order(AC_iglobal_cs2__mod__equationofstate-1) Field F_GLOBAL_CS2
Field F_PP
Field F_CS
Field F_VISC_HEAT
Field3 F_VISC_FORCVEC
Field3 F_JXBVEC
Field  F_NRHO
Field  F_RUN_AVER
Field F_SS_B
Field F_RHO_B
Field F_ETH
Field F_GLOBAL_LNRHO0
Field F_GLOBAL_SS0
Field F_HYPVIS
field_order(AC_inusmag__mod__cdata-1) Field F_NUSMAG

field_order(AC_ibx__mod__cdata-1) Field F_BX
field_order(AC_iby__mod__cdata-1) Field F_BY
field_order(AC_ibz__mod__cdata-1) Field F_BZ

Field F_GLOBAL_BX_EXT, F_GLOBAL_BY_EXT, F_GLOBAL_BZ_EXT
Field F_GLOBAL_AX_EXT, F_GLOBAL_AY_EXT, F_GLOBAL_AZ_EXT

Field3 F_GLOBAL_EEXTVEC
Field3 F_GLOBAL_JEXTVEC

field_order(AC_igamma__mod__disp_current-1) Field F_GAMMA
field_order(AC_irhoe__mod__disp_current-1 ) Field F_RHOE
field_order(AC_idiva_name__mod__disp_current-1) Field F_DIVA_NAME
field_order(AC_ia0__mod__disp_current-1 ) Field F_A0
field_order(AC_iex__mod__cdata-1 ) Field F_EX
field_order(AC_iey__mod__cdata-1 ) Field F_EY
field_order(AC_iez__mod__cdata-1 ) Field F_EZ
field_order(AC_iedotx__mod__disp_current-1) Field F_EDOTX
field_order(AC_iedoty__mod__disp_current-1) Field F_EDOTY
field_order(AC_iedotz__mod__disp_current-1) Field F_EDOTZ
field_order(AC_idive__mod__disp_current-1) Field F_DIVE
field_order(AC_isige__mod__disp_current-1) Field F_SIGE
field_order(AC_isigb__mod__disp_current-1) Field F_SIGB

const Field3 F_EDOT = {F_EDOTX,F_EDOTY,F_EDOTZ}
const Field3 F_EVEC = {F_EX,F_EY,F_EZ}
const Field3 F_EDOTVEC         = {F_EDOTX,F_EDOTY,F_EDOTZ}

Field3 F_GLOBAL_AX_EXVEC


field_order(AC_ijx__mod__cdata-1) Field F_JX
field_order(AC_ijy__mod__cdata-1) Field F_JY
field_order(AC_ijz__mod__cdata-1) Field F_JZ
Field F_LAM
field_order(AC_itt__mod__cdata != 0 ? AC_itt__mod__cdata-1 : AC_ilntt__mod__cdata-1) Field F_TT
field_order(AC_iyh__mod__cdata-1) Field F_YH
field_order(AC_iglobal_hcond__mod__cdata-1) Field F_GLOBAL_HCOND
field_order(AC_iss_run_aver__mod__cdata-1) Field F_SS_RUN_AVER
Field F_ADV_DERX
Field F_ADV_DERY
Field F_ADV_DERZ
field_order(AC_iglobal_glhc__mod__cdata == 0 ? -1 : 0+AC_iglobal_glhc__mod__cdata-1) Field F_GLOBAL_GLHX
field_order(AC_iglobal_glhc__mod__cdata == 0 ? -1 : 1+AC_iglobal_glhc__mod__cdata-1) Field F_GLOBAL_GLHY
field_order(AC_iglobal_glhc__mod__cdata == 0 ? -1 : 2+AC_iglobal_glhc__mod__cdata-1) Field F_GLOBAL_GLHZ
//glhc is a scalar in temperature_idealgas (the vector components above are for entropy)
#define F_GLOBAL_GLHC F_GLOBAL_GLHX
Field F_HYPREX, F_HYPREY, F_HYPREZ
Field F_ETAT



field_order(AC_iglobal_glntt__mod__cdata == 0 ? -1 : 0+AC_iglobal_glntt__mod__cdata-1) Field F_GLOBAL_GLNTX
field_order(AC_iglobal_glntt__mod__cdata == 0 ? -1 : 1+AC_iglobal_glntt__mod__cdata-1) Field F_GLOBAL_GLNTY
field_order(AC_iglobal_glntt__mod__cdata == 0 ? -1 : 2+AC_iglobal_glntt__mod__cdata-1) Field F_GLOBAL_GLNTZ
const Field3 F_GLOBAL_GLNTVEC = {F_GLOBAL_GLNTX,F_GLOBAL_GLNTY,F_GLOBAL_GLNTZ}
const Field3 F_AVEC    = {F_AX, F_AY, F_AZ}


Field F_AXTEST
Field F_AYTEST
Field F_AZTEST

const Field3 F_AXTESVEC = {F_AXTEST,F_AYTEST,F_AZTEST}

const Field3 F_UVEC    = {F_UX,F_UY,F_UZ}
//TP: if lconservative iux:iuz correspond to momenta say have this define to write easier to read code
#define MOM F_UVEC

const Field3 F_UNVEC    = {F_UNX,F_UNY,F_UNZ}
const Field3 F_UUN      = {F_UNX,F_UNY,F_UNZ}

const Field3 F_U0VEC   = {F_U0X, F_U0Y, F_U0Z}
const Field3 F_OVEC    = {F_OX, F_OY, F_OZ}
const Field3 F_UU_SPH_VEC  = {F_UU_SPHR, F_UU_SPHT, F_UU_SPHP}
const Field3 F_UU_SPHVEC   = {F_UU_SPHR, F_UU_SPHT, F_UU_SPHP}
const Field3 F_BB_SPHVEC   = {F_BB_SPHR, F_BB_SPHT, F_BB_SPHP}
const Field3 F_BVEC        = {F_BX,F_BY,F_BZ}
const Field3 F_GLOBAL_GLHVEC = {F_GLOBAL_GLHX,F_GLOBAL_GLHY,F_GLOBAL_GLHZ}


const Field3 F_JVEC            = {F_JX,F_JY,F_JZ}
const Field3 F__ADV_DERVEC     = {F_ADV_DERX,F_ADV_DERY,F_ADV_DERZ}
const Field3 F_HYPREVEC        = {F_HYPREX, F_HYPREY, F_HYPREZ}
const Field3 F_GLOBAL_EXT_AVEC = {F_GLOBAL_AX_EXT, F_GLOBAL_AY_EXT, F_GLOBAL_AZ_EXT}

//TP: f(:,:,:,ivx:ivz) is transpiled to F_VVEC, i.e. the vv auxiliary
const Field3 F_VVEC = {VX,VY,VZ}
Field3 F_FVEC
field_order(AC_iecr__mod__cdata-1) Field F_ECR
field_order(AC_ifcr__mod__cdata == 0 ? -1 : AC_ifcr__mod__cdata+0-1) Field F_FCR_X
field_order(AC_ifcr__mod__cdata == 0 ? -1 : AC_ifcr__mod__cdata+1-1) Field F_FCR_Y
field_order(AC_ifcr__mod__cdata == 0 ? -1 : AC_ifcr__mod__cdata+2-1) Field F_FCR_Z

const Field3 F_FCRVEC = {
	F_FCR_X,
	F_FCR_Y,
	F_FCR_Z
}

field_order(AC_ixx_chiral__mod__chiral-1) Field F_XX_CHIRAL
field_order(AC_iyy_chiral__mod__chiral-1) Field F_YY_CHIRAL
field_order(AC_izz_chiral__mod__chiral-1) Field F_ZZ_CHIRAL

field_order(AC_isigma__mod__alphadisk-1) Field F_SIGMA
field_order(AC_imdot__mod__alphadisk-1) Field F_MDOT
field_order(AC_itmid__mod__alphadisk-1) Field F_TMID
not_implemented(message)
{
    print("NOT IMPLEMENTED: %s\n",message)
}


tini_sqrt_div(real numerator, real a, real b)
{
  return 
     (abs(a) <= AC_REAL_MIN*5.0 || abs(b) <= AC_REAL_MIN*5.0)
     ? 0.0
     : numerator/(sqrt(a*b)) 
}
tini_sqrt_div_separate(real numerator, real a, real b)
{
  return 
     (abs(a) <= AC_REAL_MIN*5.0|| abs(b) <= AC_REAL_MIN*5.0)
     ? 0.0
     : numerator/(sqrt(a)*sqrt(b)) 
}


#define AC_maux__mod__cparam maux__mod__cparam
#define iphF_UU F_PHIUU

#define AC_n2__mod__cparam AC_nx+NGHOST_VAL+1 
#define AC_m2__mod__cparam AC_ny+NGHOST_VAL+1 
#define AC_l2__mod__cparam AC_nz+NGHOST_VAL+1 


#define AC_NGHOST_VAL__mod__cparam NGHOST_VAL

#define AC_dsx AC_ds.x
#define AC_dsy AC_ds.y
#define AC_dsz AC_ds.z

output real AC_df_rho_sum
Field TEST_1, TEST_2,TEST_3,TEST_4
output real AC_maxadvec
global output real  AC_maximum_error
global output float AC_maximum_error_single_precision
const real tini = AC_REAL_MIN*5

Field AC_cp_full__mod__chemistry
Field AC_lambda_full__mod__chemistry
Field AC_cv_full__mod__chemistry
run_const AcPrecision AC_GW_Fourier_precision = AC_REAL_PRECISION
precision(AC_GW_Fourier_precision) Field AC_tpq_re__mod__gravitational_waves_htxk[6]
precision(AC_GW_Fourier_precision) Field AC_tpq_im__mod__gravitational_waves_htxk[6]
Field AC_nonlinear_tpq_re__mod__gravitational_waves_htxk[6]
Field AC_nonlinear_tpq_im__mod__gravitational_waves_htxk[6]


field_order(AC_irho_b__mod__cdata-1) Field RHO_B
field_order(AC_iss_b__mod__cdata-1) Field SS_B

field_order(AC_isld_char__mod__cdata-1) Field SLD_CHAR_SPEED
Field SRAD
#define AC_srad__mod__radiation SRAD
field_order(AC_ikapparho__mod__cdata-1) Field F_KAPPARHO
field_order(AC_iqrad__mod__cdata-1) Field F_QRAD

Field AC_cp_full__mod__equationofstate
Field AC_mu1_full__mod__equationofstate

field_order(AC_imu5__mod__chiral_mhd-1) Field F_MU5
field_order(AC_imus__mod__chiral_mhd-1) Field F_MUS
Field3 F_UXVEC
Field3 F_UXSVEC
Field3 F_OXVEC
Field3 F_OXSVEC

Field3 F_BXVEC
Field3 F_JXVEC

Field3 BETA_UU
Field3 BETA_AA
Field  BETA_RHO
Field  BETA_SS
Field  BETA_ECR
Field3 BETA_FCR


run_const AcPrecision AC_error_buffer_precision = AC_REAL_PRECISION
precision(AC_error_buffer_precision) Field3 ERROR_UU
precision(AC_error_buffer_precision) Field3 ERROR_AA
precision(AC_error_buffer_precision) Field  ERROR_RHO
precision(AC_error_buffer_precision) Field  ERROR_SS
precision(AC_error_buffer_precision) Field  ERROR_ECR
precision(AC_error_buffer_precision) Field3 ERROR_FCR

Field SPLIT_DIFFUSION_UPDATE_BUFFER_REAL
Field SPLIT_DIFFUSION_UPDATE_BUFFER_IMAG


Field AX_FOURIER_REAL
Field AX_FOURIER_IMAG
Field AY_FOURIER_REAL
Field AY_FOURIER_IMAG
Field AZ_FOURIER_REAL
Field AZ_FOURIER_IMAG

field_order(AC_iaae__mod__disp__current != 0 ? AC_iaae__mod__disp_current+0-1 : -1) Field F_AAEX
field_order(AC_iaae__mod__disp__current != 0 ? AC_iaae__mod__disp_current+1-1 : -1) Field F_AAEY
field_order(AC_iaae__mod__disp__current != 0 ? AC_iaae__mod__disp_current+2-1 : -1) Field F_AAEZ
const Field3 F_AAE = {F_AAEX, F_AAEY, F_AAEZ}

field_order(AC_iuub__mod__cdata != 0 ? AC_iuub__mod__cdata+0-1 : -1) Field F_UUBX
field_order(AC_iuub__mod__cdata != 0 ? AC_iuub__mod__cdata+1-1 : -1) Field F_UUBY
field_order(AC_iuub__mod__cdata != 0 ? AC_iuub__mod__cdata+2-1 : -1) Field F_UUBZ
const Field3 F_UUBVEC = {F_UUBX, F_UUBY, F_UUBZ}
field_order(AC_ilncc__mod__cdata-1) Field F_LNCC

#if LZ4C
field_order(AC_ichi__mod__z4c-1) Field F_CHI
field_order(AC_ikh__mod__z4c-1) Field F_KH
field_order(AC_ith__mod__z4c-1) Field F_TH
field_order(AC_ialp__mod__z4c-1) Field F_ALP
field_order(AC_igt__mod__z4c[0]-1) Field F_GT_1
field_order(AC_igt__mod__z4c[1]-1) Field F_GT_2
field_order(AC_igt__mod__z4c[2]-1) Field F_GT_3
field_order(AC_igt__mod__z4c[3]-1) Field F_GT_4
field_order(AC_igt__mod__z4c[4]-1) Field F_GT_5
field_order(AC_igt__mod__z4c[5]-1) Field F_GT_6
field_order(AC_iat__mod__z4c[0]-1) Field F_AT_1
field_order(AC_iat__mod__z4c[1]-1) Field F_AT_2
field_order(AC_iat__mod__z4c[2]-1) Field F_AT_3
field_order(AC_iat__mod__z4c[3]-1) Field F_AT_4
field_order(AC_iat__mod__z4c[4]-1) Field F_AT_5
field_order(AC_iat__mod__z4c[5]-1) Field F_AT_6
//field_order cannot parse the int3 components AC_igam__mod__z4c.x etc.; special/z4c
//registers Gam right after theta and beta right after alp, so iGam(i)=ith+i, ibeta(i)=ialp+i.
//TP: TODO field_order should work on int3 components
field_order(AC_ith__mod__z4c+1-1) Field F_GAMX
field_order(AC_ith__mod__z4c+2-1) Field F_GAMY
field_order(AC_ith__mod__z4c+3-1) Field F_GAMZ
const Field3 F_GAMVEC = {F_GAMX, F_GAMY, F_GAMZ}
field_order(AC_ialp__mod__z4c+1-1) Field F_BETAX
field_order(AC_ialp__mod__z4c+2-1) Field F_BETAY
field_order(AC_ialp__mod__z4c+3-1) Field F_BETAZ
const Field3 F_BETAVEC = {F_BETAX, F_BETAY, F_BETAZ}
#endif

//lgr_metric auxiliaries of hydro: flux F_E^j and e (T^j_i is in F_TIJ)
#if LHYDRO && LDENSITY
field_order(AC_ifgre__mod__density != 0 ? AC_ifgre__mod__density+0-1 : -1) Field F_FGREX
field_order(AC_ifgre__mod__density != 0 ? AC_ifgre__mod__density+1-1 : -1) Field F_FGREY
field_order(AC_ifgre__mod__density != 0 ? AC_ifgre__mod__density+2-1 : -1) Field F_FGREZ
field_order(AC_iegr__mod__density != 0 ? AC_iegr__mod__density-1 : -1) Field F_EGR
#endif

field_order(AC_iqq__mod__cdata != 0 ? AC_iqq__mod__cdata+0-1 : -1) Field F_QQX
field_order(AC_iqq__mod__cdata != 0 ? AC_iqq__mod__cdata+1-1 : -1) Field F_QQY
field_order(AC_iqq__mod__cdata != 0 ? AC_iqq__mod__cdata+2-1 : -1) Field F_QQZ
const Field3 F_QQ = {F_QQX, F_QQY, F_QQZ}
const Field3 F_QVEC = {F_QQX, F_QQY, F_QQZ}
#define F_QX F_QQX
#define F_QY F_QQY
#define F_QZ F_QQZ
field_order(AC_iww1__mod__cdata != 0 ? AC_iww1__mod__cdata+0-1 : -1) Field F_WW1X
field_order(AC_iww1__mod__cdata != 0 ? AC_iww1__mod__cdata+1-1 : -1) Field F_WW1Y
field_order(AC_iww1__mod__cdata != 0 ? AC_iww1__mod__cdata+2-1 : -1) Field F_WW1Z
const Field3 F_WW1 = {F_WW1X, F_WW1Y, F_WW1Z}
const Field3 F_WW1VEC = {F_WW1X, F_WW1Y, F_WW1Z}
field_order(AC_iww2__mod__cdata != 0 ? AC_iww2__mod__cdata+0-1 : -1) Field F_WW2X
field_order(AC_iww2__mod__cdata != 0 ? AC_iww2__mod__cdata+1-1 : -1) Field F_WW2Y
field_order(AC_iww2__mod__cdata != 0 ? AC_iww2__mod__cdata+2-1 : -1) Field F_WW2Z
const Field3 F_WW2 = {F_WW2X, F_WW2Y, F_WW2Z}
const Field3 F_WW2VEC = {F_WW2X, F_WW2Y, F_WW2Z}
field_order(AC_iww3__mod__cdata != 0 ? AC_iww3__mod__cdata+0-1 : -1) Field F_WW3X
field_order(AC_iww3__mod__cdata != 0 ? AC_iww3__mod__cdata+1-1 : -1) Field F_WW3Y
field_order(AC_iww3__mod__cdata != 0 ? AC_iww3__mod__cdata+2-1 : -1) Field F_WW3Z
const Field3 F_WW3 = {F_WW3X, F_WW3Y, F_WW3Z}
const Field3 F_WW3VEC = {F_WW3X, F_WW3Y, F_WW3Z}
#if LELECTROWEAKSU2
field_order(AC_idww1__mod__electroweaksu2 != 0 ? AC_idww1__mod__electroweaksu2+0-1 : -1) Field F_DWW1X
field_order(AC_idww1__mod__electroweaksu2 != 0 ? AC_idww1__mod__electroweaksu2+1-1 : -1) Field F_DWW1Y
field_order(AC_idww1__mod__electroweaksu2 != 0 ? AC_idww1__mod__electroweaksu2+2-1 : -1) Field F_DWW1Z
const Field3 F_DWW1 = {F_DWW1X, F_DWW1Y, F_DWW1Z}
const Field3 F_DWW1VEC = {F_DWW1X, F_DWW1Y, F_DWW1Z}
#endif
#if LELECTROWEAKSU2
field_order(AC_idww2__mod__electroweaksu2 != 0 ? AC_idww2__mod__electroweaksu2+0-1 : -1) Field F_DWW2X
field_order(AC_idww2__mod__electroweaksu2 != 0 ? AC_idww2__mod__electroweaksu2+1-1 : -1) Field F_DWW2Y
field_order(AC_idww2__mod__electroweaksu2 != 0 ? AC_idww2__mod__electroweaksu2+2-1 : -1) Field F_DWW2Z
const Field3 F_DWW2 = {F_DWW2X, F_DWW2Y, F_DWW2Z}
const Field3 F_DWW2VEC = {F_DWW2X, F_DWW2Y, F_DWW2Z}
#endif
#if LELECTROWEAKSU2
field_order(AC_idww3__mod__electroweaksu2 != 0 ? AC_idww3__mod__electroweaksu2+0-1 : -1) Field F_DWW3X
field_order(AC_idww3__mod__electroweaksu2 != 0 ? AC_idww3__mod__electroweaksu2+1-1 : -1) Field F_DWW3Y
field_order(AC_idww3__mod__electroweaksu2 != 0 ? AC_idww3__mod__electroweaksu2+2-1 : -1) Field F_DWW3Z
const Field3 F_DWW3 = {F_DWW3X, F_DWW3Y, F_DWW3Z}
const Field3 F_DWW3VEC = {F_DWW3X, F_DWW3Y, F_DWW3Z}
#endif
#if LELECTROWEAKSU2
field_order(AC_igammaw__mod__electroweaksu2 != 0 ? AC_igammaw__mod__electroweaksu2+0-1 : -1) Field F_GAMMAWX
field_order(AC_igammaw__mod__electroweaksu2 != 0 ? AC_igammaw__mod__electroweaksu2+1-1 : -1) Field F_GAMMAWY
field_order(AC_igammaw__mod__electroweaksu2 != 0 ? AC_igammaw__mod__electroweaksu2+2-1 : -1) Field F_GAMMAWZ
const Field3 F_GAMMAW = {F_GAMMAWX, F_GAMMAWY, F_GAMMAWZ}
const Field3 F_GAMMAVEC = {F_GAMMAWX, F_GAMMAWY, F_GAMMAWZ}
#endif
#if LELECTROWEAKSU2
field_order(AC_iww1ddot__mod__electroweaksu2 != 0 ? AC_iww1ddot__mod__electroweaksu2+0-1 : -1) Field F_WW1DDOTX
field_order(AC_iww1ddot__mod__electroweaksu2 != 0 ? AC_iww1ddot__mod__electroweaksu2+1-1 : -1) Field F_WW1DDOTY
field_order(AC_iww1ddot__mod__electroweaksu2 != 0 ? AC_iww1ddot__mod__electroweaksu2+2-1 : -1) Field F_WW1DDOTZ
const Field3 F_WW1DDOT = {F_WW1DDOTX, F_WW1DDOTY, F_WW1DDOTZ}
const Field3 F_WW1DDOVEC = {F_WW1DDOTX, F_WW1DDOTY, F_WW1DDOTZ}
#endif
#if LELECTROWEAKSU2
field_order(AC_iww2ddot__mod__electroweaksu2 != 0 ? AC_iww2ddot__mod__electroweaksu2+0-1 : -1) Field F_WW2DDOTX
field_order(AC_iww2ddot__mod__electroweaksu2 != 0 ? AC_iww2ddot__mod__electroweaksu2+1-1 : -1) Field F_WW2DDOTY
field_order(AC_iww2ddot__mod__electroweaksu2 != 0 ? AC_iww2ddot__mod__electroweaksu2+2-1 : -1) Field F_WW2DDOTZ
const Field3 F_WW2DDOT = {F_WW2DDOTX, F_WW2DDOTY, F_WW2DDOTZ}
const Field3 F_WW2DDOVEC = {F_WW2DDOTX, F_WW2DDOTY, F_WW2DDOTZ}
#endif
#if LELECTROWEAKSU2
field_order(AC_iww3ddot__mod__electroweaksu2 != 0 ? AC_iww3ddot__mod__electroweaksu2+0-1 : -1) Field F_WW3DDOTX
field_order(AC_iww3ddot__mod__electroweaksu2 != 0 ? AC_iww3ddot__mod__electroweaksu2+1-1 : -1) Field F_WW3DDOTY
field_order(AC_iww3ddot__mod__electroweaksu2 != 0 ? AC_iww3ddot__mod__electroweaksu2+2-1 : -1) Field F_WW3DDOTZ
const Field3 F_WW3DDOT = {F_WW3DDOTX, F_WW3DDOTY, F_WW3DDOTZ}
const Field3 F_WW3DDOVEC = {F_WW3DDOTX, F_WW3DDOTY, F_WW3DDOTZ}
#endif
#if LELECTROWEAKSU2
field_order(AC_idivdotw__mod__electroweaksu2 != 0 ? AC_idivdotw__mod__electroweaksu2+0-1 : -1) Field F_DIVDOTWX
field_order(AC_idivdotw__mod__electroweaksu2 != 0 ? AC_idivdotw__mod__electroweaksu2+1-1 : -1) Field F_DIVDOTWY
field_order(AC_idivdotw__mod__electroweaksu2 != 0 ? AC_idivdotw__mod__electroweaksu2+2-1 : -1) Field F_DIVDOTWZ
const Field3 F_DIVDOTW = {F_DIVDOTWX, F_DIVDOTWY, F_DIVDOTWZ}
const Field3 F_DIVDOTVEC = {F_DIVDOTWX, F_DIVDOTWY, F_DIVDOTWZ}
#endif
field_order(AC_ijbt__mod__cdata-1) Field F_JBT
field_order(AC_ij2t__mod__cdata-1) Field F_J2T
#if Lmagnetic_MODULE
field_order(AC_idiva__mod__magnetic-1) Field F_DIVA
#endif
field_order(AC_iuxb__mod__cdata != 0 ? AC_iuxb__mod__cdata+0-1 : -1) Field F_UXBX
field_order(AC_iuxb__mod__cdata != 0 ? AC_iuxb__mod__cdata+1-1 : -1) Field F_UXBY
field_order(AC_iuxb__mod__cdata != 0 ? AC_iuxb__mod__cdata+2-1 : -1) Field F_UXBZ
const Field3 F_UXB = {F_UXBX, F_UXBY, F_UXBZ}
const Field3 F_UXBVEC = {F_UXBX, F_UXBY, F_UXBZ}
field_order(AC_iugb__mod__cdata != 0 ? AC_iugb__mod__cdata+0-1 : -1) Field F_UGBX
field_order(AC_iugb__mod__cdata != 0 ? AC_iugb__mod__cdata+1-1 : -1) Field F_UGBY
field_order(AC_iugb__mod__cdata != 0 ? AC_iugb__mod__cdata+2-1 : -1) Field F_UGBZ
const Field3 F_UGB = {F_UGBX, F_UGBY, F_UGBZ}
const Field3 F_UGBVEC = {F_UGBX, F_UGBY, F_UGBZ}
field_order(AC_ibgu__mod__cdata != 0 ? AC_ibgu__mod__cdata+0-1 : -1) Field F_BGUX
field_order(AC_ibgu__mod__cdata != 0 ? AC_ibgu__mod__cdata+1-1 : -1) Field F_BGUY
field_order(AC_ibgu__mod__cdata != 0 ? AC_ibgu__mod__cdata+2-1 : -1) Field F_BGUZ
const Field3 F_BGU = {F_BGUX, F_BGUY, F_BGUZ}
const Field3 F_BGUVEC = {F_BGUX, F_BGUY, F_BGUZ}
#if Lmagnetic_MODULE
field_order(AC_icurlb__mod__magnetic != 0 ? AC_icurlb__mod__magnetic+0-1 : -1) Field F_CURLBX
field_order(AC_icurlb__mod__magnetic != 0 ? AC_icurlb__mod__magnetic+1-1 : -1) Field F_CURLBY
field_order(AC_icurlb__mod__magnetic != 0 ? AC_icurlb__mod__magnetic+2-1 : -1) Field F_CURLBZ
const Field3 F_CURLB = {F_CURLBX, F_CURLBY, F_CURLBZ}
const Field3 F_CURLBVEC = {F_CURLBX, F_CURLBY, F_CURLBZ}
#endif
field_order(AC_ibdivu__mod__cdata != 0 ? AC_ibdivu__mod__cdata+0-1 : -1) Field F_BDIVUX
field_order(AC_ibdivu__mod__cdata != 0 ? AC_ibdivu__mod__cdata+1-1 : -1) Field F_BDIVUY
field_order(AC_ibdivu__mod__cdata != 0 ? AC_ibdivu__mod__cdata+2-1 : -1) Field F_BDIVUZ
const Field3 F_BDIVU = {F_BDIVUX, F_BDIVUY, F_BDIVUZ}
const Field3 F_BDIVUVEC = {F_BDIVUX, F_BDIVUY, F_BDIVUZ}
#if Lchemistry_simple_MODULE
field_order(AC_ireac_co__mod__chemistry-1) Field F_REAC_CO
#endif
#if LAXIONU1BACK
field_order(AC_iaxi_jr__mod__axionu1back-1) Field F_AXI_JR
#endif
#if LAXIONU1BACK
field_order(AC_iaxi_imjr__mod__axionu1back-1) Field F_AXI_IMJR
#endif
#if LAXIONU1BACK
field_order(AC_iaxi_jl__mod__axionu1back-1) Field F_AXI_JL
#endif
#if LAXIONU1BACK
field_order(AC_iaxi_imjl__mod__axionu1back-1) Field F_AXI_IMJL
#endif
#if LDAMPUU
field_order(AC_itauinv__mod__dampuu-1) Field F_TAUINV
#endif
// @auto-field-declarations: fortran-parser adds missing fields above this line
#if LDEBUG_OUTPUT_TIMES
field_order(AC_ispecial__mod__debug_output_times != 0 ? AC_ispecial__mod__debug_output_times-1 : -1) Field F_SPECIAL
#endif
#include "$AC_HOME/acc-runtime/stdlib/map.h"
