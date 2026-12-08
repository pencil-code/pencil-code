real3 DF_UVEC          = rk_intermediate_split_first(F_UVEC,step_num)
real DF_GUIJ11         = rk_intermediate_split_first(F_GUIJ11,step_num)
real DF_GUIJ12         = rk_intermediate_split_first(F_GUIJ12,step_num)
real DF_GUIJ13         = rk_intermediate_split_first(F_GUIJ13,step_num)
real DF_GUIJ21         = rk_intermediate_split_first(F_GUIJ21,step_num) 
real DF_GUIJ22         = rk_intermediate_split_first(F_GUIJ22,step_num) 
real DF_GUIJ23         = rk_intermediate_split_first(F_GUIJ23,step_num) 
real DF_GUIJ31         = rk_intermediate_split_first(F_GUIJ31,step_num) 
real DF_GUIJ32         = rk_intermediate_split_first(F_GUIJ32,step_num) 
real DF_GUIJ33         = rk_intermediate_split_first(F_GUIJ33,step_num) 
real DF_CS             = rk_intermediate_split_first(F_CS,step_num)
real DF_VISC_HEAT      = rk_intermediate_split_first(F_VISC_HEAT,step_num)
real3 DF_VISC_FORCVEC  = rk_intermediate_split_first(F_VISC_FORCVEC,step_num)
real3 DF_BVEC          = rk_intermediate_split_first(F_BVEC,step_num)
real3 DF_JVEC          = rk_intermediate_split_first(F_JVEC,step_num)
real3 DF_AVEC          = rk_intermediate_split_first(F_AVEC,step_num)
real3 DF_JXBVEC        = rk_intermediate_split_first(F_JXBVEC,step_num)
real3 DF__ADV_DERVEC   = rk_intermediate_split_first(F__ADV_DERVEC,step_num)
real  DF_NRHO          = rk_intermediate_split_first(F_NRHO,step_num)
real  DF_SS            = rk_intermediate_split_first(F_SS,step_num)
real  DF_TT            = rk_intermediate_split_first(F_TT,step_num)
real  DF_ETH           = rk_intermediate_split_first(F_ETH,step_num)
real  DF_RUN_AVER      = rk_intermediate_split_first(F_RUN_AVER,step_num)
real DF_PHIUU         = rk_intermediate_split_first(F_PHIUU,step_num)
real DF_SS_RUN_AVER    = rk_intermediate_split_first(F_SS_RUN_AVER,step_num)
real DF_RHO            = rk_intermediate_split_first(F_RHO,step_num)
real DF_RHON            = rk_intermediate_split_first(F_RHON,step_num)
real3 DF_DUST_VELOCITY[ndustspec]
real  DF_DUST_DENSITY[ndustspec]
real  DF_DUST_MASS[ndustspec]
real  DF_DUST_ICE_MASS[ndustspec]
real3 DF_IAAE__MOD__DISP_CURRENT = rk_intermediate_split_first(F_AAE,step_num)

real DF_LAMRA = rk_intermediate_split_first(F_LAMRA,step_num)
if(ldustvelocity)
{
	for dustspec in 0:ndustspec
	{
		DF_DUST_VELOCITY[dustspec] = rk_intermediate_split_first(F_DUST_VELOCITY[dustspec],step_num)
	}
}
real DF_ICC__MOD__CDATA[npscalar]
if(lpscalar)
{
	for pscalar in 0:npscalar
	{
		DF_ICC__MOD__CDATA[pscalar] = rk_intermediate_split_first(F_CVEC[pscalar],step_num)
	}
}
if(ldustdensity)
{
	for dustspec in 0:ndustspec
	{
		DF_DUST_DENSITY[dustspec]  = rk_intermediate_split_first(F_DUST_DENSITY[dustspec],step_num) 
		DF_DUST_MASS[dustspec]     = rk_intermediate_split_first(F_DUST_MASS[dustspec],step_num) 
		DF_DUST_ICE_MASS[dustspec] = rk_intermediate_split_first(F_DUST_ICE_MASS[dustspec],step_num) 
	}
}
real3 DF_UNVEC = rk_intermediate_split_first(F_UNVEC,step_num)
real DF_CHEMISTRY_SPECIES[nchemspec]
if(lchemistry)
{
	for i in 0:nchemspec
	{
		DF_CHEMISTRY_SPECIES[i] = rk_intermediate_split_first(F_CHEMISTRY_SPECIES[i],step_num)
	}
}
real DF_CHEMISTRY_REACTIONS[nchemspec]
real DF_ECR = rk_intermediate_split_first(F_ECR,step_num)
real3 DF_FCRVEC = rk_intermediate_split_first(F_FCRVEC,step_num)
#define DF_IFCRX__MOD__CDATA DF_FCRVEC
real DF_XX_CHIRAL = rk_intermediate_split_first(F_XX_CHIRAL,step_num)
real DF_YY_CHIRAL = rk_intermediate_split_first(F_YY_CHIRAL,step_num)
real DF_ZZ_CHIRAL = rk_intermediate_split_first(F_ZZ_CHIRAL,step_num)

DF_SIGMA = rk_intermediate_split_first(F_SIGMA,step_num)
#define DF_LNTT DF_TT
#define DF_LNRHO DF_RHO
#define DF_LNRHON DF_RHON
#define DF_UU DF_UVEC
#define DF_UUN DF_UNVEC


#define DF_UX DF_UU.x
#define DF_UY DF_UU.y
#define DF_UZ DF_UU.z

#define DF_UNX DF_UUN.x
#define DF_UNY DF_UUN.y
#define DF_UNZ DF_UUN.z

#define DF_AX DF_AA.x
#define DF_AY DF_AA.y
#define DF_AZ DF_AA.z
#define DF_AA DF_AVEC
#define AC_0 (0)
real DF_STRESS_0 = 0.0
real DF_STRESS_1 = 0.0
real DF_STRESS_2 = 0.0
real DF_STRESS_3 = 0.0
real DF_STRESS_4 = 0.0
real DF_STRESS_5 = 0.0


#if LAXIONSU2BACK 
real DF_AXI_PSI    = rk_intermediate_split_first(F_AXI_PSI,step_num)
real DF_AXI_PSIDOT = rk_intermediate_split_first(F_AXI_PSIDOT,step_num)
real DF_AXI_IMPSI  = rk_intermediate_split_first(F_AXI_IMPSI,step_num)
real DF_AXI_IMPSIDOT  = rk_intermediate_split_first(F_AXI_IMPSIDOT,step_num)

real DF_AXI_TR    = rk_intermediate_split_first(F_AXI_TR,step_num)
real DF_AXI_TRDOT = rk_intermediate_split_first(F_AXI_TRDOT,step_num)
real DF_AXI_IMTR    = rk_intermediate_split_first(F_AXI_IMTR,step_num)
real DF_AXI_IMTRDOT = rk_intermediate_split_first(F_AXI_IMTRDOT,step_num)

real DF_AXI_TL    = rk_intermediate_split_first(F_AXI_TL,step_num)
real DF_AXI_TLDOT = rk_intermediate_split_first(F_AXI_TLDOT,step_num)
real DF_AXI_IMTL    = rk_intermediate_split_first(F_AXI_IMTL,step_num)
real DF_AXI_IMTLDOT = rk_intermediate_split_first(F_AXI_IMTLDOT,step_num)

real DF_AXI_PSIL    = rk_intermediate_split_first(F_AXI_PSIL,step_num)
real DF_AXI_PSILDOT = rk_intermediate_split_first(F_AXI_PSILDOT,step_num)
real DF_AXI_IMPSIL    = rk_intermediate_split_first(F_AXI_IMPSIL,step_num)
real DF_AXI_IMPSILDOT = rk_intermediate_split_first(F_AXI_IMPSILDOT,step_num)

real DF_AXI_UR      = rk_intermediate_split_first(F_AXI_UR,step_num)
real DF_AXI_URDOT   = rk_intermediate_split_first(F_AXI_URDOT,step_num)
real DF_AXI_IMUR    = rk_intermediate_split_first(F_AXI_IMUR,step_num)
real DF_AXI_IMURDOT = rk_intermediate_split_first(F_AXI_IMURDOT,step_num)

real DF_AXI_UL      = rk_intermediate_split_first(F_AXI_UL,step_num)
real DF_AXI_ULDOT   = rk_intermediate_split_first(F_AXI_ULDOT,step_num)
real DF_AXI_IMUL    = rk_intermediate_split_first(F_AXI_IMUL,step_num)
real DF_AXI_IMULDOT = rk_intermediate_split_first(F_AXI_IMULDOT,step_num)
#endif

#if LAXIONU1BACK 
real DF_AXI_AR      = rk_intermediate_split_first(F_AXI_AR,step_num)
real DF_AXI_ARDOT   = rk_intermediate_split_first(F_AXI_ARDOT,step_num)
real DF_AXI_IMAR    = rk_intermediate_split_first(F_AXI_IMAR,step_num)
real DF_AXI_IMARDOT = rk_intermediate_split_first(F_AXI_IMARDOT,step_num)

real DF_AXI_AL      = rk_intermediate_split_first(F_AXI_AL,step_num)
real DF_AXI_ALDOT   = rk_intermediate_split_first(F_AXI_ALDOT,step_num)
real DF_AXI_IMAL    = rk_intermediate_split_first(F_AXI_IMAL,step_num)
real DF_AXI_IMALDOT = rk_intermediate_split_first(F_AXI_IMALDOT,step_num)
#endif



real DF_GAMMA = rk_intermediate_split_first(F_GAMMA,step_num)
real DF_A0    = rk_intermediate_split_first(F_A0,step_num)
real DF_RHOE  = rk_intermediate_split_first(F_RHOE,step_num)
real3 DF_EVEC          = rk_intermediate_split_first(F_EVEC,step_num)
real  DF_DIVA_NAME     = rk_intermediate_split_first(F_DIVA_NAME,step_num)
#define DF_EX DF_EVEC.x
#define DF_EY DF_EVEC.y
#define DF_EZ DF_EVEC.z

#if LBACKREACT_INFL
real DF_INFL_PHI  = rk_intermediate_split_first(F_INFL_PHI,step_num)
real DF_INFL_DPHI = rk_intermediate_split_first(F_INFL_DPHI,step_num)
#endif

#if LKLEIN_GORDON
//For klein gordon
real DF_PHI  = rk_intermediate_split_first(F_PHI,step_num)
real DF_DPHI = rk_intermediate_split_first(F_DPHI,step_num)
real DF_PSI  = rk_intermediate_split_first(F_PSI,step_num)
real DF_DPSI  = rk_intermediate_split_first(F_DPSI,step_num)

#define DF_PHI_UP_RE DF_PHI
real DF_PHI_UP_IM = rk_intermediate_split_first(F_PHI_UP_IM,step_num)
real DF_PHI_DOWN_RE = rk_intermediate_split_first(F_PHI_DOWN_RE,step_num)
real DF_PHI_DOWN_IM = rk_intermediate_split_first(F_PHI_DOWN_IM,step_num)

#define DF_DPHI_UP_RE DF_DPHI
real DF_DPHI_UP_IM = rk_intermediate_split_first(F_DPHI_UP_IM,step_num)
real DF_DPHI_DOWN_RE = rk_intermediate_split_first(F_DPHI_DOWN_RE,step_num)
real DF_DPHI_DOWN_IM = rk_intermediate_split_first(F_DPHI_DOWN_IM,step_num)
#endif

real3 DF_AXTESTVEC = rk_intermediate_split_first(F_AXTESVEC,step_num)

real DF_MU5 = rk_intermediate_split_first(F_MU5,step_num)
real DF_MUS = rk_intermediate_split_first(F_MUS,step_num)

real3 DF_UXVEC = rk_intermediate_split_first(F_UXVEC,step_num)
real3 DF_UXSVEC = rk_intermediate_split_first(F_UXSVEC,step_num)
real3 DF_OXVEC = rk_intermediate_split_first(F_OXVEC,step_num)
real3 DF_OXSVEC = rk_intermediate_split_first(F_OXSVEC,step_num)

real3 DF_BXVEC = rk_intermediate_split_first(F_BXVEC,step_num)
real3 DF_JXVEC = rk_intermediate_split_first(F_JXVEC,step_num)

#define DF_AXTESVEC DF_AXTESTVEC

real DF_IPOLY__MOD__CDATA[6]
if(lpolymer)
{
	for i in 0:6 {DF_IPOLY__MOD__CDATA[i] = rk_intermediate_split_first(F_POLY[i],step_num)}
}

dt1_max__mod__cdata = 0.0

const int AC_itsub__mod__cdata  = step_num+1
#if LDUSTDENSITY
reac_dust__mod__cdata = 0.0
#endif

const bool AC_lsubstepping_in_time__mod__cdata = false

real  DF_UU_SPHR       = 0.0
real  DF_UU_SPHT       = 0.0
real  DF_UU_SPHP       = 0.0
real  DF_BB_SPHR       = 0.0
real  DF_BB_SPHT       = 0.0
real  DF_BB_SPHP       = 0.0
real DF_LNCC = rk_intermediate_split_first(F_LNCC,step_num)
#if LZ4C
real DF_CHI = rk_intermediate_split_first(F_CHI,step_num)
real DF_KH = rk_intermediate_split_first(F_KH,step_num)
real DF_TH = rk_intermediate_split_first(F_TH,step_num)
real DF_ALP = rk_intermediate_split_first(F_ALP,step_num)
real DF_GT[6]
DF_GT[0] = rk_intermediate_split_first(F_GT_1,step_num)
DF_GT[1] = rk_intermediate_split_first(F_GT_2,step_num)
DF_GT[2] = rk_intermediate_split_first(F_GT_3,step_num)
DF_GT[3] = rk_intermediate_split_first(F_GT_4,step_num)
DF_GT[4] = rk_intermediate_split_first(F_GT_5,step_num)
DF_GT[5] = rk_intermediate_split_first(F_GT_6,step_num)
real DF_AT[6]
DF_AT[0] = rk_intermediate_split_first(F_AT_1,step_num)
DF_AT[1] = rk_intermediate_split_first(F_AT_2,step_num)
DF_AT[2] = rk_intermediate_split_first(F_AT_3,step_num)
DF_AT[3] = rk_intermediate_split_first(F_AT_4,step_num)
DF_AT[4] = rk_intermediate_split_first(F_AT_5,step_num)
DF_AT[5] = rk_intermediate_split_first(F_AT_6,step_num)
real3 DF_GAMVEC = rk_intermediate_split_first(F_GAMVEC,step_num)
real3 DF_BETAVEC = rk_intermediate_split_first(F_BETAVEC,step_num)
#endif
real3 DF_QQ = rk_intermediate_split_first(F_QQ,step_num)
#define DF_IQQ__MOD__CDATA DF_QQ
#define DF_QVEC DF_QQ
#define DF_QQX DF_QQ.x
#define DF_QQY DF_QQ.y
#define DF_QQZ DF_QQ.z
#define DF_QX DF_QQ.x
#define DF_QY DF_QQ.y
#define DF_QZ DF_QQ.z
real3 DF_WW1 = rk_intermediate_split_first(F_WW1,step_num)
#define DF_IWW1__MOD__CDATA DF_WW1
#define DF_WW1VEC DF_WW1
#define DF_WW1X DF_WW1.x
#define DF_WW1Y DF_WW1.y
#define DF_WW1Z DF_WW1.z
real3 DF_WW2 = rk_intermediate_split_first(F_WW2,step_num)
#define DF_IWW2__MOD__CDATA DF_WW2
#define DF_WW2VEC DF_WW2
#define DF_WW2X DF_WW2.x
#define DF_WW2Y DF_WW2.y
#define DF_WW2Z DF_WW2.z
real3 DF_WW3 = rk_intermediate_split_first(F_WW3,step_num)
#define DF_IWW3__MOD__CDATA DF_WW3
#define DF_WW3VEC DF_WW3
#define DF_WW3X DF_WW3.x
#define DF_WW3Y DF_WW3.y
#define DF_WW3Z DF_WW3.z
#if LELECTROWEAKSU2
real3 DF_DWW1 = rk_intermediate_split_first(F_DWW1,step_num)
#define DF_IDWW1__MOD__ELECTROWEAKSU2 DF_DWW1
#define DF_DWW1VEC DF_DWW1
#define DF_DWW1X DF_DWW1.x
#define DF_DWW1Y DF_DWW1.y
#define DF_DWW1Z DF_DWW1.z
#endif
#if LELECTROWEAKSU2
real3 DF_DWW2 = rk_intermediate_split_first(F_DWW2,step_num)
#define DF_IDWW2__MOD__ELECTROWEAKSU2 DF_DWW2
#define DF_DWW2VEC DF_DWW2
#define DF_DWW2X DF_DWW2.x
#define DF_DWW2Y DF_DWW2.y
#define DF_DWW2Z DF_DWW2.z
#endif
#if LELECTROWEAKSU2
real3 DF_DWW3 = rk_intermediate_split_first(F_DWW3,step_num)
#define DF_IDWW3__MOD__ELECTROWEAKSU2 DF_DWW3
#define DF_DWW3VEC DF_DWW3
#define DF_DWW3X DF_DWW3.x
#define DF_DWW3Y DF_DWW3.y
#define DF_DWW3Z DF_DWW3.z
#endif
#if LELECTROWEAKSU2
real3 DF_GAMMAW = rk_intermediate_split_first(F_GAMMAW,step_num)
#define DF_IGAMMAW__MOD__ELECTROWEAKSU2 DF_GAMMAW
#define DF_GAMMAVEC DF_GAMMAW
#define DF_GAMMAWX DF_GAMMAW.x
#define DF_GAMMAWY DF_GAMMAW.y
#define DF_GAMMAWZ DF_GAMMAW.z
#endif
#if LELECTROWEAKSU2
real3 DF_WW1DDOT = value(F_WW1DDOT)
#define DF_IWW1DDOT__MOD__ELECTROWEAKSU2 DF_WW1DDOT
#define DF_WW1DDOVEC DF_WW1DDOT
#define DF_WW1DDOTX DF_WW1DDOT.x
#define DF_WW1DDOTY DF_WW1DDOT.y
#define DF_WW1DDOTZ DF_WW1DDOT.z
#endif
#if LELECTROWEAKSU2
real3 DF_WW2DDOT = value(F_WW2DDOT)
#define DF_IWW2DDOT__MOD__ELECTROWEAKSU2 DF_WW2DDOT
#define DF_WW2DDOVEC DF_WW2DDOT
#define DF_WW2DDOTX DF_WW2DDOT.x
#define DF_WW2DDOTY DF_WW2DDOT.y
#define DF_WW2DDOTZ DF_WW2DDOT.z
#endif
#if LELECTROWEAKSU2
real3 DF_WW3DDOT = value(F_WW3DDOT)
#define DF_IWW3DDOT__MOD__ELECTROWEAKSU2 DF_WW3DDOT
#define DF_WW3DDOVEC DF_WW3DDOT
#define DF_WW3DDOTX DF_WW3DDOT.x
#define DF_WW3DDOTY DF_WW3DDOT.y
#define DF_WW3DDOTZ DF_WW3DDOT.z
#endif
#if LELECTROWEAKSU2
real3 DF_DIVDOTW = value(F_DIVDOTW)
#define DF_IDIVDOTW__MOD__ELECTROWEAKSU2 DF_DIVDOTW
#define DF_DIVDOTVEC DF_DIVDOTW
#define DF_DIVDOTWX DF_DIVDOTW.x
#define DF_DIVDOTWY DF_DIVDOTW.y
#define DF_DIVDOTWZ DF_DIVDOTW.z
#endif
real DF_JBT = value(F_JBT)
real DF_J2T = value(F_J2T)
#if Lmagnetic_MODULE
real DF_DIVA = value(F_DIVA)
#endif
real3 DF_UXB = value(F_UXB)
#define DF_IUXB__MOD__CDATA DF_UXB
#define DF_UXBVEC DF_UXB
#define DF_UXBX DF_UXB.x
#define DF_UXBY DF_UXB.y
#define DF_UXBZ DF_UXB.z
real3 DF_UGB = value(F_UGB)
#define DF_IUGB__MOD__CDATA DF_UGB
#define DF_UGBVEC DF_UGB
#define DF_UGBX DF_UGB.x
#define DF_UGBY DF_UGB.y
#define DF_UGBZ DF_UGB.z
real3 DF_BGU = value(F_BGU)
#define DF_IBGU__MOD__CDATA DF_BGU
#define DF_BGUVEC DF_BGU
#define DF_BGUX DF_BGU.x
#define DF_BGUY DF_BGU.y
#define DF_BGUZ DF_BGU.z
#if Lmagnetic_MODULE
real3 DF_CURLB = value(F_CURLB)
#define DF_ICURLB__MOD__MAGNETIC DF_CURLB
#define DF_CURLBVEC DF_CURLB
#define DF_CURLBX DF_CURLB.x
#define DF_CURLBY DF_CURLB.y
#define DF_CURLBZ DF_CURLB.z
#endif
real3 DF_BDIVU = value(F_BDIVU)
#define DF_IBDIVU__MOD__CDATA DF_BDIVU
#define DF_BDIVUVEC DF_BDIVU
#define DF_BDIVUX DF_BDIVU.x
#define DF_BDIVUY DF_BDIVU.y
#define DF_BDIVUZ DF_BDIVU.z
#if Lchemistry_simple_MODULE
real DF_REAC_CO = value(F_REAC_CO)
#endif
#if LAXIONU1BACK
real DF_AXI_JR = rk_intermediate_split_first(F_AXI_JR,step_num)
#endif
#if LAXIONU1BACK
real DF_AXI_IMJR = rk_intermediate_split_first(F_AXI_IMJR,step_num)
#endif
#if LAXIONU1BACK
real DF_AXI_JL = rk_intermediate_split_first(F_AXI_JL,step_num)
#endif
#if LAXIONU1BACK
real DF_AXI_IMJL = rk_intermediate_split_first(F_AXI_IMJL,step_num)
#endif
// @auto-field-declarations: fortran-parser adds missing fields above this line
#if LDEBUG_OUTPUT_TIMES
real DF_SPECIAL = rk_intermediate_split_first(F_SPECIAL,step_num)
#define DF_ISPECIAL__MOD__DEBUG_OUTPUT_TIMES DF_SPECIAL
#endif
