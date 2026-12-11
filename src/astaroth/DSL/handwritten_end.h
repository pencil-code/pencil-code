#if LPARTICLES_DUST
#if LPARTICLES_NBODY
#else
//Back-reaction of the drag force on the gas
DF_UU.x += AC_par_dep[0][vertexIdx.x][vertexIdx.y][vertexIdx.z]
DF_UU.y += AC_par_dep[1][vertexIdx.x][vertexIdx.y][vertexIdx.z]
DF_UU.z += AC_par_dep[2][vertexIdx.x][vertexIdx.y][vertexIdx.z]
#endif
#endif
#include "../freeze_df.h"
#if LELECTROWEAKSU2
  if(AC_iww1ddot__mod__electroweaksu2 != 0) write(F_WW1DDOT, DF_WW1DDOT)
#endif
#if LELECTROWEAKSU2
  if(AC_iww2ddot__mod__electroweaksu2 != 0) write(F_WW2DDOT, DF_WW2DDOT)
#endif
#if LELECTROWEAKSU2
  if(AC_iww3ddot__mod__electroweaksu2 != 0) write(F_WW3DDOT, DF_WW3DDOT)
#endif
#if LELECTROWEAKSU2
  if(AC_idivdotw__mod__electroweaksu2 != 0) write(F_DIVDOTW, DF_DIVDOTW)
#endif
// @auto-aux-writeback: fortran-parser adds write-backs of auxiliaries written in the rhs above this line
// The second condition is to make sure that kernels optimized for substeps which are not used become empty.
 if(!AC_lsubstepping_in_time__mod__cdata && step_num < AC_num_substeps__mod__cdata)
 {
#if Lhydro_MODULE
   if(AC_iuu_sphr__mod__hydro != 0)
   {
	   write(F_UU_SPHVEC,real3(DF_UU_SPHR,DF_UU_SPHT,DF_UU_SPHP))
   }
#endif
#if Lmagnetic_MODULE
   if(AC_ibb_sphr__mod__magnetic != 0)
   {
	   write(F_BB_SPHVEC,real3(DF_BB_SPHR,DF_BB_SPHT,DF_BB_SPHP))
   }
#endif
   if(lcourant_dt)
   {

    	if (AC_iuu__mod__cdata != 0 && !lhydro_kinematic)    
        {
        	write( F_UVEC,  rk_intermediate(F_UVEC , DF_UU,  step_num, AC_dt__mod__cdata) )
        }
        if (AC_iuun__mod__cdata != 0)   write( F_UUN,  rk_intermediate(F_UUN , DF_UUN,  step_num, AC_dt__mod__cdata) )

    	if ((AC_ilnrho__mod__cdata + AC_irho__mod__cdata) != 0)  write(F_RHO, rk_intermediate(F_RHO, DF_RHO, step_num, AC_dt__mod__cdata) )
          if ((AC_ilnrhon__mod__cdata + AC_irhon__mod__cdata) != 0)  write(F_RHON, rk_intermediate(F_RHON, DF_RHON, step_num, AC_dt__mod__cdata) )
    	if (AC_iss__mod__cdata != 0)  write( F_SS,  rk_intermediate(F_SS, DF_SS,  step_num, AC_dt__mod__cdata) )
    	if (AC_iaa__mod__cdata != 0) write( F_AVEC,  rk_intermediate(F_AVEC , DF_AA,  step_num, AC_dt__mod__cdata) )
          if(lbfield) write(F_BVEC, rk_intermediate(F_BVEC, DF_BVEC,step_num,AC_dt__mod__cdata))
#  if LGRAVITATIONAL_WAVES_HTXK
          if (AC_lfirst__mod__cdata && !AC_lsplit_gw_rhs_from_rest_on_gpu__mod__gravitational_waves_htxk)
          {
          	write(F_STRESS_0,DF_STRESS_0)
          	write(F_STRESS_1,DF_STRESS_1)
          	write(F_STRESS_2,DF_STRESS_2)
          	write(F_STRESS_3,DF_STRESS_3)
          	write(F_STRESS_4,DF_STRESS_4)
          	write(F_STRESS_5,DF_STRESS_5)
          }
#  endif

          if (AC_llast__mod__cdata)
          {
	      if(AC_lcoarse__mod__cdata)
	      {
	        dt1_max__mod__cdata  = pc_coarse_skip_point() ? 0.0 : dt1_max__mod__cdata
	      }
              if(AC_lsingle_precision_timestep__mod__gpu)
              {
          	reduce_max((float)dt1_max__mod__cdata,AC_dt1_max_single_precision)
              }
              else
              {
          	reduce_max(dt1_max__mod__cdata,AC_dt1_max)
              }
          }
#  if LCHIRAL
    	if (AC_ixx_chiral__mod__chiral != 0) write(F_XX_CHIRAL,rk_intermediate(F_XX_CHIRAL, DF_XX_CHIRAL,  step_num, AC_dt__mod__cdata) )
    	if (AC_iyy_chiral__mod__chiral != 0) write(F_YY_CHIRAL,rk_intermediate(F_YY_CHIRAL, DF_YY_CHIRAL,  step_num, AC_dt__mod__cdata) )
    	if (AC_izz_chiral__mod__chiral != 0) write(F_ZZ_CHIRAL,rk_intermediate(F_ZZ_CHIRAL, DF_ZZ_CHIRAL,  step_num, AC_dt__mod__cdata) )
#  endif
          if (AC_iecr__mod__cdata != 0) write(F_ECR,rk_intermediate(F_ECR,DF_ECR,step_num,AC_dt__mod__cdata))
          if (AC_ifcr__mod__cdata != 0) write(F_FCRVEC,rk_intermediate(F_FCRVEC,DF_FCRVEC,step_num,AC_dt__mod__cdata))
    	if (AC_itt__mod__cdata != 0 || AC_ilntt__mod__cdata != 0)  write( F_TT,  rk_intermediate(F_TT, DF_TT, step_num,AC_dt__mod__cdata))
          if(lchemistry)
          {
          	for i in 0:nchemspec
          	{
          		write(F_CHEMISTRY_SPECIES[i],rk_intermediate(F_CHEMISTRY_SPECIES[i],DF_CHEMISTRY_SPECIES[i],step_num,AC_dt__mod__cdata))
          	}
          }
          if(ldustvelocity)
          {
          	for i in 0:ndustspec
          	{
          		write(F_DUST_VELOCITY[i],rk_intermediate(F_DUST_VELOCITY[i],DF_DUST_VELOCITY[i],step_num,AC_dt__mod__cdata))
          	}
          }
          if(ldustdensity)
          {
          	for i in 0:ndustspec
          	{
          		write(F_DUST_DENSITY[i],rk_intermediate(F_DUST_DENSITY[i],DF_DUST_DENSITY[i],step_num,AC_dt__mod__cdata))
          	}
          }
#  if LALPHADISK
          write(F_SIGMA,rk_intermediate(F_SIGMA,DF_SIGMA,step_num,AC_dt__mod__cdata))
#  endif
#  if LAXIONSU2BACK
          if(AC_iaxi_psi__mod__axionsu2back != 0)    write(F_AXI_PSI     ,rk_intermediate(F_AXI_PSI    ,DF_AXI_PSI   ,step_num,AC_dt__mod__cdata)) 
          if(AC_iaxi_psidot__mod__axionsu2back != 0) write(F_AXI_PSIDOT  ,rk_intermediate(F_AXI_PSIDOT ,DF_AXI_PSIDOT,step_num,AC_dt__mod__cdata)) 
          if(AC_iaxi_impsi__mod__axionsu2back != 0)    write(F_AXI_IMPSI   , rk_intermediate(F_AXI_IMPSI    ,DF_AXI_IMPSI    ,step_num,AC_dt__mod__cdata)) 
          if(AC_iaxi_impsidot__mod__axionsu2back != 0) write(F_AXI_IMPSIDOT, rk_intermediate(F_AXI_IMPSIDOT ,DF_AXI_IMPSIDOT ,step_num,AC_dt__mod__cdata))  

          if(AC_iaxi_tr__mod__axionsu2back != 0)     write(F_AXI_TR      ,rk_intermediate(F_AXI_TR     ,DF_AXI_TR    ,step_num,AC_dt__mod__cdata)) 
          if(AC_iaxi_trdot__mod__axionsu2back != 0)  write(F_AXI_TRDOT   ,rk_intermediate(F_AXI_TRDOT  ,DF_AXI_TRDOT ,step_num,AC_dt__mod__cdata)) 
          if(AC_iaxi_imtr__mod__axionsu2back != 0)     write(F_AXI_IMTR    , rk_intermediate(F_AXI_IMTR     ,DF_AXI_IMTR     ,step_num,AC_dt__mod__cdata)) 
          if(AC_iaxi_imtrdot__mod__axionsu2back != 0)  write(F_AXI_IMTRDOT , rk_intermediate(F_AXI_IMTRDOT  ,DF_AXI_IMTRDOT  ,step_num,AC_dt__mod__cdata)) 
          
          if(AC_iaxi_tl__mod__axionsu2back != 0)        write(F_AXI_TL        , rk_intermediate(F_AXI_TL       ,DF_AXI_TL       ,step_num,AC_dt__mod__cdata)) 
          if(AC_iaxi_tldot__mod__axionsu2back != 0)     write(F_AXI_TLDOT     , rk_intermediate(F_AXI_TLDOT    ,DF_AXI_TLDOT    ,step_num,AC_dt__mod__cdata))
          if(AC_iaxi_imtl__mod__axionsu2back != 0)      write(F_AXI_IMTL      , rk_intermediate(F_AXI_IMTL     ,DF_AXI_IMTL     ,step_num,AC_dt__mod__cdata))
          if(AC_iaxi_imtldot__mod__axionsu2back != 0)   write(F_AXI_IMTLDOT   , rk_intermediate(F_AXI_IMTLDOT  ,DF_AXI_IMTLDOT  ,step_num,AC_dt__mod__cdata))

          if(AC_iaxi_psil__mod__axionsu2back != 0)      write(F_AXI_PSIL      , rk_intermediate(F_AXI_PSIL     ,DF_AXI_PSIL     ,step_num,AC_dt__mod__cdata))      
          if(AC_iaxi_psildot__mod__axionsu2back != 0)   write(F_AXI_PSILDOT   , rk_intermediate(F_AXI_PSILDOT  ,DF_AXI_PSILDOT  ,step_num,AC_dt__mod__cdata))
          if(AC_iaxi_impsil__mod__axionsu2back != 0)    write(F_AXI_IMPSIL    , rk_intermediate(F_AXI_IMPSIL   ,DF_AXI_IMPSIL   ,step_num,AC_dt__mod__cdata))  
          if(AC_iaxi_impsildot__mod__axionsu2back != 0) write(F_AXI_IMPSILDOT , rk_intermediate(F_AXI_IMPSILDOT,DF_AXI_IMPSILDOT,step_num,AC_dt__mod__cdata))

	  if(AC_iaxi_ur__mod__axionsu2back != 0)      write(F_AXI_UR   , rk_intermediate(F_AXI_UR   ,DF_AXI_UR   ,step_num,AC_dt__mod__cdata))
	  if(AC_iaxi_urdot__mod__axionsu2back != 0)   write(F_AXI_URDOT, rk_intermediate(F_AXI_URDOT,DF_AXI_URDOT,step_num,AC_dt__mod__cdata))
	  if(AC_iaxi_imur__mod__axionsu2back != 0)    write(F_AXI_IMUR   , rk_intermediate(F_AXI_IMUR   ,DF_AXI_IMUR   ,step_num,AC_dt__mod__cdata))
	  if(AC_iaxi_imurdot__mod__axionsu2back != 0) write(F_AXI_IMURDOT, rk_intermediate(F_AXI_IMURDOT,DF_AXI_IMURDOT,step_num,AC_dt__mod__cdata))
	  if(AC_iaxi_ul__mod__axionsu2back != 0)      write(F_AXI_UL   , rk_intermediate(F_AXI_UL   ,DF_AXI_UR   ,step_num,AC_dt__mod__cdata))
	  if(AC_iaxi_uldot__mod__axionsu2back != 0)   write(F_AXI_ULDOT, rk_intermediate(F_AXI_ULDOT,DF_AXI_URDOT,step_num,AC_dt__mod__cdata))
	  if(AC_iaxi_imul__mod__axionsu2back != 0)    write(F_AXI_IMUL   , rk_intermediate(F_AXI_IMUL   ,DF_AXI_IMUL   ,step_num,AC_dt__mod__cdata))
	  if(AC_iaxi_imuldot__mod__axionsu2back != 0) write(F_AXI_IMULDOT, rk_intermediate(F_AXI_IMULDOT,DF_AXI_IMULDOT,step_num,AC_dt__mod__cdata))

#  endif

#  if LAXIONU1BACK
          if(AC_iaxi_ar__mod__axionu1back != 0)    write(F_AXI_AR   , rk_intermediate(F_AXI_AR   ,DF_AXI_AR   ,step_num,AC_dt__mod__cdata))
          if(AC_iaxi_ardot__mod__axionu1back != 0) write(F_AXI_ARDOT, rk_intermediate(F_AXI_ARDOT,DF_AXI_ARDOT,step_num,AC_dt__mod__cdata))
          if(AC_iaxi_al__mod__axionu1back != 0)    write(F_AXI_AL   , rk_intermediate(F_AXI_AL   ,DF_AXI_AL   ,step_num,AC_dt__mod__cdata))
          if(AC_iaxi_aldot__mod__axionu1back != 0) write(F_AXI_ALDOT, rk_intermediate(F_AXI_ALDOT,DF_AXI_ALDOT,step_num,AC_dt__mod__cdata))

          if(AC_iaxi_imar__mod__axionu1back != 0)    write(F_AXI_IMAR   , rk_intermediate(F_AXI_IMAR   ,DF_AXI_IMAR   ,step_num,AC_dt__mod__cdata))
          if(AC_iaxi_imardot__mod__axionu1back != 0) write(F_AXI_IMARDOT, rk_intermediate(F_AXI_IMARDOT,DF_AXI_IMARDOT,step_num,AC_dt__mod__cdata))
          if(AC_iaxi_imal__mod__axionu1back != 0)    write(F_AXI_IMAL   , rk_intermediate(F_AXI_IMAL   ,DF_AXI_IMAL   ,step_num,AC_dt__mod__cdata))
          if(AC_iaxi_imaldot__mod__axionu1back != 0) write(F_AXI_IMALDOT, rk_intermediate(F_AXI_IMALDOT,DF_AXI_IMALDOT,step_num,AC_dt__mod__cdata))

#  endif

#  if LBACKREACT_INFL
          if(AC_iinfl_phi__mod__backreact_infl != 0)  write(F_INFL_PHI ,rk_intermediate(F_INFL_PHI ,DF_INFL_PHI ,step_num,AC_dt__mod__cdata))
          if(AC_iinfl_dphi__mod__backreact_infl != 0) write(F_INFL_DPHI,rk_intermediate(F_INFL_DPHI,DF_INFL_DPHI,step_num,AC_dt__mod__cdata))
#  endif

#  if LKLEIN_GORDON
          if(AC_iphi__mod__klein_gordon != 0)  write(F_PHI ,rk_intermediate(F_PHI ,DF_PHI ,step_num,AC_dt__mod__cdata))
          if(AC_idphi__mod__klein_gordon != 0) 
	  {
	     dphi_intermediate = rk_intermediate(F_DPHI,DF_DPHI,step_num,AC_dt__mod__cdata)
	     //Thermal noise, added in the last substep. It would naturally belong to twopass_solve_final,
	     //but there F_PHI holds the RK increment, not phi, so its stencil gives the wrong gradient.
	     //Hence it is done here and added to the increment so that rk_final adds exactly dt*zeta.
	     if(AC_llast__mod__cdata && AC_lthermal_noise__mod__klein_gordon)
	     {
		inv_r = AC_inv_r[vertexIdx.x-NGHOST]
		//lradial_ensemble runs on a cartesian grid with x as the radius (r1_mn is not set there)
		if(AC_lradial_ensemble__mod__klein_gordon)
		{
			r = AC_x__mod__cdata[vertexIdx.x]
			inv_r = r/(r*r+AC_tini__mod__cparam)
		}
		inv_dvol = inv_r*inv_r/(4*AC_REAL_PI*AC_dx__mod__cdata)
		zeta = box_muller_transform()*sqrt(2.0*AC_plasma_coupling_coeff__mod__klein_gordon*AC_noise_strength__mod__klein_gordon*inv_dvol/AC_dt__mod__cdata)
		//the first x-processor of every y-row of realizations contains the origin
		if(AC_domain_coordinates.x == 0 && AC_domain_coordinates.z == 0 && vertexIdx.x < AC_continuation_offset__mod__klein_gordon+NGHOST)
		{
			zeta = 0.
		}
		//rk_final is previous + beta*increment (previous + dt*beta*increment with cumulative df)
		if(AC_rk_cumulative_df)
		{
			dphi_intermediate += zeta/rk_beta(step_num)
		}
		else
		{
			dphi_intermediate += AC_dt__mod__cdata*zeta/rk_beta(step_num)
		}
		if(AC_lbubble_size_ode__mod__klein_gordon)
		{
			//gradient of phi at the beginning of the last substep (on CPUs: after the full step)
			real integrand = AC_dx__mod__cdata*zeta*ac_transformed_pencil_gphi.x
			if(AC_lradial_ensemble__mod__klein_gordon)
			{
				reduce_sum(integrand,AC_int_zeta_y)
			}
			else
			{
				reduce_sum(integrand,AC_int_zeta)
			}
		}
	     }
	     write(F_DPHI,dphi_intermediate)
	  }

          if(AC_iphi_up_im__mod__klein_gordon != 0)   write(F_PHI_UP_IM,rk_intermediate(F_PHI_UP_IM,DF_PHI_UP_IM,step_num,AC_dt__mod__cdata))
          if(AC_iphi_down_re__mod__klein_gordon != 0) write(F_PHI_DOWN_RE,rk_intermediate(F_PHI_DOWN_RE,DF_PHI_DOWN_RE,step_num,AC_dt__mod__cdata))
          if(AC_iphi_down_im__mod__klein_gordon != 0) write(F_PHI_DOWN_IM,rk_intermediate(F_PHI_DOWN_IM,DF_PHI_DOWN_IM,step_num,AC_dt__mod__cdata))

          if(AC_idphi_up_im__mod__klein_gordon != 0)   write(F_DPHI_UP_IM,rk_intermediate(F_DPHI_UP_IM,    DF_DPHI_UP_IM,step_num,AC_dt__mod__cdata))
          if(AC_idphi_down_re__mod__klein_gordon != 0) write(F_DPHI_DOWN_RE,rk_intermediate(F_DPHI_DOWN_RE,DF_DPHI_DOWN_RE,step_num,AC_dt__mod__cdata))
          if(AC_idphi_down_im__mod__klein_gordon != 0) write(F_DPHI_DOWN_IM,rk_intermediate(F_DPHI_DOWN_IM,DF_DPHI_DOWN_IM,step_num,AC_dt__mod__cdata))

          if(AC_ipsi__mod__klein_gordon != 0)  write(F_PSI ,rk_intermediate(F_PSI ,DF_PSI ,step_num,AC_dt__mod__cdata))
          if(AC_idpsi__mod__klein_gordon != 0) write(F_DPSI,rk_intermediate(F_DPSI,DF_DPSI,step_num,AC_dt__mod__cdata))
          if(AC_lbubble_size_ode__mod__klein_gordon)
	  {
		v = KG_WALL_VEL
		gamma = 1./sqrt(1-v*v)
		tension = AC_dx__mod__cdata*ac_transformed_pencil_gphi.x*ac_transformed_pencil_gphi.x/gamma
		if(AC_lradial_ensemble__mod__klein_gordon)
		{
			reduce_sum(tension,AC_bubble_tension_y)
		}
		else
		{
			reduce_sum(tension,AC_bubble_tension)
		}
	  }
#  endif

#  if LDISP_CURRENT
          if(AC_igamma__mod__disp_current != 0) write(F_GAMMA,rk_intermediate(F_GAMMA,DF_GAMMA,step_num,AC_dt__mod__cdata)) 
          if(AC_ia0__mod__disp_current != 0)    write(F_A0   ,rk_intermediate(F_A0   ,DF_A0   ,step_num,AC_dt__mod__cdata))
          if(AC_irhoe__mod__disp_current  != 0) write(F_RHOE ,rk_intermediate(F_RHOE ,DF_RHOE ,step_num,AC_dt__mod__cdata))
          if(AC_idiva_name__mod__disp_current  != 0) write(F_DIVA_NAME,rk_intermediate(F_DIVA_NAME,DF_DIVA_NAME,step_num,AC_dt__mod__cdata))
          if(AC_iex__mod__cdata != 0)    write(F_EVEC   ,rk_intermediate(F_EVEC   ,DF_EVEC   ,step_num,AC_dt__mod__cdata)) 
          if(AC_iaae__mod__disp_current != 0)    write(F_AAE,rk_intermediate(F_AAE,DF_IAAE__MOD__DISP_CURRENT ,step_num,AC_dt__mod__cdata)) 
#  endif
#  if LCHIRAL_MHD
          if(AC_imu5__mod__chiral_mhd != 0) write(F_MU5, rk_intermediate(F_MU5, DF_MU5, step_num,AC_dt__mod__cdata))
          if(AC_imus__mod__chiral_mhd != 0) write(F_MUS, rk_intermediate(F_MUS, DF_MUS, step_num,AC_dt__mod__cdata))
#  endif
          if(lpolymer)
          {
          	for i in 0:6
          	{
          		write(F_POLY[i],rk_intermediate(F_POLY[i],DF_IPOLY__MOD__CDATA[i],step_num,AC_dt__mod__cdata))
          	}
          }
#  if LADVECTIVE_GAUGE
          if(AC_ilamra__mod__advective_gauge != 0) write(F_LAMRA,rk_intermediate(F_LAMRA, DF_LAMRA, step_num,AC_dt__mod__cdata))
#  endif

          if(lpscalar)
          {
          	for i in 0:npscalar
          	{
          		write(F_CVEC[i],rk_intermediate(F_CVEC[i],DF_ICC__MOD__CDATA[i],step_num,AC_dt__mod__cdata))
          	}
          }
	  if(AC_iss_run_aver__mod__cdata != 0) write(F_SS_RUN_AVER,rk_intermediate(F_SS_RUN_AVER,DF_SS_RUN_AVER,step_num,AC_dt__mod__cdata))
          if(AC_ilncc__mod__cdata != 0) write(F_LNCC, rk_intermediate(F_LNCC,DF_LNCC,step_num,AC_dt__mod__cdata))
#if LDEBUG_OUTPUT_TIMES
          if(AC_ispecial__mod__debug_output_times != 0) write(F_SPECIAL, rk_intermediate(F_SPECIAL,DF_SPECIAL,step_num,AC_dt__mod__cdata))
#endif
#if LZ4C
          if(AC_ichi__mod__z4c != 0) write(F_CHI, rk_intermediate(F_CHI,DF_CHI,step_num,AC_dt__mod__cdata))
          if(AC_ikh__mod__z4c != 0) write(F_KH, rk_intermediate(F_KH,DF_KH,step_num,AC_dt__mod__cdata))
          if(AC_ith__mod__z4c != 0) write(F_TH, rk_intermediate(F_TH,DF_TH,step_num,AC_dt__mod__cdata))
          if(AC_ialp__mod__z4c != 0) write(F_ALP, rk_intermediate(F_ALP,DF_ALP,step_num,AC_dt__mod__cdata))
          if(AC_igt__mod__z4c[0] != 0) write(F_GT_1, rk_intermediate(F_GT_1,DF_GT[0],step_num,AC_dt__mod__cdata))
          if(AC_igt__mod__z4c[1] != 0) write(F_GT_2, rk_intermediate(F_GT_2,DF_GT[1],step_num,AC_dt__mod__cdata))
          if(AC_igt__mod__z4c[2] != 0) write(F_GT_3, rk_intermediate(F_GT_3,DF_GT[2],step_num,AC_dt__mod__cdata))
          if(AC_igt__mod__z4c[3] != 0) write(F_GT_4, rk_intermediate(F_GT_4,DF_GT[3],step_num,AC_dt__mod__cdata))
          if(AC_igt__mod__z4c[4] != 0) write(F_GT_5, rk_intermediate(F_GT_5,DF_GT[4],step_num,AC_dt__mod__cdata))
          if(AC_igt__mod__z4c[5] != 0) write(F_GT_6, rk_intermediate(F_GT_6,DF_GT[5],step_num,AC_dt__mod__cdata))
          if(AC_iat__mod__z4c[0] != 0) write(F_AT_1, rk_intermediate(F_AT_1,DF_AT[0],step_num,AC_dt__mod__cdata))
          if(AC_iat__mod__z4c[1] != 0) write(F_AT_2, rk_intermediate(F_AT_2,DF_AT[1],step_num,AC_dt__mod__cdata))
          if(AC_iat__mod__z4c[2] != 0) write(F_AT_3, rk_intermediate(F_AT_3,DF_AT[2],step_num,AC_dt__mod__cdata))
          if(AC_iat__mod__z4c[3] != 0) write(F_AT_4, rk_intermediate(F_AT_4,DF_AT[3],step_num,AC_dt__mod__cdata))
          if(AC_iat__mod__z4c[4] != 0) write(F_AT_5, rk_intermediate(F_AT_5,DF_AT[4],step_num,AC_dt__mod__cdata))
          if(AC_iat__mod__z4c[5] != 0) write(F_AT_6, rk_intermediate(F_AT_6,DF_AT[5],step_num,AC_dt__mod__cdata))
          if(AC_igam__mod__z4c.x != 0) write(F_GAMX, rk_intermediate(F_GAMX,DF_GAMVEC.x,step_num,AC_dt__mod__cdata))
          if(AC_igam__mod__z4c.y != 0) write(F_GAMY, rk_intermediate(F_GAMY,DF_GAMVEC.y,step_num,AC_dt__mod__cdata))
          if(AC_igam__mod__z4c.z != 0) write(F_GAMZ, rk_intermediate(F_GAMZ,DF_GAMVEC.z,step_num,AC_dt__mod__cdata))
          if(AC_ibeta__mod__z4c.x != 0) write(F_BETAX, rk_intermediate(F_BETAX,DF_BETAVEC.x,step_num,AC_dt__mod__cdata))
          if(AC_ibeta__mod__z4c.y != 0) write(F_BETAY, rk_intermediate(F_BETAY,DF_BETAVEC.y,step_num,AC_dt__mod__cdata))
          if(AC_ibeta__mod__z4c.z != 0) write(F_BETAZ, rk_intermediate(F_BETAZ,DF_BETAVEC.z,step_num,AC_dt__mod__cdata))
#endif
          if(AC_iqq__mod__cdata != 0) write(F_QQ, rk_intermediate(F_QQ,DF_QQ,step_num,AC_dt__mod__cdata))
          if(AC_iww1__mod__cdata != 0) write(F_WW1, rk_intermediate(F_WW1,DF_WW1,step_num,AC_dt__mod__cdata))
          if(AC_iww2__mod__cdata != 0) write(F_WW2, rk_intermediate(F_WW2,DF_WW2,step_num,AC_dt__mod__cdata))
          if(AC_iww3__mod__cdata != 0) write(F_WW3, rk_intermediate(F_WW3,DF_WW3,step_num,AC_dt__mod__cdata))
#if LELECTROWEAKSU2
          if(AC_idww1__mod__electroweaksu2 != 0) write(F_DWW1, rk_intermediate(F_DWW1,DF_DWW1,step_num,AC_dt__mod__cdata))
#endif
#if LELECTROWEAKSU2
          if(AC_idww2__mod__electroweaksu2 != 0) write(F_DWW2, rk_intermediate(F_DWW2,DF_DWW2,step_num,AC_dt__mod__cdata))
#endif
#if LELECTROWEAKSU2
          if(AC_idww3__mod__electroweaksu2 != 0) write(F_DWW3, rk_intermediate(F_DWW3,DF_DWW3,step_num,AC_dt__mod__cdata))
#endif
#if LELECTROWEAKSU2
          if(AC_igammaw__mod__electroweaksu2 != 0) write(F_GAMMAW, rk_intermediate(F_GAMMAW,DF_GAMMAW,step_num,AC_dt__mod__cdata))
#endif
#if LAXIONU1BACK
          if(AC_iaxi_jr__mod__axionu1back != 0) write(F_AXI_JR, rk_intermediate(F_AXI_JR,DF_AXI_JR,step_num,AC_dt__mod__cdata))
#endif
#if LAXIONU1BACK
          if(AC_iaxi_imjr__mod__axionu1back != 0) write(F_AXI_IMJR, rk_intermediate(F_AXI_IMJR,DF_AXI_IMJR,step_num,AC_dt__mod__cdata))
#endif
#if LAXIONU1BACK
          if(AC_iaxi_jl__mod__axionu1back != 0) write(F_AXI_JL, rk_intermediate(F_AXI_JL,DF_AXI_JL,step_num,AC_dt__mod__cdata))
#endif
#if LAXIONU1BACK
          if(AC_iaxi_imjl__mod__axionu1back != 0) write(F_AXI_IMJL, rk_intermediate(F_AXI_IMJL,DF_AXI_IMJL,step_num,AC_dt__mod__cdata))
#endif
// @auto-field-declarations: fortran-parser adds missing fields above this line
   }
   else
   {
   	maximum_error = 0.0 
   	if (AC_iuu__mod__cdata != 0) maximum_error = rkf4_update(DF_UU,step_num,AC_dt__mod__cdata,ERROR_UU,BETA_UU,F_UVEC,uux_initial_max,uuy_initial_max,uuz_initial_max,maximum_error,AC_dt_ratio__mod__cdata,AC_dt_epsi__mod__cdata)
   	if (AC_iaa__mod__cdata != 0) maximum_error = rkf4_update(DF_AA,step_num,AC_dt__mod__cdata,ERROR_AA,BETA_AA,F_AVEC,aax_initial_max,aay_initial_max,aaz_initial_max,maximum_error,AC_dt_ratio__mod__cdata,AC_dt_epsi__mod__cdata)
   	if ((AC_ilnrho__mod__cdata + AC_irho__mod__cdata) != 0) maximum_error = rkf4_update(DF_RHO,step_num,AC_dt__mod__cdata,ERROR_RHO,BETA_RHO,F_RHO,rho_initial_max,maximum_error,AC_dt_ratio__mod__cdata,AC_dt_epsi__mod__cdata)
   	if (AC_iss__mod__cdata != 0) maximum_error = rkf4_update(DF_SS,step_num,AC_dt__mod__cdata,ERROR_SS,BETA_SS,F_SS,ss_initial_max,maximum_error,AC_dt_ratio__mod__cdata,AC_dt_epsi__mod__cdata)
        if (AC_iecr__mod__cdata != 0) maximum_error = rkf4_update(DF_ECR,step_num,AC_dt__mod__cdata,ERROR_ECR,BETA_ECR,F_ECR,ecr_initial_max,maximum_error,AC_dt_ratio__mod__cdata,AC_dt_epsi__mod__cdata)
        if (AC_ifcr__mod__cdata != 0) maximum_error = rkf4_update(DF_FCRVEC,step_num,AC_dt__mod__cdata,ERROR_FCR,BETA_FCR,F_FCRVEC,fcrx_initial_max,fcry_initial_max,fcrz_initial_max,maximum_error,AC_dt_ratio__mod__cdata,AC_dt_epsi__mod__cdata)
   	if(AC_llast__mod__cdata) 
        {
        	if(AC_lsingle_precision_timestep__mod__gpu)
        	{
        		reduce_max((float)maximum_error,AC_maximum_error_single_precision)
        	}
        	else
        	{
        		reduce_max(maximum_error,AC_maximum_error)
        	}

        }
   }
//This is done either together with the rhss here or if this flag is false then in before boundary
#if LBACKREACT_INFL || LKLEIN_GORODON
   if(AC_lcombine_prep_ode_right_with_rhs) prep_ode_right()
#endif
 }

