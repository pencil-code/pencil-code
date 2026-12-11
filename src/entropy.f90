! $Id$
!
!  This module takes care of evolving the entropy.
!
!** AUTOMATIC CPARAM.INC GENERATION ****************************
! Declare (for generation of cparam.inc) the number of f array
! variables and auxiliary variables added by this module
!
! CPARAM logical, parameter :: lentropy = .true.
! CPARAM logical, parameter :: ltemperature = .false.
! CPARAM logical, parameter :: lthermal_energy = .false.
!
! MVAR CONTRIBUTION 1
! MAUX CONTRIBUTION 0
!
! PENCILS PROVIDED ugss; Ma2; fpres(3); uglnTT; sglnTT(3); transprhos !,dsdr
! PENCILS PROVIDED initss; initlnrho; uuadvec_gss; advec_cs2; cool_prof
!
!***************************************************************
module Energy
!
  use Cdata
  use Quiet
  use EquationOfState, only: rho0, lnrho0, cs0, cs20, cs2top, cs2bot
  use DensityMethods, only: putrho, putlnrho, getlnrho, getrho_s
  use Messages
!
  implicit none
!
  include 'energy.h'
  include 'eos_params.h'
!
  real :: entropy_floor = impossible, TT_floor = impossible
  real, dimension(ninit) :: radius_ss=0.1, radius_ss_x=1., ampl_ss=0.0
  real :: widthss=2*epsi, epsilon_ss=0.0,widthss_int=2*epsi,widthss_ext=2*epsi
  real :: luminosity=0.0, wheat=0.1, cool=0.0, cool1=0.0, cool2=0.0
  real :: wpres=0.1
  real :: zcool=0.0, zcool1=0.0, zcool2=0.0
  real :: rcool=0.0, rcool1=0.0, rcool2=0.0, ppcool=1.
  real :: wcool=0.1, wcool1=0.1, wcool2=0.1, deltaT=0.0, cs2cool2=0.0
  real :: rheat=0.0, heat_int=0.0
  real :: TT_int, TT_ext, cs2_int, cs2_ext
  real :: cool_int=0.0, cool_ext=0.0, ampl_TT=0.0
  real :: chi_jump_shock=1.0, xchi_shock=0.0,widthchi_shock=0.02
  real, target :: chi=0.0, cs2cool=0., mpoly0=1.5, mpoly1=1.5, mpoly2=1.5
  real, pointer :: mpoly
  real :: chi_t=0.0, chi_shock=0.0, chi_hyper3=0.0, chi_cspeed=0.5
  real :: chi_shock2=0.0
  real :: chi_t0=0.0, chi_t1=0.0
  real :: chi_hyper3_mesh=5.0, chi_rho=0.0
  real :: Kgperp=0.0, Kgpara=0.0, tdown=0.0, allp=2.0, TT_powerlaw=1.0
  real :: ss_left=1.0, ss_right=1.0
  real :: khor_ss=1.0, ss_const=0.0, TT_const=0.0
  real :: pp_const=0.0
  real :: tau_ss_exterior=0.0, T0=0.0, T0_cgs=0.0, ssmask1_cgs=3.7e8, ssmask2_cgs=2.32e9
  real :: ampl_imp_ss=0.01
  real :: mixinglength_flux=0.0, entropy_flux=0.0
  real, dimension(ninit) :: center1_x=0.0, center1_y=0.0, center1_z=0.0
  real :: center2_x=0.0, center2_y=0.0, center2_z=0.0
  real :: kx_ss=1.0, ky_ss=1.0, kz_ss=1.0
  real :: thermal_background=0.0, thermal_peak=0.0, thermal_scaling=1.0
  real :: cool_fac=1.0, chiB=0.0, Lambda_const=0.
  real :: downflow_cs2cool_fac=1.0
  real, dimension(3) :: chi_hyper3_aniso=0.0
  real, dimension(3) :: gradS0_imposed=(/0.0,0.0,0.0/)
  real, target :: hcond0=impossible, hcond1=impossible
  real, target :: hcondxbot=impossible, hcondxtop=0.0
  real, target :: hcondzbot=impossible, hcondztop=impossible
  real, target :: Fbot=impossible, FbotKbot=0. !set default to 0 vs impossible
  real :: rescale_hcond=0.
  ! FbotKbot normally overwritten, but to remain finite if not
  real, target :: Ftop=impossible, FtopKtop=0. !also 0 not impossible
  real, target :: chit_prof1=1.0, chit_prof2=1.0
  real, pointer :: reduce_cs2
  real :: Kbot=impossible, Ktop=impossible
  real :: hcond2=impossible
  real :: chit_aniso=0.0, chit_aniso_prof1=1.0, chit_aniso_prof2=1.0
  real :: chit_fluct_prof1=1.0, chit_fluct_prof2=1.0
  real :: tau_cor=0.0, TT_cor=0.0, z_cor=0.0
  real :: tauheat_buffer=0.0, TTheat_buffer=0.0
  real :: heat_gaussianz=0.0, heat_gaussianz_sigma=0.0
  real, dimension(3) :: heat_gaussianblob_r0=0.0
  real :: heat_gaussianblob=0.0, heat_gaussianblob_sigma=1.0
  real :: zheat_buffer=0.0, dheat_buffer1=0.0
  real :: heat_uniform=0.0, cool_uniform=0.0, cool_newton=0.0, cool_RTV=0.0
  real :: deltaT_poleq=0.0, r_bcz=0.0
  real :: tau_cool=0.0, tau_diff=0.0, TTref_cool=0.0, tau_cool2=0.0
  real :: tau_cool_ss=0.0, tau_relax_ss=0.0
  real :: cs0hs=0.0, H0hs=0.0, rho0hs=0.0
  real, dimension(1) :: ss_volaverage=0.
  real :: xbot=0.0, xtop=0.0, alpha_MLT=1.5, xbot_aniso=0.0, xtop_aniso=0.0
  real :: xbot_chit1=0.0, xtop_chit1=0.0
  real :: zz1=impossible, zz2=impossible
  real :: zz1_fluct=impossible, zz2_fluct=impossible
  real :: rescale_TTmeanxy=1., rescale_TT=1.
  real :: Pres_cutoff=impossible
  real :: pclaw=0.0, xchit=0.
  real, target :: hcond0_kramers=0.0, nkramers=0.0
  real :: dhcond0_kramers=0.0  ! Final minus initial interior conductivity amplitude.
  real :: tstart_kramers=0.0, tau_kramers=0.0  ! Ramp start and duration in code time units.
  real :: chimax_kramers=0., chimin_kramers=0.
  integer :: nsmooth_kramers=0
  real :: zheat_uniform_range=0.
  real :: peh_factor=1., heat_ceiling=-1.0
  real :: Pr_smag1=1.
  real :: cs2top_ini=impossible, dcs2top_ini=impossible, TTbot_factor=1.
  real :: nheat_rho=1.0, nheat_TT=1.0
  real :: xjump_mid=0.0,yjump_mid=0.0,zjump_mid=0.0
  real :: wpatch=0.0, amp_patch=1.0, patch_fac=1.0, coolfac=0.0
  real :: pp_cool=0.0
  real, dimension(9) :: coef_cs2=0.0
  integer, parameter :: nheatc_max=4
  integer :: ippaux=0
  integer, target :: isothtop=0 !PAR_DOC: flag for isothermal top layer for
    !PAR_DOC: \code{initss=piecew-poly}.
  integer :: cool_type=1
  integer, parameter :: ncool_patch_max=500
  integer :: ncool_patch=0
  logical :: lcooling_patches=.false., lnew_cooling_patches=.false.
  logical :: lturbulent_heat=.false.
  logical :: lheatc_Kprof=.false., lheatc_Kconst=.false., lheatc_sfluct=.false.
  logical, target :: lheatc_chiconst=.false.
  logical :: lheatc_tensordiffusion=.false., lheatc_spitzer=.false.
  logical :: lheatc_hubeny=.false.,lheatc_sqrtrhochiconst=.false.
  logical, target :: lheatc_kramers=.false.
  logical :: lheatc_smagorinsky=.false., lheatc_chit=.false.
  logical :: lheatc_corona=.false.,lheatc_chi_cspeed=.false.
  logical :: lheatc_shock=.false., lheatc_shock2=.false., lheatc_hyper3ss=.false.
  logical :: lheatc_hyper3ss_polar=.false., lheatc_hyper3ss_aniso=.false.
  logical :: lheatc_hyper3ss_mesh=.false., lheatc_shock_profr=.false.
  logical :: lcooling_general=.false., lcooling_to_cs2cool=.true.
  logical :: lupw_ss=.false.
  logical :: lcalc_ssmean=.false., lcalc_ss_volaverage=.false.
  logical :: lcalc_cs2mean=.false., lcalc_cs2mz_mean=.false.
  logical :: lcalc_cs2mz_mean_diag=.false.
  logical :: lcalc_ssmeanxy=.false.
  logical, target :: lmultilayer=.true.
  logical :: ladvection_entropy=.true.
  logical, pointer :: lpressuregradient_gas
  logical :: reinitialize_ss=.false.
  logical, target :: lviscosity_heat=.true.
  logical :: lfreeze_sint=.false.,lfreeze_sext=.false.
  logical :: lchit_aniso_simplified=.false.
  logical, target :: lhcond_global=.false.
  logical :: lchit_total=.false., lchit_mean=.false., lchit_fluct=.false.
  logical :: lchiB_simplified=.false.
  logical :: lfpres_from_pressure=.false.
  logical :: lconvection_gravx=.false.
  logical :: lread_hcond=.false.
  logical :: ltau_cool_variable=.false.
  logical :: lprestellar_cool_iso=.false.
  logical :: lphotoelectric_heating=.false.
  logical :: lphotoelectric_heating_radius=.false.
  logical, pointer :: lreduced_sound_speed
  logical, pointer :: lscale_to_cs2top
  logical :: lborder_heat_variable=.false.
  logical :: lchromospheric_cooling=.false., &
             lchi_shock_density_dep=.false., &
             lhcond0_density_dep=.false.
  logical :: lenergy_slope_limited=.false.
  logical :: limpose_heat_ceiling=.false.
  logical :: lthdiff_Hmax=.false., lrhs_max=.false.
  logical :: lchit_noT=.false.
  logical :: lss_running_aver_as_aux=.false.
  logical :: lss_running_aver_as_var=.false.
  logical, target :: lss_running_aver=.false.
  logical :: lFenth_as_aux=.false.
  logical :: lcool_prof_as_var   =.false.
  logical :: lcool_prof_as_global=.false.
  logical :: lss_flucz_as_aux=.false., lsld_char_wprofr=.false.
  logical :: lTT_flucz_as_aux=.false., lsld_char_cslimit=.false.
  logical :: lchi_t1_noprof=.false., lsld_char_rholimit=.false.
  logical :: lsmooth_ss_run_aver=.false.
  real :: h_sld_ene=2.0, nlf_sld_ene=1.0, w_sldchar_ene2=0.1
  real :: w_sldchar_ene_r0=1.0, w_sldchar_ene_p=8.0
  logical :: lheat_cool_gravz=.false.
  real :: tau_cool_pp=0.0
  character (len=labellen), dimension(ninit) :: initss='nothing'
  character (len=labellen) :: borderss='nothing', div_sld_ene='2nd'
  character (len=labellen) :: pertss='zero'
  character (len=labellen) :: cooltype='Temp',cooling_profile='gaussian'
  character (len=labellen) :: heattype='gaussian'
  character (len=labellen), dimension(nheatc_max) :: iheatcond='nothing'
  character (len=labellen) :: ichit='nothing'
  character (len=intlen) :: iinit_str
  real, dimension (mz)  :: ss_mz
  real, dimension (nx) :: chit_aniso_prof, dchit_aniso_prof, penc_ones=1.0

  real, dimension (:), allocatable :: hcond_prof,dlnhcond_prof
  real, dimension (:), allocatable :: chit_prof_stored,chit_prof_fluct_stored
  real, dimension (:), allocatable :: dchit_prof_stored,dchit_prof_fluct_stored
  integer :: hcond_prof_size,chit_prof_size,chit_prof_fluct_stored_size
  real, dimension(3) :: beta_glnrho_global=0.
!
!  xy-averaged field
!
  real, dimension (mz) :: ssmz,cs2mz
  real, dimension (mz,3) :: gssmz
  real, dimension (mz) :: del2ssmz
  real, dimension (mx) :: ssmx
  real, dimension (nx,3) :: gssmx
  real, dimension (nx) :: cs2mx, del2ssmx
  real, dimension (nx,my) :: cs2mxy, ssmxy
!
!  Cooling patches
!
  real, dimension (ncool_patch_max) :: xpatch, ypatch
!
!  Input parameters.
!
  namelist /entropy_init_pars/ &
      initss, pertss, grads0, radius_ss, radius_ss_x, ampl_ss, &
      widthss, widthss_int, widthss_ext, epsilon_ss, &
      mixinglength_flux, entropy_flux, &
      chi_t, chi_rho, pp_const, ss_left, ss_right, &
      ss_const, TT_const, mpoly0, mpoly1, mpoly2, isothtop, khor_ss, &
!      ss_const, mpoly0, mpoly1, mpoly2, khor_ss, &
      thermal_background, thermal_peak, thermal_scaling, cs2cool, cs2cool2, &
      center1_x, center1_y, center1_z, center2_x, center2_y, center2_z, &
      ampl_TT, kx_ss, ky_ss, kz_ss, beta_glnrho_global, ladvection_entropy, &
      lviscosity_heat, r_bcz, luminosity, wheat, hcond0, tau_cool, T0, T0_cgs, &
      tau_cool_ss, cool2, TTref_cool, lhcond_global, cool_fac, cs0hs, H0hs, &
      rho0hs, tau_cool2, lconvection_gravx, Fbot, cs2top_ini, dcs2top_ini, &
      hcond0_kramers, nkramers, alpha_MLT, lprestellar_cool_iso, lread_hcond, &
      limpose_heat_ceiling, heat_ceiling, lcooling_ss_mz, lss_running_aver_as_aux, &
      lss_running_aver_as_var, lFenth_as_aux, lss_flucz_as_aux, lTT_flucz_as_aux, &
      xjump_mid, yjump_mid, zjump_mid, lcool_prof_as_var, lcool_prof_as_global,&
      lcalc_cs2mz_mean_diag
!
!  Run parameters.
!
  namelist /entropy_run_pars/ &
      hcond0, hcond1, hcond2, widthss, widthss_int, widthss_ext, borderss, mpoly0, mpoly1, mpoly2, &
      luminosity, wheat, cooling_profile, cooltype, cool, cool1, cs2cool, rcool, &
      rcool1, rcool2, deltaT, cs2cool2, cool2, zcool, ppcool, wcool, wcool1, &
      wcool2, Fbot, lcooling_general, lcooling_to_cs2cool, gradS0_imposed, &
      ss_const, TT_const, chi_t, chi_rho, chit_prof1, zcool1, zcool2, &
      chit_prof2, chi_shock, chi_shock2, chi, iheatcond, Kgperp, Kgpara, cool_RTV, &
      tau_ss_exterior, lmultilayer, Kbot, tau_cor, TT_cor, z_cor, &
      tauheat_buffer, TTheat_buffer, zheat_buffer, dheat_buffer1, &
      heat_gaussianz, heat_gaussianz_sigma, cs2top_ini, dcs2top_ini, &
      heat_gaussianblob, heat_gaussianblob_r0, heat_gaussianblob_sigma, &
      chi_jump_shock, xchi_shock, widthchi_shock, Lambda_const, &
      heat_uniform, cool_uniform, cool_newton, lupw_ss, cool_int, cool_ext, &
      chi_hyper3, chi_hyper3_mesh, lturbulent_heat, deltaT_poleq, tdown, allp, &
      beta_glnrho_global, ladvection_entropy, lviscosity_heat, r_bcz, &
      lcalc_ss_volaverage, lcalc_ssmean, lcalc_cs2mean, lcalc_cs2mz_mean, &
      lfreeze_sint, lfreeze_sext, lhcond_global, tau_cool, TTref_cool, &
      mixinglength_flux, chiB, lchiB_simplified, chi_hyper3_aniso, Ftop, xbot, xtop, tau_cool2, &
      tau_cool_ss, tau_diff, lfpres_from_pressure, chit_aniso, &
      chit_aniso_prof1, chit_aniso_prof2, lchit_aniso_simplified, &
      chit_fluct_prof1, chit_fluct_prof2, w_sldchar_ene2, lsld_char_wprofr, &
      lconvection_gravx, ltau_cool_variable, TT_powerlaw, lcalc_ssmeanxy, &
      hcond0_kramers, nkramers, chimax_kramers, chimin_kramers, nsmooth_kramers, &
      dhcond0_kramers, tstart_kramers, tau_kramers, &
      xbot_aniso, xtop_aniso, entropy_floor, w_sldchar_ene, lsld_char_rholimit, &
      lprestellar_cool_iso, zz1, zz2, lphotoelectric_heating, TT_floor, &
      reinitialize_ss, initss, ampl_ss, radius_ss, radius_ss_x, &
      center1_x, center1_y, center1_z, lsld_char_cslimit, w_sldchar_ene_r0, &
      lborder_heat_variable, rescale_TTmeanxy, rescale_TT, lread_hcond, w_sldchar_ene_p, &
      Pres_cutoff,lchromospheric_cooling,lchi_shock_density_dep,lhcond0_density_dep,&
      cool_type,ichit,xchit,pclaw,h_sld_ene, nlf_sld_ene, div_sld_ene, &
      zheat_uniform_range, peh_factor, lphotoelectric_heating_radius, &
      limpose_heat_ceiling, heat_ceiling, lthdiff_Hmax, zz1_fluct, zz2_fluct, &
      Pr_smag1, chi_t0, chi_t1, lchit_total, lchit_mean, lchit_fluct, &
      chi_cspeed,xbot_chit1, xtop_chit1, lchit_noT, downflow_cs2cool_fac, &
      lss_running_aver_as_aux, lss_running_aver_as_var, lFenth_as_aux, &
      lss_flucz_as_aux, lTT_flucz_as_aux, rescale_hcond, wpres, &
      lcalc_cs2mz_mean_diag, lchi_t1_noprof, lheat_cool_gravz, lsmooth_ss_run_aver, &
      kx_ss, ky_ss, kz_ss, tau_relax_ss, ampl_imp_ss, TTbot_factor, &
      heattype, nheat_rho, nheat_TT, lrhs_max, &
      wpatch, amp_patch, ncool_patch, &
      patch_fac, coolfac, lnew_cooling_patches, lcool_prof_as_var, &
      lcool_prof_as_global,&
      tau_cool_pp,pp_cool, coef_cs2, rheat, heat_int
!
!  Diagnostic variables for print.in
!  (need to be consistent with reset list below).
!
  integer :: idiag_dtc=0        ! DIAG_DOC: $\delta t/[c_{\delta t}\,\delta_x
                                ! DIAG_DOC:   /\max c_{\rm s}]$
                                ! DIAG_DOC:   \quad(time step relative to
                                ! DIAG_DOC:   acoustic time step;
                                ! DIAG_DOC:   see \S~\ref{time-step})
  integer :: idiag_ethm=0       ! DIAG_DOC: $\left<\varrho e\right>$
                                ! DIAG_DOC:   \quad(mean thermal
                                ! DIAG_DOC:   [=internal] energy)
  integer :: idiag_ethdivum=0   ! DIAG_DOC:
  integer :: idiag_ssruzm=0     ! DIAG_DOC: $\left<s \varrho u_z/c_p\right>$
  integer :: idiag_ssuzm=0      ! DIAG_DOC: $\left<s u_z/c_p\right>$
  integer :: idiag_ssm=0        ! DIAG_DOC: $\left<s/c_p\right>$
                                ! DIAG_DOC:   \quad(mean entropy)
  integer :: idiag_ssbycpm=0    ! DIAG_DOC: $\left<s/c_p\right>$
                                ! DIAG_DOC:   \quad(mean entropy)
  integer :: idiag_ss2m=0       ! DIAG_DOC: $\left<(s/c_p)^2\right>$
                                ! DIAG_DOC:   \quad(mean squared entropy)
  integer :: idiag_ss_run_averm=0
                                ! DIAG_DOC:   \quad(mean of the running average of entropy)
  integer :: idiag_eem=0        ! DIAG_DOC: $\left<e\right>$
  integer :: idiag_ppm=0        ! DIAG_DOC: $\left<p\right>$
  integer :: idiag_ppmax=0      ! DIAG_DOC: $\max(p)$
  integer :: idiag_ppmin=0      ! DIAG_DOC: $\min(p)$
  integer :: idiag_csm=0        ! DIAG_DOC: $\left<c_{\rm s}\right>$
  integer :: idiag_csmax=0      ! DIAG_DOC: $\max (c_{\rm s})$
  integer :: idiag_cgam=0       ! DIAG_DOC: $\left<c_{\gamma}\right>$
  integer :: idiag_pdivum=0     ! DIAG_DOC: $\left<p\nabla\cdot\uv\right>$
  integer :: idiag_heatm=0      ! DIAG_DOC:
  integer :: idiag_ugradpm=0    ! DIAG_DOC:
  integer :: idiag_fradbot=0    ! DIAG_DOC: $\int F_{\rm bot}\cdot d\vec{S}$
  integer :: idiag_fradtop=0    ! DIAG_DOC: $\int F_{\rm top}\cdot d\vec{S}$
  integer :: idiag_TTtop=0      ! DIAG_DOC: $\int T_{\rm top} d\vec{S}$
  integer :: idiag_ethtot=0     ! DIAG_DOC: $\int_V\varrho e\,dV$
                                ! DIAG_DOC:   \quad(total thermal
                                ! DIAG_DOC:   [=internal] energy)
  integer :: idiag_dtchi=0      ! DIAG_DOC: $\delta t / [c_{\delta t,{\rm v}}\,
                                ! DIAG_DOC:   \delta x^2/\chi_{\rm max}]$
                                ! DIAG_DOC:   \quad(time step relative to time
                                ! DIAG_DOC:   step based on heat conductivity;
                                ! DIAG_DOC:   see \S~\ref{time-step})
  integer :: idiag_Hmax=0       ! DIAG_DOC: $H_{\rm max}$\quad(net heat sources
                                ! DIAG_DOC: summed see \S~\ref{time-step})
  integer :: idiag_tauhmin=0    ! DIAG_DOC: $\min(\tau_{\rm heat})$
  integer :: idiag_dtH=0        ! DIAG_DOC: $\delta t / [c_{\delta t,{\rm s}}\,
                                ! DIAG_DOC:  c_{\rm v}T /H_{\rm max}]$
                                ! DIAG_DOC:   \quad(time step relative to time
                                ! DIAG_DOC:   step based on heat sources;
                                ! DIAG_DOC:   see \S~\ref{time-step})
!
!  Diagnostic variables for phiaver.in
!
  integer :: idiag_ssmphi=0     ! PHIAVG_DOC: $\left<s\right>_\varphi$
  integer :: idiag_ss2mphi=0    ! PHIAVG_DOC: $\left<s^2\right>_\varphi$
  integer :: idiag_cs2mphi=0    ! PHIAVG_DOC: $\left<c^2_s\right>_\varphi$
  integer :: idiag_TTmphi=0     ! PHIAVG_DOC: $\left<T\right>_\varphi$
  integer :: idiag_ppmphi=0     ! PHIAVG_DOC: $\left<p\right>_\varphi$
  integer :: idiag_dcoolmphi=0  ! PHIAVG_DOC: divergence of combined heating and cooling fluxes
  integer :: idiag_divcoolmphi=0 ! PHIAVG_DOC: divergence of cooling flux
  integer :: idiag_divheatmphi=0 ! PHIAVG_DOC: divergence of heating flux
  integer :: idiag_fradrsphmphi_kramers=0 ! PHIAVG_DOC: $F_{\rm rad}$ ($\varphi$-averaged,
                                          ! PHIAVG_DOC: from Kramers' opacity)
  integer :: idiag_fradrsphmphi_Kconst=0 ! PHIAVG_DOC: $F_{\rm rad}$ ($\varphi$-averaged,
                                         ! PHIAVG_DOC: for K-const)
  integer :: idiag_fradrsphmphi_Kprof=0 ! PHIAVG_DOC: $F_{\rm rad}$ ($\varphi$-averaged,
                                        ! PHIAVG_DOC: for K-profile)
  integer :: idiag_fconvrsphmphi=0  ! PHIAVG_DOC: $\left<c_p \varrho u_r T \right>_\varphi$
  integer :: idiag_fconvthsphmphi=0 ! PHIAVG_DOC: $\left<c_p \varrho u_\theta T \right>_\varphi$
  integer :: idiag_fconvpsphmphi=0  ! PHIAVG_DOC: $\left<c_p \varrho u_\phi T \right>_\varphi$
  integer :: idiag_ursphTTmphi=0  ! PHIAVG_DOC: $\left<u_r T \right>_\varphi$
  integer :: idiag_fturbrsphmphi=0  ! PHIAVG_DOC: $F_{\rm SGS}$ ($\varphi$-averaged SGS diffusion
                                    ! PHIAVG_DOC: for star-in-a-box simulations)
  integer :: idiag_slopelimrsphmphi=0 ! PHIAVG_DOC: $\left<F_{\rm SLD}\right>_\varphi$
                                     ! PHIAVG_DOC: \quad(slope-limited diffusive flux, radial)
  integer :: idiag_yHm=0        ! DIAG_DOC: mean hydrogen ionization
  integer :: idiag_yHmax=0      ! DIAG_DOC: max of hydrogen ionization
  integer :: idiag_TTm=0        ! DIAG_DOC: $\left<T\right>$
  integer :: idiag_TTmax=0      ! DIAG_DOC: $T_{\max}$
  integer :: idiag_TTmin=0      ! DIAG_DOC: $T_{\min}$
  integer :: idiag_gTmax=0      ! DIAG_DOC: $\max (|\nabla T|)$
  integer :: idiag_ssmax=0      ! DIAG_DOC: $s_{\max}$
  integer :: idiag_ssmin=0      ! DIAG_DOC: $s_{\min}$
  integer :: idiag_gTrms=0      ! DIAG_DOC: $(\nabla T)_{\rm rms}$
  integer :: idiag_gsrms=0      ! DIAG_DOC: $(\nabla s)_{\rm rms}$
  integer :: idiag_gTxgsrms=0   ! DIAG_DOC: $(\nabla T\times\nabla s)_{\rm rms}$
  integer :: idiag_gTxgsom=0    ! DIAG_DOC: $\left<  (\nabla T\times\nabla s)\cdot\boldsymbol{\omega} \right>$
  integer :: idiag_fconvm=0     ! DIAG_DOC: $\left< c_p \varrho u_z T \right>$
  integer :: idiag_TTp=0        ! DIAG_DOC:
  integer :: idiag_ssmr=0       ! DIAG_DOC:
  integer :: idiag_TTmr=0       ! DIAG_DOC:
  integer :: idiag_ufpresm=0    ! DIAG_DOC: $\left< -u/\rho\nabla p \right>$
  integer :: idiag_Kkramersm=0  ! DIAG_DOC: $\left< K_{\rm kramers} \right>$
  integer :: idiag_chikrammin=0 ! DIAG_DOC: $\min (\chi_{\rm kramers})$
  integer :: idiag_chikrammax=0 ! DIAG_DOC: $\max (\chi_{\rm kramers})$
  integer :: idiag_TT2m=0       ! DIAG_DOC: $\left<(T)^2\right>$
                                ! DIAG_DOC:   \quad(mean squared temperature)
  integer :: idiag_fracvph1m=0  ! DIAG_DOC: $\left<f_{\rm v}\right>|_{\rm phase 1}$\quad(phase 1 fractional volume)
  integer :: idiag_fracvph2m=0  ! DIAG_DOC: $\left<f_{\rm v}\right>|_{\rm phase 2}$\quad(phase 2 fractional volume)
  integer :: idiag_fracvph3m=0  ! DIAG_DOC: $\left<f_{\rm v}\right>|_{\rm phase 3}$\quad(phase 3 fractional volume)
!
! xy averaged diagnostics given in xyaver.in
!
  integer :: idiag_fradz=0      ! XYAVG_DOC: $\left<F_{\rm rad}\right>_{xy}$
  integer :: idiag_fconvz=0     ! XYAVG_DOC: $\left<c_p \varrho u_z T \right>_{xy}$
  integer :: idiag_Fenthz=0     ! XYAVG_DOC: $\left<c_p (\varrho u_z)' T' \right>_{xy}$
  integer :: idiag_Fenthupz=0   ! XYAVG_DOC: $\left<(c_p (\varrho u_z)' T')_\uparrow \right>_{xy}$
  integer :: idiag_Fenthdownz=0 ! XYAVG_DOC: $\left<(c_p (\varrho u_z)' T')_\downarrow \right>_{xy}$
  integer :: idiag_ssmz=0       ! XYAVG_DOC: $\left< s \right>_{xy}$
  integer :: idiag_ssupmz=0     ! XYAVG_DOC: $\left< s_\uparrow \right>_{xy}$
  integer :: idiag_ssdownmz=0   ! XYAVG_DOC: $\left< s_\downarrow \right>_{xy}$
  integer :: idiag_ss2mz=0      ! XYAVG_DOC: $\left< s^2 \right>_{xy}$
  integer :: idiag_ss2upmz=0    ! XYAVG_DOC: $\left< s^2_\uparrow \right>_{xy}$
  integer :: idiag_ss2downmz=0  ! XYAVG_DOC: $\left< s^2_\downarrow \right>_{xy}$
  integer :: idiag_ssf2mz=0     ! XYAVG_DOC: $\left< s'^2\right>_{xy}$
  integer :: idiag_ssf2upmz=0   ! XYAVG_DOC: $\left< s'^2_\uparrow \right>_{xy}$
  integer :: idiag_ssf2downmz=0 ! XYAVG_DOC: $\left< s'^2_\downarrow \right>_{xy}$
  integer :: idiag_ppmz=0       ! XYAVG_DOC: $\left< p \right>_{xy}$
  integer :: idiag_TTmz=0       ! XYAVG_DOC: $\left< T \right>_{xy}$
  integer :: idiag_TTdownmz=0   ! XYAVG_DOC: $\left< T_\downarrow \right>_{xy}$
  integer :: idiag_TTupmz=0     ! XYAVG_DOC: $\left< T_\uparrow \right>_{xy}$
  integer :: idiag_TT2mz=0      ! XYAVG_DOC: $\left< T^2 \right>_{xy}$
  integer :: idiag_TT2upmz=0    ! XYAVG_DOC: $\left< T^2_\uparrow \right>_{xy}$
  integer :: idiag_TT2downmz=0  ! XYAVG_DOC: $\left< T^2_\downarrow \right>_{xy}$
  integer :: idiag_TTf2mz=0     ! XYAVG_DOC: $\left< T'^2 \right>_{xy}$
  integer :: idiag_TTf2upmz=0   ! XYAVG_DOC: $\left< T'^2_\uparrow \right>_{xy}$
  integer :: idiag_TTf2downmz=0 ! XYAVG_DOC: $\left< T'^2_\downarrow \right>_{xy}$
  integer :: idiag_ugradpmz=0   ! XYAVG_DOC: $\left< u \cdot\nabla p \right>_{xy}$
  integer :: idiag_gradpxmz=0   ! XYAVG_DOC: $\left< \nabla p_x \right>_{xy}$
  integer :: idiag_gradpymz=0   ! XYAVG_DOC: $\left< \nabla p_y \right>_{xy}$
  integer :: idiag_gradpzmz=0   ! XYAVG_DOC: $\left< \nabla p_z \right>_{xy}$
  integer :: idiag_pdivumz=0    ! XYAVG_DOC: $\left<p\nabla\cdot\uv\right>_{xy}$
  integer :: idiag_uxTTmz=0     ! XYAVG_DOC: $\left< u_x T \right>_{xy}$
  integer :: idiag_uyTTmz=0     ! XYAVG_DOC: $\left< u_y T \right>_{xy}$
  integer :: idiag_uzTTmz=0     ! XYAVG_DOC: $\left< u_z T \right>_{xy}$
  integer :: idiag_uzTTupmz=0   ! XYAVG_DOC: $\left< (u_z T)_\uparrow \right>_{xy}$
  integer :: idiag_uzTTdownmz=0 ! XYAVG_DOC: $\left< (u_z T)_\downarrow \right>_{xy}$
  integer :: idiag_gTxgsxmz=0   ! XYAVG_DOC: $\left<(\nabla T\times\nabla s)_x\right>_{xy}$
  integer :: idiag_gTxgsymz=0   ! XYAVG_DOC: $\left<(\nabla T\times\nabla s)_y\right>_{xy}$
  integer :: idiag_gTxgszmz=0   ! XYAVG_DOC: $\left<(\nabla T\times\nabla s)_z\right>_{xy}$
  integer :: idiag_gTxgsx2mz=0  ! XYAVG_DOC: $\left<(\nabla T\times\nabla s)^2_x\right>_{xy}$
  integer :: idiag_gTxgsy2mz=0  ! XYAVG_DOC: $\left<(\nabla T\times\nabla s)^2_y\right>_{xy}$
  integer :: idiag_gTxgsz2mz=0  ! XYAVG_DOC: $\left<(\nabla T\times\nabla s)^2_z\right>_{xy}$
  integer :: idiag_fradz_kramers=0 ! XYAVG_DOC: $F_{\rm rad}$ (from Kramers'
                                   ! XYAVG_DOC: opacity)
  integer :: idiag_fradz_Kprof=0 ! XYAVG_DOC: $F_{\rm rad}$ (from Kprof)
  integer :: idiag_fradz_constchi=0 ! XYAVG_DOC: $F_{\rm rad}$ (from chi_const)
  integer :: idiag_fturbz=0     ! XYAVG_DOC: $\left<\varrho T \chi_t \nabla_z
                                ! XYAVG_DOC: s\right>_{xy}$ \quad(turbulent
                                ! XYAVG_DOC: heat flux)
  integer :: idiag_fturbtz=0    ! XYAVG_DOC: $\left<\varrho T \chi_t \nabla_z
                                ! XYAVG_DOC: s\right>_{xy}$ \quad(turbulent
                                ! XYAVG_DOC: heat flux)
  integer :: idiag_fturbmz=0    ! XYAVG_DOC: $\left<\varrho T \chi_t \nabla_z
                                ! XYAVG_DOC: \overline{s}\right>_{xy}$
                                ! XYAVG_DOC: \quad(turbulent heat flux)
  integer :: idiag_fturbfz=0    ! XYAVG_DOC: $\left<\varrho T \chi_t \nabla_z
                                ! XYAVG_DOC: s'\right>_{xy}$ \quad(turbulent
                                ! XYAVG_DOC: heat flux)
  integer :: idiag_dcoolz=0     ! XYAVG_DOC: divergence of heating term
                                ! XYAVG_DOC: (only for get_heat_cool_gravz)
  integer :: idiag_heatmz=0     ! XYAVG_DOC: divergence of heating term
                                ! XYAVG_DOC: (all terms except tau_relax_ss and tau_cool_ss)
  integer :: idiag_Kkramersmz=0 ! XYAVG_DOC: $\left< K_0 T^{(3-b)}/\rho^{(a+1)} \right>_{xy}$
  integer :: idiag_ethmz=0      ! XYAVG_DOC: $\left<\varrho e\right>_{xy}$
  integer :: idiag_fpreszmz=0   ! XYAVG_DOC: $-\left<\frac{\nabla p}{\varrho}\right>_{xy}$
  integer :: idiag_gTT2mz=0     ! XYAVG_DOC: $\left< {\nabla T}^2 \right>_{xy}$
  integer :: idiag_gss2mz=0     ! XYAVG_DOC: $\left< {\nabla s}^2 \right>_{xy}$
  integer :: idiag_fracvph1mz=0 ! XYAVG_DOC: $\left<f_{\rm v}\right>_{xy}|_{\rm phase 1}$\quad(phase 1 fractional volume)
  integer :: idiag_fracvph2mz=0 ! XYAVG_DOC: $\left<f_{\rm v}\right>_{xy}|_{\rm phase 2}$\quad(phase 2 fractional volume)
  integer :: idiag_fracvph3mz=0 ! XYAVG_DOC: $\left<f_{\rm v}\right>_{xy}|_{\rm phase 3}$\quad(phase 3 fractional volume)
!
! xz averaged diagnostics given in xzaver.in
!
  integer :: idiag_ssmy=0       ! XZAVG_DOC: $\left< s \right>_{xz}$
  integer :: idiag_ppmy=0       ! XZAVG_DOC: $\left< p \right>_{xz}$
  integer :: idiag_TTmy=0       ! XZAVG_DOC: $\left< T \right>_{xz}$
!
! yz averaged diagnostics given in yzaver.in
!
  integer :: idiag_ssmx=0       ! YZAVG_DOC: $\left< s \right>_{yz}$
  integer :: idiag_ss2mx=0      ! YZAVG_DOC: $\left< s^2 \right>_{yz}$
  integer :: idiag_ppmx=0       ! YZAVG_DOC: $\left< p \right>_{yz}$
  integer :: idiag_TTmx=0       ! YZAVG_DOC: $\left< T \right>_{yz}$
  integer :: idiag_TT2mx=0      ! YZAVG_DOC: $\left< T^2 \right>_{yz}$
  integer :: idiag_uxTTmx=0     ! YZAVG_DOC: $\left< u_x T \right>_{yz}$
  integer :: idiag_uyTTmx=0     ! YZAVG_DOC: $\left< u_y T \right>_{yz}$
  integer :: idiag_uzTTmx=0     ! YZAVG_DOC: $\left< u_z T \right>_{yz}$
  integer :: idiag_fconvxmx=0   ! YZAVG_DOC: $\left< c_p \varrho u_x T \right>_{yz}$
  integer :: idiag_fradmx=0     ! YZAVG_DOC: $\left<F_{\rm rad}\right>_{yz}$ (for K-profile or constant K)
  integer :: idiag_fturbmx=0    ! YZAVG_DOC: $\left<\varrho T \chi_t \nabla_x
                                ! YZAVG_DOC: s\right>_{yz}$ \quad(turbulent
                                ! YZAVG_DOC: heat flux)
  integer :: idiag_Kkramersmx=0 ! YZAVG_DOC: $\left< K_0 T^(3-b)/rho^(a+1) \right>_{yz}$
  integer :: idiag_dcoolx=0     ! YZAVG_DOC: surface cooling flux
  integer :: idiag_fradx_kramers=0 ! YZAVG_DOC: $F_{\rm rad}$ (from Kramers'
                                   ! YZAVG_DOC: opacity)
  integer :: idiag_fradx_constchi=0     ! YZAVG_DOC: $\left<F_{\rm rad}\right>_{yz}$ (for chi-const)
!
! y averaged diagnostics given in yaver.in
!
  integer :: idiag_TTmxz=0     ! YAVG_DOC: $\left< T \right>_{y}$
  integer :: idiag_ssmxz=0     ! YAVG_DOC: $\left< s \right>_{y}$
!
! z averaged diagnostics given in zaver.in
!
  integer :: idiag_TTmxy=0     ! ZAVG_DOC: $\left< T \right>_{z}$
  integer :: idiag_ssmxy=0     ! ZAVG_DOC: $\left< s \right>_{z}$
  integer :: idiag_uxTTmxy=0   ! ZAVG_DOC: $\left< u_x T \right>_{z}$
  integer :: idiag_uyTTmxy=0   ! ZAVG_DOC: $\left< u_y T \right>_{z}$
  integer :: idiag_uzTTmxy=0   ! ZAVG_DOC: $\left< u_z T \right>_{z}$
  integer :: idiag_gTxmxy=0    ! ZAVG_DOC: $\left<\nabla_x T\right>_{z}$
  integer :: idiag_gTymxy=0    ! ZAVG_DOC: $\left<\nabla_y T\right>_{z}$
  integer :: idiag_gTzmxy=0    ! ZAVG_DOC: $\left<\nabla_z T\right>_{z}$
  integer :: idiag_gsxmxy=0    ! ZAVG_DOC: $\left<\nabla_x s\right>_{z}$
  integer :: idiag_gsymxy=0    ! ZAVG_DOC: $\left<\nabla_y s\right>_{z}$
  integer :: idiag_gszmxy=0    ! ZAVG_DOC: $\left<\nabla_z s\right>_{z}$
  integer :: idiag_gTxgsxmxy=0 ! ZAVG_DOC: $\left<\left(\nabla T\times\nabla s\right)_x\right>_{z}$
  integer :: idiag_gTxgsymxy=0 ! ZAVG_DOC: $\left<\left(\nabla T\times\nabla s\right)_y\right>_{z}$
  integer :: idiag_gTxgszmxy=0 ! ZAVG_DOC: $\left<\left(\nabla T\times\nabla s\right)_z\right>_{z}$
  integer :: idiag_gTxgsx2mxy=0 ! ZAVG_DOC: $\left<\left(\nabla T\times\nabla s\right)_x^2\right>_{z}$
  integer :: idiag_gTxgsy2mxy=0 ! ZAVG_DOC: $\left<\left(\nabla T\times\nabla s\right)_y^2\right>_{z}$
  integer :: idiag_gTxgsz2mxy=0 ! ZAVG_DOC: $\left<\left(\nabla T\times\nabla s\right)_z^2\right>_{z}$
  integer :: idiag_fconvxy=0   ! ZAVG_DOC: $\left<c_p \varrho u_x T \right>_{z}$
  integer :: idiag_fconvyxy=0  ! ZAVG_DOC: $\left<c_p \varrho u_y T \right>_{z}$
  integer :: idiag_fconvzxy=0  ! ZAVG_DOC: $\left<c_p \varrho u_z T \right>_{z}$
  integer :: idiag_fradxy_Kprof=0 ! ZAVG_DOC: $F^{\rm rad}_x$ ($x$-component of radiative flux, $z$-averaged, from Kprof)
  integer :: idiag_fradymxy_Kprof=0 ! ZAVG_DOC: $F^{\rm rad}_y$ ($y$-component of radiative flux, $z$-averaged, from Kprof)
  integer :: idiag_fradxy_kramers=0 ! ZAVG_DOC: $F_{\rm rad}$ ($z$-averaged,
                                    ! ZAVG_DOC: from Kramers' opacity)
  integer :: idiag_fradr_constchixy=0 ! ZAVG_DOC: $F_{\rm rad}$ (from chi_const)
  integer :: idiag_fturbxy=0   ! ZAVG_DOC: $\left<\varrho T \chi_t \nabla_x
                               ! ZAVG_DOC: s\right>_{z}$
  integer :: idiag_fturbymxy=0 ! ZAVG_DOC: $\left<\varrho T \chi_t \nabla_y
                               ! ZAVG_DOC: s\right>_{z}$
  integer :: idiag_fturbrxy=0  ! ZAVG_DOC: $\left<\varrho T \chi_{ri} \nabla_i
                               ! ZAVG_DOC: s\right>_{z}$ \quad(radial part
                               ! ZAVG_DOC: of anisotropic turbulent heat flux)
  integer :: idiag_fturbthxy=0 ! ZAVG_DOC: $\left<\varrho T \chi_{\theta i}
                               ! ZAVG_DOC: \nabla_i s\right>_{z}$ \quad
                               ! ZAVG_DOC: (latitudinal part of anisotropic
                               ! ZAVG_DOC: turbulent heat flux)
  integer :: idiag_dcoolxy=0   ! ZAVG_DOC: surface cooling flux
!
! Auxiliaries
!
  real, dimension(:,:), pointer :: reference_state
  !real, pointer :: rho0,cs0

  real, dimension (nx) :: Hmax,ssmax,diffus_chi,diffus_chi3,cs2cool_x, &
                          chit_prof,chit_prof_fluct,hcond,K_kramers
  !$omp threadprivate(diffus_chi,diffus_chi3,chit_prof,chit_prof_fluct,hcond,K_kramers)
  real, dimension (nx,3) :: gss1, gss0
  !$omp threadprivate(gss1,gss0)
  real, dimension (nz) :: profz_cool, profz1_cool, profz_heat, cool_prof_z_from_file
  real, dimension (nx) :: profr_cool, profr1_cool, profr2_cool, profr_heat, profx_heat
  integer, parameter :: prof_nz=150
  real, dimension (prof_nz) :: prof_lnT,prof_z
  logical :: lcalc_heat_cool
  real :: tau1_cool,rho01,hcond_Kconst    !,lnrho0,cs20
  real, dimension(:), pointer :: beta_glnrho_scaled
  real, dimension (mx) :: fact_wsld
  real :: w_sldrat2

  integer :: enum_div_sld_ene = 0
  integer :: enum_cooling_profile = 0
  integer :: enum_cooltype = 0
  integer :: enum_heattype = 0
  integer :: enum_borderss = 0

  contains
!***********************************************************************
    subroutine register_energy
!
!  Initialise variables which should know that we solve an entropy
!  equation: iss, etc; increase nvar accordingly.
!
!  6-nov-01/wolf: coded
!
      use FArrayManager, only: farray_register_pde, farray_register_auxiliary, farray_index_append, &
                               farray_register_global, farray_append_aux_var
      use SharedVariables, only: put_shared_variable
!
      call farray_register_pde('ss',iss)
!
!  Register slot for running average of entropy if required.
!
      if (lss_running_aver_as_var) then
        call farray_register_pde('ss_run_aver',iss_run_aver)
        lss_running_aver=.true.
      endif
!
!  Register slot for a 3D cooling profile if required.
!
      if (lcool_prof_as_global) then
        call farray_register_global('cool_prof',icool_prof)
        !One could consider as having a third flag which is true if
        !lcool_prof_as_global or lcool_prof_as_var but this works for now
        lcool_prof_as_var = .true.
      else if (lcool_prof_as_var) then
        call farray_register_pde('cool_prof',icool_prof)
      endif

!
!  Identify version number.
!
      call svn_id( &
          "$Id$")
!
      if (any(iheatcond=='entropy-slope-limited')) then
        lslope_limit_diff = .true.
        if (dimensionality<3) lisotropic_advection=.true.
        if (isld_char == 0) then
          call farray_register_auxiliary('sld_char',isld_char,communicated=.true.,rhs=.true.)
          if (lroot) write(15,*) 'sld_char = fltarr(mx,my,mz)*one'
          call farray_append_aux_var(',sld_char',naux+naux_com < maux+maux_com)
        endif
      endif
!
!  Possible to calculate pressure gradient directly from the pressure, in which
!  case we must open an auxiliary slot in f to store the pressure. This method
!  is not compatible with non-blocking communication of ghost zones, so we turn
!  this behaviour off.
!
      if (lfpres_from_pressure) then
        if (ippaux==0) call farray_register_auxiliary('ppaux',ippaux)
        test_nonblocking=.true.
      endif
!
!  Heat conductivity and its gradient.
!
      if (lhcond_global) then
        call farray_register_global('hcond',iglobal_hcond)
        call farray_register_global('glhc',iglobal_glhc,vector=3)
      endif
!
!  Running average of entropy
!
      if (lss_running_aver_as_aux) then
        if (iss_run_aver==0) then
          call farray_register_auxiliary('ss_run_aver',iss_run_aver)
        else
          if (lroot) print*, 'register_energy: iss_run_aver = ', iss_run_aver
          call farray_index_append('iss_run_aver',iss_run_aver)
        endif
        if (lroot) write(15,*) 'ss_run_aver = fltarr(mx,my,mz)*one'
        call farray_append_aux_var(',ss_run_aver',naux+naux_com < maux+maux_com)
        lss_running_aver=.true.
      endif
!
!  Enthalpy flux
!
      if (lFenth_as_aux) then
        if (iFenth==0) then
          call farray_register_auxiliary('Fenth',iFenth)
        else
          if (lroot) print*, 'register_energy: iFenth = ', iFenth
          call farray_index_append('iFenth',iFenth)
        endif
        if (lroot) write(15,*) 'Fenth = fltarr(mx,my,mz)*one'
        call farray_append_aux_var(',Fenth',naux+naux_com < maux+maux_com)
      endif
!
!  Fluctuating entropy = s - \mean_xy(s)
!
      if (lss_flucz_as_aux) then
        if (iss_flucz==0) then
          call farray_register_auxiliary('ss_flucz',iss_flucz)
        else
          if (lroot) print*, 'register_energy: iss_flucz = ', iss_flucz
          call farray_index_append('iss_flucz',iss_flucz)
        endif
        if (lroot) write(15,*) 'ss_flucz = fltarr(mx,my,mz)*one'
        call farray_append_aux_var(',ss_flucz',naux+naux_com < maux+maux_com)
      endif
!
!  Fluctuating squared sound speed = TT - \mean_xy(TT)
!
      if (lTT_flucz_as_aux) then
        if (iTT_flucz==0) then
          call farray_register_auxiliary('TT_flucz',iTT_flucz)
        else
          if (lroot) print*, 'register_energy: iTT_flucz = ', iTT_flucz
          call farray_index_append('iTT_flucz',iTT_flucz)
        endif
        if (lroot) write(15,*) 'TT_flucz = fltarr(mx,my,mz)*one'
        call farray_append_aux_var(',TT_flucz',naux+naux_com < maux+maux_com)
      endif
!
!  Shared variables.
!
      call put_shared_variable('hcond0',hcond0,caller='initialize_energy')
      call put_shared_variable('hcond1',hcond1)
      call put_shared_variable('Kbot',Kbot)
      call put_shared_variable('hcondxbot',hcondxbot)
      call put_shared_variable('hcondxtop',hcondxtop)
      call put_shared_variable('hcondzbot',hcondzbot)
      call put_shared_variable('hcondztop',hcondztop)
      call put_shared_variable('Fbot',Fbot)
      call put_shared_variable('Ftop',Ftop)
      call put_shared_variable('FbotKbot',FbotKbot)
      call put_shared_variable('FtopKtop',FtopKtop)
      call put_shared_variable('chi',chi)
      call put_shared_variable('chi_t',chi_t)
      call put_shared_variable('chit_prof1',chit_prof1)
      call put_shared_variable('chit_prof2',chit_prof2)
      call put_shared_variable('lmultilayer',lmultilayer)
      call put_shared_variable('lheatc_Kprof',lheatc_Kprof)
      call put_shared_variable('lheatc_Kconst',lheatc_Kconst)
      call put_shared_variable('lheatc_chiconst',lheatc_chiconst)
      call put_shared_variable('lviscosity_heat',lviscosity_heat)
      call put_shared_variable('lheatc_kramers',lheatc_kramers)
      call put_shared_variable('isothtop',isothtop)
      call put_shared_variable('cs2cool',cs2cool)
      call put_shared_variable('mpoly0',mpoly0)
      call put_shared_variable('mpoly1',mpoly1)
      call put_shared_variable('mpoly2',mpoly2)
      call put_shared_variable('lss_running_aver',lss_running_aver)
      call put_shared_variable('lhcond_global',lhcond_global)
      call put_shared_variable('lcool_prof_as_var',lcool_prof_as_var)
!      call put_shared_variable('lheatc_chit',lheatc_chit)

      if (.not.ldensity.or.lboussinesq) &
        call put_shared_variable('beta_glnrho_global',beta_glnrho_global,caller='register_energy')

    endsubroutine register_energy
!***********************************************************************
    subroutine initialize_energy(f)
!
!  Called by run.f90 after reading parameters, but before the time loop.
!
!  21-jul-02/wolf: coded
!  28-mar-13/axel: reinitialize_ss added
!  26-feb-13/MR  : added temperature rescaling
!  15-nov-16/fred: option to use z-profile for reinitialize_ss
!
      use BorderProfiles, only: request_border_driving
      use EquationOfState, only: get_soundspeed, select_eos_variable, get_gamma_etc
      use Gravity, only: gravz, g0, compute_gravity_star, z2
      use Initcond
      use HDF5_IO, only: output_profile
      use IO, only: read_profile
      use Mpicomm, only: mpibcast_real
      use SharedVariables, only: put_shared_variable, get_shared_variable
      use Sub, only: blob, write_zprof, step, cubic_step
      use File_io, only: file_exists
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      real, dimension (nzgrid) :: tmpz
      real, dimension (nx) :: tmpz_penc
      real :: beta1, beta0, TT_bcz, star_cte, cs2top_from_cool, ztop, zbot
      real :: dummy
      integer :: i, j, n, m, stat, lend, nn
      logical :: lnothing, exist, opend
      character(LEN=11) :: formtd
      real, pointer :: gravx
      character (len=*), parameter :: lnT_dat = 'driver/b_lnT.dat'
      real, dimension(:), pointer :: beta_glnrho_global_
      real :: gamma,gamma_m1,gamma1,cp,cp1
!
!  Check any module dependencies.
!
      if (.not. leos) call fatal_error('initialize_energy', &
            'EOS=noeos but entropy requires an EQUATION OF STATE for the fluid')
!
!  Logical variable lpressuregradient_gas shared with hydro modules.
!
      call get_shared_variable('lpressuregradient_gas',lpressuregradient_gas, &
                               caller='initialize_energy')
      if (ldensity) then
        call get_shared_variable('beta_glnrho_global',beta_glnrho_global_)
        beta_glnrho_global=beta_glnrho_global_
      endif
      call get_shared_variable('beta_glnrho_scaled',beta_glnrho_scaled)
!
      !!call get_shared_variable('rho0',rho0); lnrho0=log(rho0)
      !!call get_shared_variable('cs0',cs0); cs20=cs0**2
!
!  Tell the equation of state that we are here and what f variable we use.
!
      if (pretend_lnTT) then
        call select_eos_variable('lnTT',iss)
      else
        call select_eos_variable('ss',iss)
      endif
      if (ldensity.and..not.lstratz) then
        call get_shared_variable('mpoly',mpoly,caller='initialize_energy')
      else
        if (lroot) call warning('initialize_eos','mpoly not obtained from density, set impossible')
        if (.not.associated(mpoly)) allocate(mpoly); mpoly=impossible
      endif
!
!  Radiative diffusion: initialize flux etc.
!
!  Kbot and hcond0 are used interchangibly, so if one is
!  =impossible, set it to the other's value.
!
      if (T0_cgs/=0.) T0=real(T0_cgs/unit_temperature)
      if (ssmask1==0.) ssmask1=real(ssmask1_cgs/unit_entropy)
      if (ssmask2==0.) ssmask2=real(ssmask2_cgs/unit_entropy)
      if (hcond0==impossible) then
        if (Kbot==impossible) then
          hcond0=0.0
          Kbot=0.0
        else                    ! Kbot = possible
          hcond0=Kbot
        endif
      else                      ! hcond0 = possible
        if (Kbot==impossible) then
          Kbot=hcond0
        else
          call warning('initialize_energy','You should not set Kbot and hcond0 at the same time')
        endif
      endif
!
!  hcond0 is given by mixinglength_flux in the MLT case
!  hcond1 and hcond2 follow below in the block 'if (lmultilayer) etc...'
!
      if (mixinglength_flux/=0.0) then
        call get_gamma_etc(gamma); gamma1=1./gamma; gamma_m1=gamma-1.
        Fbot=mixinglength_flux
        hcond0=-mixinglength_flux*(mpoly0+1.)*gamma_m1*gamma1/gravz
        hcond1 = (mpoly1+1.)/(mpoly0+1.)
        hcond2 = (mpoly2+1.)/(mpoly0+1.)
        Kbot=hcond0
        lmultilayer=.true.  ! just to be sure...
        if (lroot) print*, 'initialize_energy: hcond0 given by mixinglength_flux=', hcond0, Fbot
      endif
!
!  Freeze entropy.
!
      if (lfreeze_sint) lfreeze_varint(iss) = .true.
      if (lfreeze_sext) lfreeze_varext(iss) = .true.
!
!  Make sure the top boundary condition for temperature (if cT is used)
!  knows about the cooling function or vice versa. For the most general
!  cooling profiles, cs2 at the top needs to be a weighted sum of
!  cs2cool and cs2cool2; this will take over if either cs2cool or
!  cs2cool2 are nonzero.
!  NOTE: this is still not correct for the cooling profile 'shell3'; a
!  workaround when using that profile may be to set the unused cool2
!  such that cool2>>cool
!
      if (lgravz .and. lrun) then
        if (cool+cool2/=0.) then
          cs2top_from_cool = (cool*cs2cool + cool2*cs2cool2)/(cool+cool2)
        else
!         KG: there is no cooling, so setting of cs2cool in the next if-else
!         KG: will not affect the simulation
          cs2top_from_cool = 0
        endif
!
        if (cs2top/=cs2top_from_cool) then
          if (lroot) print*,'initialize_energy: cs2top,cs2cool,cs2cool2=',cs2top,cs2cool,cs2cool2
          if (cs2top_from_cool /= 0.) then ! cs2top_from_cool is the value to go for
            if (lroot) print*,'initialize_energy: now set cs2top=(cool*cs2cool + cool2*cs2cool2)/(cool+cool2)'
            cs2top=cs2top_from_cool
          else                  ! cs2cool,cs2cool2=0, so go for cs2top
            if (lroot) print*,'initialize_energy: now set cs2cool=cs2top'
            cs2cool=cs2top
          endif
        endif
      endif
!
      if ((lgravz.or.lgravr) .and. lrun) then
!
!  Settings for fluxes.
!
        if (lmultilayer) then
!
!  Calculate hcond1,hcond2 if they have not been set in run.in.
!
          if (hcond1==impossible) hcond1 = (mpoly1+1.)/(mpoly0+1.)
          if (hcond2==impossible) hcond2 = (mpoly2+1.)/(mpoly0+1.)
!
!  Calculate Fbot if it has not been set in run.in.
!
          if (Fbot==impossible) then
            if (bcz12(iss,1)=='c1') then
              call get_gamma_etc(gamma,cp=cp); gamma_m1=gamma-1.
!
              Fbot=-gamma/(cp*gamma_m1)*hcond0*gravz/(mpoly0+1)
              if (lroot) print*, 'initialize_energy: Calculated Fbot = ', Fbot
            else
              Fbot=0.
            endif
          endif
          if (hcond0*hcond1/=0.0) then
            FbotKbot=Fbot/(hcond0*hcond1)
            hcondzbot=hcond0*hcond1
          else
            FbotKbot=0.0
          endif
!
!  Calculate Ftop if it has not been set in run.in.
!
          if (Ftop==impossible) then
            if (bcz12(iss,2)=='c1') then
              call get_gamma_etc(gamma,cp=cp); gamma_m1=gamma-1.
!
              Ftop=-gamma/(cp*gamma_m1)*hcond0*gravz/(mpoly0+1)
              if (lroot) print*, 'initialize_energy: Calculated Ftop = ',Ftop
            else
              Ftop=0.
            endif
          endif
          if (hcond0*hcond2/=0.0) then
            FtopKtop=Ftop/(hcond0*hcond2)
            hcondztop=hcond0*hcond2
          else
            FtopKtop=0.0
          endif
!
        else  ! lmultilayer=.false.
!
!  NOTE: in future we should define chiz=chi(z) or Kz=K(z) here.
!  Calculate hcond and FbotKbot=Fbot/K
!  (K=hcond is radiative conductivity).
!
!  Calculate Fbot if it has not been set in run.in.
!
          if (Fbot==impossible) then
            if (bcz12(iss,1)=='c1') then
              call get_gamma_etc(gamma); gamma_m1=gamma-1.
!
              Fbot=-gamma/(gamma_m1)*hcond0*gravz/(mpoly+1)
              if (lroot) print*, 'initialize_energy: Calculated Fbot = ', Fbot
!
              Kbot=gamma_m1/gamma*(mpoly+1.)*Fbot
              FbotKbot=gamma/gamma_m1/(mpoly+1.)
              if (lroot) print*, 'initialize_energy: Calculated Fbot,Kbot=', Fbot, Kbot
            ! else
            !! Don't need Fbot in this case (?)
            !  Fbot=-gamma/(gamma-1)*hcond0*gravz/(mpoly+1)
            !  if (lroot) print*, &
            !       'initialize_energy: Calculated Fbot = ', Fbot
            endif
          else
!
!  Define hcond0 from the given value of Fbot.
!
            if (bcz12(iss,1)=='c1') then
              call get_gamma_etc(gamma); gamma_m1=gamma-1.
!
              hcond0=-gamma_m1/gamma*(mpoly0+1.)*Fbot/gravz
              Kbot=hcond0
              FbotKbot=-gravz*gamma/gamma_m1/(mpoly0+1.)
              if (lroot) print*, 'initialize_energy: Calculated hcond0 = ', hcond0
            endif
          endif
!
!  Calculate Ftop if it has not been set in run.in.
!
          if (Ftop==impossible) then
            if (bcz12(iss,2)=='c1') then
              call get_gamma_etc(gamma); gamma_m1=gamma-1.
!
              Ftop=-gamma/(gamma_m1)*hcond0*gravz/(mpoly+1)
              if (lroot) print*, 'initialize_energy: Calculated Ftop = ', Ftop
              Ktop=gamma_m1/gamma*(mpoly+1.)*Ftop
              FtopKtop=gamma/gamma_m1/(mpoly+1.)
              if (lroot) print*,'initialize_energy: Ftop,Ktop=',Ftop,Ktop
            ! else
            !! Don't need Ftop in this case (?)
            !  Ftop=0.
            endif
          endif
!
        endif
!
! FbotKbot is required here for boundcond
!
      elseif (lgravx) then
        if ((lspherical_coords.or.lconvection_gravx).and.(.not.lread_hcond)) then
          if (iheatcond(1)=='K-const') then
            hcondxbot=hcond0
            hcondxtop=hcond0
            FbotKbot=Fbot/hcond0
            if (lroot) &
              print*,'initialize_energy: hcondxbot, hcondxtop, FbotKbot =', hcondxbot, hcondxtop, FbotKbot
          else
            if (lroot) call warning('initialize_energy', &
              'setting hcondxbot, hcondxtop, and FbotKbot is not implemented for iheatcond\=K-const')
          endif
        endif
      endif
!
!  Make sure all relevant parameters are set for spherical shell problems.
!
!
      if ((any(initss=='geo-kws').or.any(initss=='geo-benchmark')) .and. lcylindrical_coords) &
        call fatal_error('initialize_energy', "initial conditions 'geo-kws' and 'geo-benchmark'"// &
        achar(10)//"not meaningful for cylindrical coords")

      if (any(initss=='shell_layers') .and. .not.lcartesian_coords) &
        call fatal_error('initialize_energy', "initial condition 'shell_layers' only meaningful"// &
                         " for Cartesian coordinates")

      select case (initss(1))
        case ('geo-kws','geo-benchmark','shell_layers')
          if (lroot) print*, 'initialize_energy: set boundary temperatures for spherical shell problem'
!
          call get_gamma_etc(gamma,cp=cp); gamma_m1=gamma-1.; cp1=1./cp
!
!  Calculate temperature gradient from polytropic index.
!
          beta1=cp1*g0/(mpoly+1)*gamma/gamma_m1
!
!  Temperatures at shell boundaries.
!
          if (initss(1) == 'shell_layers') then
            if (hcond1==impossible) hcond1=(mpoly1+1.)/(mpoly0+1.)
            if (hcond2==impossible) hcond2=(mpoly2+1.)/(mpoly0+1.)
            beta0=cp1*g0/(mpoly0+1)*gamma/gamma_m1
            beta1=cp1*g0/(mpoly1+1)*gamma/gamma_m1
            T0=cs20/gamma_m1       ! T0 defined from cs20
            TT_ext=T0
            TT_bcz=TT_ext+beta0*(1./r_bcz-1./r_ext)
            TT_int=TT_bcz+beta1*(1./r_int-1./r_bcz)
            cs2top=cs20
            cs2bot=gamma_m1*TT_int
          else
            lmultilayer=.false.    ! to ensure that hcond=cte
            if (T0/=0.0) then
              TT_ext=T0            ! T0 defined in start.in for geodynamo
            else
              TT_ext=cs20/gamma_m1 ! T0 defined from cs20
            endif
            TT_int=TT_ext+beta1*(1./r_int-1./r_ext)
          endif
!
!  Set up cooling parameters for spherical shell in terms of sound speeds
!
          call get_soundspeed(TT_ext,cs2_ext)
          call get_soundspeed(TT_int,cs2_int)
          cs2cool=cs2_ext
          if (lroot) then
            print*,'initialize_energy: g0,mpoly,beta1',g0,mpoly,beta1
            print*,'initialize_energy: TT_int, TT_ext=',TT_int,TT_ext
            print*,'initialize_energy: cs2_ext, cs2_int=',cs2_ext, cs2_int
          endif
!
        case ('star_heat')
          if (hcond1==impossible) hcond1=(mpoly1+1.)/(mpoly0+1.)
          if (hcond2==impossible) hcond2=(mpoly2+1.)/(mpoly0+1.)
          if (lroot) print*,'initialize_energy: set cs2cool=cs20'
          cs2cool=cs20
          cs2_ext=cs20
!
!  Compute the gravity profile inside the star.
!
          call get_gamma_etc(gamma); gamma1=1./gamma
          star_cte=(mpoly0+1.)/hcond0*(1.-gamma1)
          call compute_gravity_star(f, wheat, luminosity, star_cte)
!
        case ('piecew_poly_cylind')
          if (bcx12(iss,1)=='c1') then
            call get_shared_variable('gravx', gravx, caller='initialize_energy')
            call get_gamma_etc(gamma); gamma_m1=gamma-1.
!
            Fbot=-gamma/gamma_m1*hcond0*gravx/(mpoly0+1.)
            FbotKbot=-gamma/gamma_m1*gravx/(mpoly0+1.)
          endif
          cs2cool=cs2top
!
        case ('single_polytrope')
          if (cool/=0.) cs2cool=cs0**2
          mpoly=mpoly0  ! needed to compute Fbot when bc=c1 (L383)
!
        case ('isothermal')
          ! this should be general
          if (T0==0) then
            call get_gamma_etc(gamma); gamma_m1=gamma-1.
            T0=cs20/gamma_m1
          endif
       endselect
!
!  Turn off pressure gradient term and advection for 0-D runs.
!
      if (nwgrid==1) then
        lpressuregradient_gas=.false.
        ladvection_entropy=.false.
        if (lroot) print*,'initialize_energy: 0-D run, turned off pressure gradient and advection of entropy'
      endif
!
!  reinitialize entropy
!
      if (reinitialize_ss) then
        do j=1,ninit
          select case (initss(j))
          case ('blob')
            call blob(ampl_ss(j),f,iss,radius_ss(j),center1_x(j),center1_y(j),center1_z(j),radius_ss_x(j))
          case ('TTrescl')
            call rescale_TT_in_ss(f)
          case ('rescale-TT-ideal')
            call rescale_TT_ideal_ss(f)
          case ('zprofile')
            inquire(file='zprof.txt',exist=exist)
            if (exist) then
              inquire(file='zprof.txt',FORMATTED=formtd)
              inquire(file='zprof.txt',OPENED=opend)
              if (.not.opend) open(31,file='zprof.txt',form=formtd)
            else
              inquire(file=trim(directory)//'/zprof.ascii',exist=exist)
              if (exist) then
                open(31,file=trim(directory)//'/zprof.ascii')
                formtd='FORMATTED'
              else
                call fatal_error('initialize_energy','error - no zprof.* input file')
              endif
            endif
            if (formtd=='FORMATTED') then
              do n=1,nzgrid
                read(31,*,iostat=stat) tmpz(n)
                if (stat<0) exit
              enddo
            else
              read(31,iostat=stat) dummy,tmpz  !Why dummy?
              if (stat/=0) call fatal_error_local('initialize_energy','IO error when reading'// &
                                                  'zprof.txt')
            endif
            close(31)
            do n=n1,n2
              f(:,:,n,iss)=f(:,:,n,iss)+tmpz(n-nghost+nz*ipz)
            enddo
          case ('wave-pressure-equil')
            call get_gamma_etc(cp=cp); cp1=1./cp
            do n=n1,n2; do m=m1,m2
              tmpz_penc=ampl_ss(j)*cos(kx_ss*x(l1:l2))*cos(ky_ss*y(m))*cos(kz_ss*z(n))
              f(l1:l2,m,n,iss)=f(l1:l2,m,n,iss)+ss_const+tmpz_penc
              if (ldensity_nolog) then
                tmpz_penc=1./exp(cp1*tmpz_penc)
                f(l1:l2,m,n,irho)=f(l1:l2,m,n,irho)*tmpz_penc
                if (lreference_state) &
                  f(l1:l2,m,n,irho)=f(l1:l2,m,n,irho)-(1.-tmpz_penc)*reference_state(:,iref_rho)
              else
                f(l1:l2,m,n,ilnrho)=f(l1:l2,m,n,ilnrho)-cp1*tmpz_penc
              endif
            enddo; enddo
          case default
          endselect
        enddo
      endif
!
!  Read entropy profile (used for cooling to reference profile)
!
      if (lcooling_ss_mz .and. lrun) call read_profile('ss_mz', 'z', ss_mz, mz, lhas_ghost=.true.)
!
!  Initial temperature profile is given in ln(T) in [K] over z in [Mm].
!
      if (lheatc_corona .or. tdown/=0.) then
        if (lroot) then
          inquire(IOLENGTH=lend) dummy
          open (10,file=lnT_dat,form='unformatted',status='unknown',recl=lend*prof_nz)
          read (10) prof_lnT
          read (10) prof_z
          close (10)
        endif
        call mpibcast_real(prof_lnT, prof_nz)
        call mpibcast_real(prof_z, prof_nz)
!
        prof_lnT = prof_lnT - log(real(unit_temperature))
        if (unit_system == 'SI') then
          prof_z = real(prof_z * 1.e6 / unit_length)
        elseif (unit_system == 'cgs') then
          prof_z = real(prof_z * 1.e8 / unit_length)
        endif
      endif
!
      if (any(cooltype==(/'shell_mean_yz      ','shell_mean_yz2     ','shell_mean_downflow'/))) &
          call read_cooling_profile_x(cs2cool_x)
!
      if (lcooling_general.and.cooling_profile=='from_file_z') then
        call read_cooling_profile_z(cool_prof_z_from_file)
      endif
!
!  Initialize heat conduction.
!
      lheatc_Kprof=.false.
      lheatc_Kconst=.false.
      lheatc_sfluct=.false.
      lheatc_chiconst=.false.
      lheatc_tensordiffusion=.false.
      lheatc_spitzer=.false.
      lheatc_hubeny=.false.
      lheatc_kramers=.false.
      lheatc_corona=.false.
      lheatc_shock=.false.
      lheatc_shock2=.false.
      lheatc_shock_profr=.false.
      lheatc_hyper3ss=.false.
      lheatc_hyper3ss_polar=.false.
      lheatc_hyper3ss_mesh=.false.
      lheatc_hyper3ss_aniso=.false.
      lheatc_smagorinsky=.false.
      lheatc_chit=.false.
      lenergy_slope_limited=.false.
!
      lnothing=.false.
!
!  Select which radiative heating we are using.
!
      if (lroot) print*,'initialize_energy: nheatc_max,iheatcond=',nheatc_max,iheatcond(1:nheatc_max)
      do i=1,nheatc_max
        select case (iheatcond(i))
        case ('K-profile')
          lheatc_Kprof=.true.
          if (lroot) print*, 'heat conduction: K-profile'
        case ('K-const')
          lheatc_Kconst=.true.
          if (lroot) print*, 'heat conduction: K=cte'
        case ('sfluct')
          lheatc_sfluct=.true.
          if (lroot) print*, 'heat conduction: work purely on s fluctuations'
        case ('chi-const')
          lheatc_chiconst=.true.
          if (lroot) print*, 'heat conduction: constant chi'
        case ('chi-cspeed')
          lheatc_chi_cspeed=.true.
          if (lroot) print*, 'heat conduction: chi scaled with c_s'
        case ('sqrtrhochi-const')
          lheatc_sqrtrhochiconst=.true.
          if (lroot) print*, 'heat conduction: constant sqrt(rho)*chi'
        case ('tensor-diffusion')
          lheatc_tensordiffusion=.true.
          if (lroot) print*, 'heat conduction: tensor diffusion'
        case ('spitzer')
          lheatc_spitzer=.true.
          if (lroot) print*, 'heat conduction: spitzer'
        case ('hubeny')
          lheatc_hubeny=.true.
          if (lroot) print*, 'heat conduction: hubeny'
        case ('kramers')
          lheatc_kramers=.true.
          if (lroot) print*, 'heat conduction: kramers'
        case ('chit')
          lheatc_chit=.true.
          if (lroot) print*, 'heat conduction: chit'
        case ('corona')
          lheatc_corona=.true.
          if (lroot) print*, 'heat conduction: corona'
        case ('shock')
          lheatc_shock=.true.
          if (lroot) print*, 'heat conduction: shock'
          if (.not. lshock) call fatal_error('initialize_energy','shock diffusivity but SHOCK=noshock')
        case ('shock2')
          lheatc_shock2=.true.
          if (lroot) print*, 'heat conduction: shock'
          if (.not. lshock) call fatal_error('initialize_energy','shock diffusivity but SHOCK=noshock')
        case ('chi-shock-profr')
          lheatc_shock_profr=.true.
          if (lroot) print*, 'initialize_energy: shock with a radial profile'
          if (.not. lshock) call fatal_error('initialize_energy','shock diffusivity but SHOCK=noshock')
        case ('hyper3_ss','hyper3')
          lheatc_hyper3ss=.true.
          if (lroot) print*, 'heat conduction: hyperdiffusivity of ss'
        case ('hyper3_aniso','hyper3-aniso')
          if (lroot) print*, 'heat conduction: anisotropic hyperdiffusivity of ss'
          lheatc_hyper3ss_aniso=.true.
        case ('hyper3_cyl','hyper3-cyl','hyper3-sph','hyper3_sph')
          lheatc_hyper3ss_polar=.true.
          if (lroot) print*, 'heat conduction: hyperdiffusivity of ss'
        case ('hyper3-mesh','hyper3_mesh')
          lheatc_hyper3ss_mesh=.true.
          if (lroot) print*, 'heat conduction: hyperdiffusivity of ss'
        case ('smagorinsky')
          lheatc_smagorinsky=.true.
          if (lroot) print*, 'heat conduction: smagorinsky'
        case ('entropy-slope-limited')
          lenergy_slope_limited=.true.
          if (lroot) print*, 'heat conduction: slope limited diffusion'
          if (lroot) print*, 'heat conduction: using ',trim(div_sld_ene),' order'
        case ('nothing')
          if (lroot .and. (.not. lnothing)) print*,'heat conduction: nothing'
        case default
          call fatal_error('initialize_energy','no such iheatcond: '//trim(iheatcond(i)))
        endselect
        lnothing=.true.
      enddo
!
!  A word of warning...
!
      if (hcond0==impossible) hcond0=0.

      if  (lheatc_sfluct) then
        if (chi_t==0.) call fatal_error("initialize_energy","chi_t must not be 0")
        if (.not.(lcalc_ssmean .or. lcalc_ssmeanxy)) &
          call fatal_error("initialize_energy","lcalc_ssmean(xy) needed")
      endif
      if (lheatc_hubeny) then
        if (nzgrid>1) call not_implemented('initialize_energy','opacity in 3D for Hubeny conduction')
        if (pretend_lnTT) call not_implemented('initialize_energy','Hubeny conduction for pretend_lnTT = T')
      endif
      if ((lheatc_chi_cspeed.or.lheatc_chiconst) .and. (chi==0.0 .and. chi_t==0.0)) &
        call warning('initialize_energy','chi and chi_t are zero')
      if (lheatc_sqrtrhochiconst .and. (chi_rho==0.0 .and. chi_t==0.0)) &
        call warning('initialize_energy','chi_rho and chi_t are zero')
      if (chi_t==0.0.and.chit_aniso/=0.0) then
        call warning('initialize_energy','nonzero chit_aniso makes no sense with zero chi_t! Set to zero.')
        chit_aniso=0.
      endif
      if (all(iheatcond=='nothing') .and. hcond0/=0.) &
        call warning('initialize_energy', 'No heat conduction, but hcond0 /= 0')
      if (lheatc_Kconst .and. Kbot==0.0) call warning('initialize_energy','Kbot is zero')
      if ((lheatc_spitzer.or.lheatc_corona) .and. (Kgpara==0.0 .or. Kgperp==0.0) ) &
        call warning('initialize_energy','Kgperp or Kgpara is zero')
      if (lheatc_kramers) then
        if (dhcond0_kramers/=0.0 .and. tau_kramers<=0.0) &
          call fatal_error('initialize_energy','tau_kramers must be positive when dhcond0_kramers is nonzero')
        if (hcond0_kramers==0.0 .and. dhcond0_kramers==0.0) call warning('initialize_energy','hcond0_kramers is zero')
      endif
      if (lheatc_smagorinsky .and. Pr_smag1==0.0) call warning('initialize_energy','Pr_smag1 is zero')
      if (lheatc_hyper3ss .and. chi_hyper3==0.0) call warning('initialize_energy','chi_hyper3 is zero')
      if (lheatc_hyper3ss_polar .and. chi_hyper3==0.0) call warning('initialize_energy','chi_hyper3 is zero')
      if (lheatc_hyper3ss_mesh .and. chi_hyper3_mesh==0.0) call warning('initialize_energy','chi_hyper3_mesh is zero')
      if (lheatc_shock .and. chi_shock==0.0) call warning('initialize_energy','chi_shock is zero')
      if (lheatc_shock2 .and. chi_shock2==0.0) call warning('initialize_energy','chi_shock2 is zero')
      if (lheatc_shock_profr .and. chi_shock==0.0) call warning('initialize_energy','chi_shock is zero')

      if ( (lheatc_hyper3ss_aniso) .and.  &
           ((chi_hyper3_aniso(1)==0. .and. nxgrid/=1 ).or. &
            (chi_hyper3_aniso(2)==0. .and. nygrid/=1 ).or. &
            (chi_hyper3_aniso(3)==0. .and. nzgrid/=1 )) ) &
           call fatal_error('initialize_energy','a diffusivity coefficient of chi_hyper3 is zero')
!
!  Dynamical hyper-diffusivity operates only for mesh formulation of hyper-diffusion
!
      if (ldynamical_diffusion.and..not.lheatc_hyper3ss_mesh) call fatal_error("initialize_energy", &
             "Dynamical diffusion requires mesh hyper heat conductivity, set iheatcond='hyper3-mesh'")
!
      lcalc_heat_cool = ((luminosity/=0.0) .or. (cool/=0.0) .or. &
                         (tau_cor/=0.0) .or. (tauheat_buffer/=0.0) .or. &
                         heat_uniform/=0.0 .or. heat_gaussianz/=0.0 .or. &
                         heat_gaussianblob/=0.0 .or. tau_cool/=0.0 .or. &
                         tau_cool_ss/=0.0 .or. tau_relax_ss/=0.0 .or. &
                         cool_uniform/=0.0 .or. cool_newton/=0.0 .or. &
                         (cool_ext/=0.0 .and. cool_int/=0.0) .or. lturbulent_heat .or. &
                         (tau_cool2 /=0.0) .or. lheat_cool_gravz .or. heat_int/=0.0)
!
! Set the constants
!
      if (lcalc_heat_cool.and.ltau_cool_variable.and.tau_cool/=0.0) then
        tau1_cool=1./tau_cool
        if (lphotoelectric_heating) rho01=1./rho0
      endif

      if (lgravz .and. (.not.lcooling_general) .and. &
          ( (luminosity/=0.) .or. (cool/=0.) .or. lheat_cool_gravz ) ) then
!
!  Allow for different cooling profile functions.
!  The gaussian default is rather broad and disturbs the entire interior.
!
        if (lroot) print*, 'cooling_profile,z2,wcool,cs2cool=',cooling_profile, z2, wcool, cs2cool
        select case (cooling_profile)
        case ('gaussian')
          ztop = xyz1(3)
          profz_cool = exp(-0.5*((ztop-z(n1:n2))/wcool)**2)
        case ('step')
          profz_cool = step(z(n1:n2),z2,wcool)
        case ('step2')
          profz_cool = step(z(n1:n2),zcool,wcool)
        case ('cubic_step')
          profz_cool = cubic_step(z(n1:n2),z2,wcool)
        case ('surfcool')
          profz_cool = 1.+tanh((z(n1:n2)-zcool)/(wcool))
        case ('volheat_surfcool')
          profz_cool  =  exp(-0.5*((zcool -z(n1:n2))/wcool)**2)
          profz1_cool = -exp(-0.5*((zcool1-z(n1:n2))/wcool1)**2)
!
!  Step-local-patches: add localized cooling patches to launch plume.
!  With lcooling_to_cs2cool=T, the overall cooling identical to cooling
!  profile 'step' is applied additionally.
!
        case ('step-local-patches')
          profz_cool = step(z(n1:n2),z2,wcool)
!
!  Compute new patch positions only if in a fresh run or if requested.
!
          if (t <= 0 .or. lnew_cooling_patches .or. lread_oldsnap_nocoolprof) then
            if (lroot) print*,'Setting up new cooling profile.'
            call initialize_cooling_patches(xpatch,ypatch)
            do nn=1,ncool_patch
              do n=n1,n2; do m=m1,m2
                tmpz_penc = step(z(n),zcool,wcool)*exp(-0.5*((ypatch(nn)-y(m))**2 &
                     + (xpatch(nn)-x(l1:l2))**2)/wpatch**2)
                f(l1:l2,m,n,icool_prof) =  f(l1:l2,m,n,icool_prof) + tmpz_penc
              enddo; enddo
            enddo
          else
            if (lroot) print*,'Using existing cooling profile from f-array'
          endif
          lcooling_patches=.true.
!
!  Cooling with a profile linear in z (unstable).
!
        case ('lin-z')
          profz_cool=z(n1:n2)/wcool
        case default
          call fatal_error('initialize_energy','no such cooling_profile: '//trim(cooling_profile))
        endselect
        profz_cool = cool*profz_cool

        !TP: profz1_cool does not a defined value if cooling_profile is not volheat_surfcool
        !    so will get error when debug flags are enabled if I don't mask this computation
        if(cooling_profile == 'volheat_surfcool') then
          profz1_cool = cool1*profz1_cool
        endif

        if (luminosity/=0.0) then
!
!  Heating profile, normalised, so volume integral = 1.
!
          zbot = xyz0(3)
          profz_heat = luminosity*exp(-0.5*((z(n1:n2)-zbot)/wheat)**2)/(sqrt(pi/2.)*wheat)
          if (nygrid==1.and.nxgrid>1) then
            profz_heat = profz_heat/Lx
          elseif (nxgrid==1.and.nygrid>1) then
            profz_heat = profz_heat/Ly
          elseif (nxgrid>1.and.nygrid>1) then
            profz_heat = profz_heat/(Lx*Ly)
          endif
        endif
!
!  Write out cooling profile.
!
        call output_profile('cooling_profile',z(n1:n2),profz_cool,'z',lsave_name=.true.)
      endif
!
! Cooling profile is written at run not start. This makes sure global and pde cooling profiles 
! Both are outputted as zeroes.
!
      if (lstart .and. lcool_prof_as_var) f(:,:,:,icool_prof)=0.


      if (rcool==0.) rcool=r_ext
      if (rcool2==0.) rcool2=r_ext

      if (lgravx .and. lspherical_coords .and. (.not.lcooling_general) .and. &
          (luminosity/=0. .or. cool/=0)) then
!
!  Normalised central heating profile so volume integral = 1.
!
        if (nzgrid==1) then
!
!  2-D heating profile
!
          profr_heat = exp(-0.5*(x(l1:l2)/wheat)**2) * (2*pi*wheat**2)**(-1.)
        else
!
!  3-D heating profile
!
          profr_heat = exp(-0.5*(x(l1:l2)/wheat)**2) * (2*pi*wheat**2)**(-1.5)
        endif
        profr_heat = luminosity*profr_heat
!
!  Pick type of cooling.
!
        select case (cooltype)
        case ('shell2')
!
!  Heating/cooling with two cooling layers on top of each other
!
          profr2_cool= step(x(l1:l2),rcool2,wcool2)
          profr_cool = step(x(l1:l2),rcool,wcool)-profr2_cool
!
!  Similar to shell2, it cools/heats to defined profile
!
        case ('shell3')
          profr_cool = step(x(l1:l2),rcool,wcool)
          profr2_cool = cs2cool + abs(cs2cool2-cs2cool)*step(x(l1:l2),rcool2,wcool2)
!
!  Cool the mean temperature toward a specified profile stored in a file
!  Cool only downflows toward a specified profile stored in a file
!
        case ('shell','shell_mean_yz','shell_mean_yz2','shell_mean_downflow')
!
!  Heating/cooling at shell boundaries.
!
          profr_cool = step(x(l1:l2),rcool,wcool)
!
!  Latitude dependent heating/cooling: imposes a latitudinal variation
!  of temperature proportional to cos(theta) at each depth. deltaT gives
!  the amplitude of the variation between theta_0 and the equator.
!
        case ('latheat')
          profr_cool = step(x(l1:l2),rcool1,wcool)-step(x(l1:l2),rcool2,wcool)
          profr1_cool= 1.+deltaT*cos(2.*pi*(y(m)-y0)/Ly)
!
!  Radial double-gaussian internal heating/cooling profile
!
        case ('volheat_surfcool')
          profr_cool = exp(-0.5*((x(l1:l2)-rcool)/wcool)**2)
          profr1_cool = exp(-0.5*((x(l1:l2)-rcool1)/wcool1)**2)
!
!  Latitude dependent heating/cooling (see above) plus additional cooling
!  layer on top.
!
        case ('shell+latheat','shell+latss')
!
!  Enforce latitudinal gradient of entropy plus additional cooling
!  layer on top.
!
          profr_cool = step(x(l1:l2),rcool1,wcool)-step(x(l1:l2),rcool2,wcool)
          profr1_cool= 1.+deltaT*cos(2.*pi*(y(m)-y0)/Ly)
          profr2_cool= step(x(l1:l2),rcool,wcool)
!
        case default
          call fatal_error('initialize_energy','no such cooltype: '//trim(cooltype))
        endselect
        profr_cool=cool*profr_cool

      endif

      if (lconvection_gravx) then
!
!  Normalised central heating profile so volume integral = 1.
!
        if (nzgrid == 1) then
!
!  2-D heating profile.
!
          profx_heat = exp(-0.5*(x(l1:l2)/wheat)**2) * (2*pi*wheat**2)**(-1.)
        else
!
!  3-D heating profile.
!
          profx_heat = exp(-0.5*(x(l1:l2)/wheat)**2) * (2*pi*wheat**2)**(-1.5)
        endif
        profx_heat = luminosity*profx_heat

      endif
!
!  Compute profiles of hcond and corresponding grad(log(hcond)).
!
      if (lheatc_Kprof) then
!
!  For backwards compatibility!
!
        if (.not.lread_hcond) then
          if (lhcond_global) then
            if (file_exists('hcond_glhc.dat').or.file_exists('hcond_glhc.ascii')) then
              call warning('initialize_energy','lhcond_global=T, but file hcond_glhc.* exists:'// &
                           ' assuming lread_hcond=T and lhcond_global=F')
              lhcond_global=.false.; lread_hcond=.true.
            endif
          endif

          if (lroot.and.hcond0==0..and..not.(lread_hcond.or.lhcond_global)) &
               call warning('initialize_energy', 'hcond0 is zero and no profile read in, '// &
               'and lhcond_global=F')
        endif

        if (lread_hcond) then
          if (lspherical_coords .or. lconvection_gravx) then   ! .or. lgravx ?
            call read_hcond(nx,nxgrid,ipx,hcondxtop,hcondxbot)   ! no scaling by hcond0!
          elseif (lgravz) then
            call read_hcond(nz,nzgrid,ipz,hcondztop,hcondzbot)   ! no scaling by hcond0!
          endif
        elseif (hcond0/=0.) then
          if (lgravz.and.lmultilayer) then
            call get_gravz_heatcond      ! scaling with hcond0!
            call write_zprof('hcond',hcond_prof)
            call write_zprof('gloghcond',dlnhcond_prof)
          elseif (lgravx.and.lmultilayer) then           ! i.or. coord_system=='spherical' .or. lconvection_gravx  ?
            call get_gravx_heatcond      ! no scaling by hcond0!
          elseif (lhcond_global) then
!
!  Heat conductivity stored globally when not depending on only one coordinate:
!  compute hcond and glhc and put the results in f-array.
!
!  i.e. sphere or cylinder in a box !?
!
            do n=n1,n2; do m=m1,m2
              call get_prof_pencil(f(l1:l2,m,n,iglobal_hcond),f(l1:l2,m,n,iglobal_glhc:iglobal_glhc+2), &
                                   lsphere_in_a_box.or.lcylinder_in_a_box, &
!                                   hcond0,hcond1,hcond2,r_int,r_ext,llog=.true.)  ! scaling by hcond0!
!PJK: There is no scaling with hcond0 in this case even if llog=.true. in get_prof_pencil,
!PJK: so it is assumed that glhc is already the logarithmic one.
                                   hcond0,hcond1,hcond2,r_int,r_ext,llog=.false.)  ! no scaling by hcond0
            enddo; enddo
          endif

          if (chi_t/=0.) call warning('initialize_energy', &
                         'certain combinations of hcond0 and chi_t can be unphysical')
          if (chit_aniso/=0.) call warning('initialize_energy', &
                         'certain combinations of hcond0 and chit_aniso can be unphysical')
        endif

        if (chi_t/=0. .and. .not.lgravz) then
          if (chit_aniso/=0.0) call chit_aniso_profile
        endif

      endif

      if (chi_t/=0..or.chi_t0/=0.) then
        if (lheatc_chiconst.or.lheatc_Kprof.or.lheatc_kramers.or. &
            (lheatc_chit.and.(lchit_total.or.lchit_mean))) call chit_profile
      endif

      if (lslope_limit_diff) then
        if (lsld_char_cslimit) w_sldrat2=w_sldchar_ene2**2./(w_sldchar_ene**2.+tini)
!
        if (lsld_char_wprofr) then
          fact_wsld=1 + (w_sldchar_ene2/w_sldchar_ene-1.)*(x/w_sldchar_ene_r0)**w_sldchar_ene_p
        else
          fact_wsld=1.
        endif
      endif
!
!  Compute profiles. Diffusion of total and mean use the same profile.
!
      if (chi_t1/=0.and.lheatc_chit.and.lchit_fluct) call chit_profile_fluct
!
!  Tell the BorderProfiles module if we intend to use border driving, so
!  that the module can request the right pencils.
!
      if (borderss=='initial-temperature') then
        call request_border_driving((/'initial-condition'/),'initialize_energy',ilnrho,iss)
      else
        call request_border_driving((/borderss/),'initialize_energy',iss)
      endif

      if (lheatc_kramers) then
        call put_shared_variable('hcond0_kramers',hcond0_kramers)
        call put_shared_variable('nkramers',nkramers)
        call put_shared_variable('chimax_kramers',chimax_kramers)
        call put_shared_variable('chimin_kramers',chimin_kramers)
      else
        idiag_Kkramersm=0; idiag_Kkramersmx=0; idiag_Kkramersmz=0
        idiag_fradz_kramers=0; idiag_fradx_kramers=0; idiag_fradxy_kramers=0
        idiag_chikrammin=0; idiag_chikrammax=0
      endif

      if (lheatc_Kconst) then
        hcond_Kconst=merge(1.,tau_diff,tau_diff==0)
        hcond_Kconst=Kbot/hcond_Kconst
      endif

      if (.not.(lheatc_Kprof.or.lheatc_kramers)) idiag_fturbxy=0
      if (.not.(lheatc_Kprof.or.lheatc_chiconst.or.lheatc_kramers.or.lheatc_smagorinsky)) idiag_fturbz=0
      if (.not.lheatc_chiconst) then
        idiag_fradz_constchi=0
        idiag_fradr_constchixy=0
      endif
      if (.not.(lheatc_Kprof.or.lheatc_Kconst)) idiag_fradmx=0
      if (.not.lheatc_chiconst) idiag_fradx_constchi=0

      if (.not.lheatc_Kprof) then
        idiag_fradz_Kprof=0; idiag_fturbmx=0; idiag_fradxy_Kprof=0
        idiag_fradymxy_Kprof=0; idiag_fturbymxy=0
        idiag_fturbrxy=0; idiag_fturbthxy=0
      endif

      if (.not.lheatc_chit) then
        idiag_fturbtz=0; idiag_fturbmz=0; idiag_fturbfz=0
      endif

      if (.not.lstart) then
        if (lFenth_as_aux.and..not. lcalc_cs2mz_mean_diag) &
             call fatal_error('initialize_energy','need to set lcalc_cs2mz_mean_diag=T'// &
                              ' in entropy_run_pars for enthalpy diagnostics')
!
        if ((idiag_Fenthz/=0 .or. idiag_Fenthupz/=0 .or. idiag_Fenthdownz/=0).and..not.lFenth_as_aux) &
            call fatal_error('initialize_energy','need to set lFenth_as_aux=T'// &
                             ' in entropy_run_pars for enthalpy diagnostics')
!
        if ((idiag_ssf2mz/=0 .or. idiag_ssf2upmz/=0 .or. idiag_ssf2downmz/=0).and..not.lss_flucz_as_aux) &
            call fatal_error('initialize_energy','need to set lss_flucz_as_aux=T'// &
                             ' in entropy_run_pars for entropy fluctuation diagnostics')
!
        if ((idiag_TTf2mz/=0 .or. idiag_TTf2upmz/=0 .or. idiag_TTf2downmz/=0).and..not.lTT_flucz_as_aux) &
            call fatal_error('initialize_energy','Need to set lTT_flucz_as_aux=T'// &
                             ' in entropy_run_pars for temperature fluctuation diagnostics')
      endif
!
!  Check if reduced sound speed is used
!
      if (ldensity) then
        call get_shared_variable('lreduced_sound_speed',lreduced_sound_speed)
        if (lreduced_sound_speed) then
          call get_shared_variable('reduce_cs2',reduce_cs2)
          call get_shared_variable('lscale_to_cs2top',lscale_to_cs2top)
        endif
      endif
!
      if (llocal_iso) call fatal_error('initialize_energy', &
           'llocal_iso switches on the local isothermal approximation. '// &
           'Use ENERGY=noenergy in src/Makefile.local')
!
!  Get reference_state. Requires that density is initialized before energy.
!
      if (lreference_state) call get_shared_variable('reference_state',reference_state)
!
!  Allow for possibility to enhance/diminish bottom temperature by a factor
!
      if (TTbot_factor/=1.) then
        if (lroot) print*,'cs2bot,TTbot_factor=', cs2bot, TTbot_factor
        cs2bot=cs2bot*TTbot_factor
      endif
!
      if (pretend_lnTT) then
        if (tau_ss_exterior/=0.0) &
          call not_implemented('initialize_energy','tau_ss_exterior for pretend_lnTT = T')
!
        if (lheatc_corona.or.tdown/=0.0) &
          call not_implemented('initialize_energy','newton_cool for pretend_lnTT=T')
!
        if (lcalc_heat_cool) call not_implemented('initialize_energy','calc_heat_cool for pretend_lnTT=T')
      endif

!
    endsubroutine initialize_energy
!***********************************************************************
    subroutine rescale_TT_in_ss(f)
!
! rescales implicitly temperature according to
! S := c_P*log(rescale_TTmeanxy)/gamma + <S>_z + (S-<S>_z)/rescale_TTmeanxy
!
!  26-feb-13/MR: coded following Axel's recipe
!
      use EquationOfState, only: get_gamma_etc
!
      real, contiguous, dimension(:,:,:,:), intent(INOUT) :: f
!
      real, dimension(mx,my) :: ssmxy
      integer :: n
      real :: fac
      real :: cv
!
      call get_gamma_etc(cv=cv)
!
      if (rescale_TTmeanxy==1.) return
      if (rescale_TTmeanxy<=0.) call fatal_error('rescale_TT_in_ss','rescale_TTmeanxy<=0')
!
      call calc_ssmeanxy(f,ssmxy)
!
      fac = log(rescale_TTmeanxy)*cv
!
      do n=n1,n2
        f(:,:,n,iss) = (f(:,:,n,iss)-ssmxy)/rescale_TTmeanxy + ssmxy + fac
      enddo
!
    endsubroutine rescale_TT_in_ss
!***********************************************************************
    subroutine rescale_TT_ideal_ss(f)
!
! rescales implicitly temperature by factor rescale_TT according to ideal gas law
!
!  26-feb-13/FAG: coded to conserve pressure when gas density is rescaled by
!                 factor 1/rescale_TT
!
      use EquationOfState, only: get_gamma_etc
!
      real, contiguous, dimension(:,:,:,:), intent(INOUT) :: f
!
      real :: fac
      real :: cv, cp
!
      call get_gamma_etc(cv=cv,cp=cp)
!
      if (rescale_TT==1.) return
      if (rescale_TT<=0.) call fatal_error('rescale_TT_ideal_ss','rescale_TT<=0')
!
      fac = log(rescale_TT)*cv/cp
!
      f(:,:,:,iss) = f(:,:,:,iss) + fac
!
    endsubroutine rescale_TT_ideal_ss
!***********************************************************************
    subroutine read_energy_init_pars(iomsg)
!
      use File_io, only: parallel_unit
!
      character(LEN=*), intent(out) :: iomsg
      integer :: iostat
!
      read(parallel_unit, NML=entropy_init_pars, IOSTAT=iostat, IOMSG=iomsg)
      if (iostat==0) iomsg=""
!
    endsubroutine read_energy_init_pars
!***********************************************************************
    subroutine write_energy_init_pars(unit)
!
      integer, intent(in) :: unit
!
      write(unit, NML=entropy_init_pars)
!
    endsubroutine write_energy_init_pars
!***********************************************************************
    subroutine read_energy_run_pars(iomsg)
!
      use File_io, only: parallel_unit
!
      character(LEN=*), intent(out) :: iomsg
      integer :: iostat
!
      read(parallel_unit, NML=entropy_run_pars, IOSTAT=iostat, IOMSG=iomsg)
      if (iostat==0) iomsg=""
!
    endsubroutine read_energy_run_pars
!***********************************************************************
    subroutine write_energy_run_pars(unit)
!
      integer, intent(in) :: unit
!
      write(unit, NML=entropy_run_pars)
!
    endsubroutine write_energy_run_pars
!***********************************************************************
    subroutine init_energy(f)
!
!  Initial condition for entropy.
!
!  07-nov-2001/wolf: coded
!  24-nov-2002/tony: renamed for consistancy (i.e. init_[variable name])
!  20-jan-2015/MR: changes for use of reference state
!
      use SharedVariables, only: get_shared_variable
      use EquationOfState, only: isothermal_entropy, eoscalc, isothermal_lnrho_ss, cs20, lnrho0, lnTT0, get_gamma_etc
      use Density, only: mean_density
!
      use General, only: itoa
      use Gravity
      use Initcond
      use InitialCondition, only: initial_condition_ss
      use Sub
!
      real, contiguous, dimension(:,:,:,:) :: f
      intent(inout) :: f
!
      real, dimension (nx) :: tmp,pot
      real, dimension (nx) :: pp,lnrho,r_mn
      real :: cs2int,ss0,ssint,ztop,ss_ext,pot0,pot_ext
      real, pointer :: fac_cs
      integer, pointer :: isothmid
      integer :: j,l,n,m
      real, allocatable, dimension(:,:,:) :: f_lnrho
      logical :: lnothing, save_pretend_lnTT
      real :: gamma,gamma_m1,gamma1,cv,cp,cp1
!
!  If pretend_lnTT is set then turn it off so that initial conditions are
!  correctly generated in terms of entropy, but then restore it later
!  when we convert the data back again.
!
      save_pretend_lnTT=pretend_lnTT
      pretend_lnTT=.false.
      lnothing=.true.
!
      do j=1,ninit
!
!  Is f(...,iss) consistently set in a cumulative way?
!
        if (initss(j)=='nothing') cycle
!
        lnothing=.false.
        iinit_str=itoa(j)
!
!  Select different initial conditions.
!
        select case (initss(j))
!
          case ('zero', '0'); f(:,:,:,iss) = 0.
          case ('const_ss'); f(:,:,:,iss)=f(:,:,:,iss)+ss_const
          case ('const_TT')
            call get_gamma_etc(gamma,cv=cv); gamma_m1=gamma-1.
            ss_const=cv*(log(TT_const)-lnTT0-gamma_m1*(log(mean_density(f))-lnrho0))
            f(:,:,:,iss)=f(:,:,:,iss)+ss_const
          case ('gaussian-noise'); call gaunoise(ampl_ss(j),f,iss,iss)
          case ('blob')
            call blob(ampl_ss(j),f,iss,radius_ss(j),center1_x(j),center1_y(j),center1_z(j),radius_ss_x(j))
          case ('blob_radeq')
            call blob_radeq(ampl_ss(j),f,iss,radius_ss(j),center1_x(j),center1_y(j),center1_z(j))
          case ('isothermal')
            if (ldensity_nolog) then
              !Done in this cumbersome manner to get rid of large tmp array on the stack
              allocate(f_lnrho(mx,my,mz))
              do l=1,mx; do m=1,my; do n=1,mz
                f_lnrho(l,m,n) = log(f(l,m,n,irho))
              enddo; enddo; enddo
              call isothermal_entropy(f_lnrho,T0,f(:,:,:,iss))
            else
              call isothermal_entropy(f(:,:,:,ilnrho),T0,f(:,:,:,iss))
            endif
          case ('isothermal_lnrho_ss')
            if (lroot) print*, 'init_energy: Isothermal density and entropy stratification'
            call isothermal_lnrho_ss(f(:,:,:,ilnrho),T0,rho0,f(:,:,:,iss))
          case ('hydrostatic-isentropic')
            call hydrostatic_isentropic(f,lnrho_bot,ss_const)
          case ('wave')
            do n=n1,n2; do m=m1,m2
              f(l1:l2,m,n,iss)=f(l1:l2,m,n,iss)+ss_const+ampl_ss(j)*sin(kx_ss*x(l1:l2)+pi)
            enddo; enddo
          case ('wave-pressure-equil')
            call get_gamma_etc(cp=cp); cp1=1./cp
            do n=n1,n2; do m=m1,m2
              tmp=ampl_ss(j)*cos(kx_ss*x(l1:l2))*cos(ky_ss*y(m))*cos(kz_ss*z(n))
              f(l1:l2,m,n,iss)=f(l1:l2,m,n,iss)+ss_const+tmp
              if (ldensity_nolog) then
                tmp=1./exp(cp1*tmp)
                f(l1:l2,m,n,irho)=f(l1:l2,m,n,irho)*tmp
                if (lreference_state) f(l1:l2,m,n,irho)=f(l1:l2,m,n,irho)-(1.-tmp)*reference_state(:,iref_rho)
              else
                f(l1:l2,m,n,ilnrho)=f(l1:l2,m,n,ilnrho)-cp1*tmp
              endif
            enddo; enddo
          case('Ferriere'); call ferriere(f)
          case('Ferriere-hs'); call ferriere_hs(f,rho0hs)
          case('Galactic-hs'); call galactic_hs(f,rho0hs,cs0hs,H0hs)
          case('xjump'); call jump(f,iss,ss_left,ss_right,widthss,xjump_mid,yjump_mid,zjump_mid,'x')
          case('yjump'); call jump(f,iss,ss_left,ss_right,widthss,xjump_mid,yjump_mid,zjump_mid,'y')
          case('zjump'); call jump(f,iss,ss_left,ss_right,widthss,xjump_mid,yjump_mid,zjump_mid,'z')
          case('xyjump'); call jump(f,iss,ss_left,ss_right,widthss,xjump_mid,yjump_mid,zjump_mid,'xy')
          case('x-y-jump'); call jump(f,iss,ss_left,ss_right,widthss,xjump_mid,yjump_mid,zjump_mid,'x-y')
          case('sinxsinz'); call sinxsinz(ampl_ss(j),f,iss,kx_ss,ky_ss,kz_ss)
          case('cosx_cosy_cosz'); call cosx_cosy_cosz(ampl_ss(j),f,iss,kx_ss,ky_ss,kz_ss)

        !  28-feb-2024/sambit: sinwave & coswave ICs
          case ('sinwave-x')
            call sinwave(ampl_ss(j),f,ilnrho,kx=kx_ss)
          case ('sinwave-y')
            call sinwave(ampl_ss(j),f,ilnrho,ky=ky_ss)
          case ('sinwave-z')
            call sinwave(ampl_ss(j),f,ilnrho,kz=kz_ss)
          case ('coswave-x')
            call coswave(ampl_ss(j),f,ilnrho,kx=kx_ss)
          case ('coswave-y')
            call coswave(ampl_ss(j),f,ilnrho,ky=ky_ss)
          case ('coswave-z')
            call coswave(ampl_ss(j),f,ilnrho,kz=kz_ss)

          case('hor-fluxtube')
            call htube(ampl_ss(j),f,iss,iss,radius_ss(j),epsilon_ss,center1_x(j),center1_z(j))
          case ('hor-tube')
            call htube2(ampl_ss(j),f,iss,iss,radius_ss(j),epsilon_ss)
          case ('const_chit'); call strat_const_chit(f)
          case ('read_arr_file'); call read_outside_scal_array(f, "ss.arr", iss)
          case ('mixinglength')
            call get_gamma_etc(gamma); gamma1=1./gamma; gamma_m1=gamma-1.
             call mixinglength(mixinglength_flux,f)
             hcond0=-mixinglength_flux*(mpoly0+1.)*gamma_m1*gamma1/gravz
             print*,'init_energy : Fbot, hcond0=', Fbot, hcond0
          case ('sedov')
            if (lroot) print*,'init_energy: sedov - thermal background with gaussian energy burst'
            call blob(thermal_peak,f,iss,radius_ss(j),center1_x(j),center1_y(j),center1_z(j))
          case ('sedov-dual')
            if (lroot) print*,'init_energy: sedov - thermal background with gaussian energy burst'
            call blob(thermal_peak,f,iss,radius_ss(j),center1_x(j),center1_y(j),center1_z(j))
            call blob(thermal_peak,f,iss,radius_ss(j),center2_x,center2_y,center2_z)
          case ('shock2d')
            if (ldensity_nolog) &
              call fatal_error('init_energy','shock2d only applicable for logarithmic density')
            call shock2d(f)
          case ('isobaric')
!
!  ss = - ln(rho/rho0)
!
            if (lroot) print*,'init_energy: isobaric stratification'
            if (pp_const==0.) then
              if (ldensity_nolog) then
                if (lreference_state) then
                  do n=n1,n2; do m=m1,m2
                    f(:,m,n,iss) = -(log(f(:,m,n,irho)+reference_state(:,iref_rho))-lnrho0)
                  enddo; enddo
                else
                  f(:,:,:,iss) = -(log(f(:,:,:,irho))-lnrho0)
                endif
              else
                f(:,:,:,iss) = -(f(:,:,:,ilnrho)-lnrho0)
              endif
            else
              pp=pp_const
              do n=n1,n2; do m=m1,m2
                call getlnrho(f(:,m,n,ilnrho),lnrho)
                call eoscalc(ilnrho_pp,lnrho,pp,ss=f(l1:l2,m,n,iss))
              enddo; enddo
            endif
          case ('isentropic', '1')
!
!  ss = const.
!
            if (lroot) print*,'init_energy: isentropic stratification'
            f(:,:,:,iss)=0.
            if (ampl_ss(j)/=0.) then
              print*, 'init_energy: put bubble: radius_ss(j),ampl_ss=',radius_ss(j), ampl_ss(j)
              do n=n1,n2; do m=m1,m2
                tmp=x(l1:l2)**2+y(m)**2+z(n)**2
                f(l1:l2,m,n,iss)=f(l1:l2,m,n,iss)+ampl_ss(j)*exp(-tmp/max(radius_ss(j)**2-tmp,1e-20))
              enddo; enddo
            endif
          case ('linprof', '2')
!
!  Linear profile of ss, centered around ss=0.
!
            if (lroot) print*,'init_energy: linear entropy profile'
            do n=n1,n2; do m=m1,m2
              f(l1:l2,m,n,iss) = grads0*z(n)
            enddo; enddo
          case ('isentropic-star')
!
!  Isentropic/isothermal hydrostatic sphere:
!    ss  = 0       for r<R,
!    cs2 = const   for r>R
!
!  Only makes sense if both initlnrho=initss='isentropic-star'.
!
            if (.not. ldensity) call fatal_error('isentropic-star','requires DENSITY=density')
            if (lgravr) then
              if (lroot) print*,'init_lnrho: isentropic star with isothermal atmosphere'
!
              call get_gamma_etc(gamma); gamma_m1=gamma-1.
!
              do n=n1,n2; do m=m1,m2
                r_mn=sqrt(x(l1:l2)**2+y(m)**2+z(n)**2)
                call potential(POT=pot,POT0=pot0,RMN=r_mn) ! gravity potential
!
!  rho0, cs0,pot0 are the values in the centre.
!
                if (gamma/=1.0) then
!
!  Note:
!  (a) `where' is expensive, but this is only done at
!      initialization.
!  (b) Comparing pot with pot_ext instead of r with r_ext will
!      only work if grav_r<=0 everywhere -- but that seems
!      reasonable.
!
                  call potential(R=r_ext,POT=pot_ext) ! get pot_ext=pot(r_ext)
                  cs2_ext   = cs20*(1 - gamma_m1*(pot_ext-pot0)/cs20)
!
!  Make sure init_lnrho (or start.in) has already set cs2cool.
!
                  if (cs2cool==0.0) call fatal_error('init_energy','inconsistency - cs2cool cannot be 0')
                  ss_ext = 0.0 + log(cs2cool/cs2_ext)
                  where (pot <= pot_ext) ! isentropic for r<r_ext
                    f(l1:l2,m,n,iss) = 0.0
                  elsewhere              ! isothermal for r>r_ext
                    f(l1:l2,m,n,iss) = ss_ext + gamma_m1*(pot-pot_ext)/cs2cool
                  endwhere
                else         ! gamma=1 --> simply isothermal (I guess [wd])
                  ! [NB: Never tested this..]
                  call getlnrho(f(:,m,n,ilnrho),lnrho)
                  f(l1:l2,m,n,iss) = -gamma_m1/gamma*(lnrho-lnrho0)
                endif
              enddo; enddo
            endif
          case ('piecew-poly', '4')
!
!  Piecewise polytropic convection setup.
!  cs0, rho0 and ss0=0 refer to height z=zref
!
            if (lroot) print*,'init_energy: piecewise polytropic vertical stratification (ss)'
!
            cs2int = cs0**2
            ss0 = 0.              ! reference value ss0 is zero
            ssint = ss0
            f(:,:,:,iss) = 0.    ! just in case
!
            call get_shared_variable('isothmid', isothmid, caller='init_energy')
            call get_shared_variable('fac_cs', fac_cs)
!
!  Top layer.
            call polytropic_ss_z(f,mpoly2,zref,z2,z0+2*Lz,isothtop,cs2int,ssint,fac_cs)
!  Unstable layer.
            call polytropic_ss_z(f,mpoly0,z2,z1,z2,isothmid,cs2int,ssint)
!  Stable layer.
            call polytropic_ss_z(f,mpoly1,z1,z0,z1,0,cs2int,ssint)

          case ('piecew-disc', '41')
!
!  Piecewise polytropic convective disc.
!  cs0, rho0 and ss0=0 refer to height z=zref.
!
            if (lroot) print*, 'init_energy: piecewise polytropic disc'
!
            ztop = xyz0(3)+Lxyz(3)
            cs2int = cs0**2
            ss0 = 0.              ! reference value ss0 is zero
            ssint = ss0
            f(:,:,:,iss) = 0.    ! just in case
!  Bottom (middle) layer.
            call polytropic_ss_disc(f,mpoly1,zref,z1,z1,0,cs2int,ssint)
!  Unstable layer.
            call polytropic_ss_disc(f,mpoly0,z1,z2,z2,0,cs2int,ssint)
!  Stable layer (top).
            call polytropic_ss_disc(f,mpoly2,z2,ztop,ztop,isothtop,cs2int,ssint)
          case ('polytropic', '5')
!
!  Polytropic stratification.
!  cs0, rho0 and ss0=0 refer to height z=zref.
!
            if (lroot) print*,'init_energy: polytropic vertical stratification'
!
            cs20 = cs0**2
            ss0 = 0.             ! reference value ss0 is zero
            f(:,:,:,iss) = ss0   ! just in case
            cs2int = cs20
            ssint = ss0
!  Only one layer.
            call polytropic_ss_z(f,mpoly0,zref,z0,z0+2*Lz,0,cs2int,ssint)
!  Reset mpoly1, mpoly2 (unused) to make IDL routine `thermo.pro' work.
            mpoly1 = mpoly0
            mpoly2 = mpoly0

          case ('geo-kws')
!
!  Radial temperature profiles for spherical shell problem.
!
            if (lroot) print*,'init_energy: kws temperature in spherical shell'
            call shell_ss(f)
          case ('geo-benchmark')
!
!  Radial temperature profiles for spherical shell problem.
!
            if (lroot) print*, 'init_energy: benchmark temperature in spherical shell'
            call shell_ss(f)
          case ('shell_layers')
!
!  Radial temperature profiles for spherical shell problem.
!
            call information('init_energy','two polytropic layers in a spherical shell')
            call shell_ss_layers(f)
          case ('star_heat')
!
!  Radial temperature profiles for spherical shell problem.
!
            call information('init_energy','star_heat: now done in initial_condition_ss')
          case ('piecew_poly_cylind')
            call piecew_poly_cylind(f)
          case ('polytropic_simple')
!
!  Vertical temperature profiles for convective layer problem.
!
            call layer_ss(f)
          case ('blob_hs')
            if (lroot) print*, 'init_energy: put blob in hydrostatic equilibrium: '// &
                       'radius_ss(j),ampl_ss(j)=', radius_ss(j), ampl_ss(j)
            call get_gamma_etc(cp=cp); cp1=1./cp
            call blob(ampl_ss(j),f,iss,radius_ss(j),center1_x(j),center1_y(j),center1_z(j))
            call blob(-cp1*ampl_ss(j),f,ilnrho,radius_ss(j),center1_x(j),center1_y(j),center1_z(j))
            if (ldensity_nolog) then
              f(:,:,:,irho) = exp(f(:,:,:,ilnrho))
              if (lreference_state) then
                do m=1,my; do n=1,mz;
                  f(l1:l2,m,n,irho) = f(l1:l2,m,n,irho) - reference_state(:,iref_rho)
                enddo; enddo
              endif
            endif
          case ('single_polytrope')
            call single_polytrope(f)
          case default
!
!  Catch unknown values.
!
          call fatal_error('init_energy','no such initss('//trim(iinit_str)//'): '//trim(initss(j)))
        endselect
!
        if (lroot) print*, 'init_energy: initss('//trim(iinit_str)//') = ',trim(initss(j))
!
      enddo
!
      if (lnothing.and.lroot) print*, 'init_energy: nothing'
!
!  Add perturbation(s).
!
      select case (pertss)
!
      case ('zero', '0')
!
!  Do not perturb.
!
      case ('hexagonal', '1')
!
!  Hexagonal perturbation.
!
        if (lroot) print*, 'init_energy: adding hexagonal perturbation to ss'
        do n=n1,n2; do m=m1,m2
          f(l1:l2,m,n,iss) = f(l1:l2,m,n,iss) &
              + ampl_ss(j)*(2*cos(sqrt(3.)*0.5*khor_ss*x(l1:l2))*cos(0.5*khor_ss*y(m)) &
              + cos(khor_ss*y(m))) * cos(pi*z(n))
        enddo; enddo
      case default
!
!  Catch unknown values.
!
        call fatal_error('init_energy','no such pertss: '//trim(pertss))
      endselect
!
!  Interface for user's own initial condition.
!
      if (linitial_condition) call initial_condition_ss(f)
!
!  Replace ss by lnTT when pretend_lnTT is true.
!
      if (save_pretend_lnTT) then
        pretend_lnTT=.true.
        do m=1,my; do n=1,mz
          call getlnrho(f(:,m,n,ilnrho),lnrho)
          call eoscalc(ilnrho_ss,lnrho,f(l1:l2,m,n,iss),lnTT=f(l1:l2,m,n,iss))
        enddo; enddo
      endif

      if (lreference_state.and..not.pretend_lnTT) then    ! always meaningful?
        do n=n1,n2; do m=m1,m2
          f(:,m,n,iss) = f(:,m,n,iss) - reference_state(:,iref_s)
        enddo; enddo
      endif
!
!  Set the initial condition for running average of entropy equal to
!  initial entropy
!
      if (lss_running_aver_as_aux .or. lss_running_aver_as_var) then
          f(:,m1:m2,n1:n2,iss_run_aver) = f(:,m1:m2,n1:n2,iss)
      endif
!
    endsubroutine init_energy
!***********************************************************************
    subroutine blob_radeq(ampl,f,i,radius,xblob,yblob,zblob)
!
!  Add blob-like perturbation in radiative pressure equilibrium.
!
!   6-may-07/axel: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, optional :: xblob,yblob,zblob
      real :: ampl,radius,x01,y01,z01
      integer :: i
      integer :: l,m,n
!
!  Single blob.
!
      if (present(xblob)) then
        x01 = xblob
      else
        x01 = 0.0
      endif
      if (present(yblob)) then
        y01 = yblob
      else
        y01 = 0.0
      endif
      if (present(zblob)) then
        z01 = zblob
      else
        z01 = 0.0
      endif
      if (ampl==0) then
        if (lroot) print*,'ampl=0 in blob_radeq'
      else
        if (lroot.and.ip<14) print*,'blob: variable i,ampl=',i,ampl
        do l=1,mx; do m=1,my; do n=1,mz
          f(l,m,n,i)=f(l,m,n,i)+ampl*(&
                                         exp(-((x(l)-x01)/radius)**2)&
                                        *exp(-((y(m)-y01)/radius)**2)&
                                        *exp(-((z(n)-z01)/radius)**2)&
                                    )
        enddo; enddo; enddo
      endif
!
    endsubroutine blob_radeq
!***********************************************************************
    subroutine polytropic_ss_z(f,mpoly,zint,zbot,zblend,isoth,cs2int,ssint,fac_cs)
!
!  Implement a polytropic profile in ss above zbot. If this routine is
!  called several times (for a piecewise polytropic atmosphere), on needs
!  to call it from top to bottom.
!
!  zint    -- z at top of layer
!  zbot    -- z at bottom of layer
!  zblend  -- smoothly blend (with width widthss) previous ss (for z>zblend)
!             with new profile (for z<zblend)
!  isoth   -- flag for isothermal stratification;
!  ssint   -- value of ss at interface, i.e. at the top on entry, at the
!             bottom on exit
!  cs2int  -- same for cs2
!
      use EquationOfState, only: get_gamma_etc
      use Gravity, only: gravz
      use Sub, only: step
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension (mz) :: stp
      real :: tmp,mpoly,zint,zbot,zblend,beta1,cs2int,ssint
      integer :: isoth
!
      real,intent(in),optional    :: fac_cs
      intent(inout) :: cs2int,ssint,f
      real :: gamma,gamma_m1,cp,cp1
!
      integer :: n,m
!
      call get_gamma_etc(gamma,cp=cp); gamma_m1=gamma-1.; cp1=1./cp
!
!  Warning: beta1 is here not dT/dz, but dcs2/dz = (gamma-1)c_p dT/dz
!
      if (headt .and. isoth/=0.0) print*,'ssint=',ssint
      stp = step(z,zblend,widthss)
!
      do n=n1,n2; do m=m1,m2
        if (isoth/=0.0) then ! isothermal layer
          beta1 = 0.0
          tmp = ssint - gamma_m1*gravz*(z(n)-zint)/cs2int/cp1
        else
          beta1 = gamma*gravz/(mpoly+1)
          tmp = (1.0 + beta1*(z(n)-zint)/cs2int)
          ! Abort if args of log() are negative
          if ( (tmp<=0.0) .and. (z(n)<=zblend) ) then
            call fatal_error_local('polytropic_ss_z','imaginary entropy values -- z_inf is too low')
          endif
          tmp = max(tmp,epsi)  ! ensure arg to log is positive
          tmp = ssint + (1-mpoly*gamma_m1)/gamma*log(tmp)/cp1
        endif
!
!  Smoothly blend the old value (above zblend) and the new one (below
!  zblend) for the two regions.
!
        f(l1:l2,m,n,iss) = stp(n)*f(l1:l2,m,n,iss)  + (1-stp(n))*tmp
!
      enddo; enddo
!
      if (isoth/=0) then
        if (present(fac_cs)) then
          ssint = ssint - gamma_m1*gravz*(zbot-zint)/cs2int/cp1+2*log(fac_cs)/gamma/cp1
        else
          ssint = ssint - gamma_m1*gravz*(zbot-zint)/cs2int/cp1
        endif
      else
        ssint = ssint + (1-mpoly*gamma_m1)/gamma * log(1 + beta1*(zbot-zint)/cs2int)/cp1
      endif
      if (isoth.ne.0 .and. present(fac_cs)) then
        cs2int = fac_cs**2*cs2int ! cs2 at layer interface (bottom)
      else
        cs2int = cs2int + beta1*(zbot-zint) ! cs2 at layer interface (bottom)
      endif
!
    endsubroutine polytropic_ss_z
!***********************************************************************
    subroutine polytropic_ss_disc(f,mpoly,zint,zbot,zblend,isoth,cs2int,ssint)
!
!  Implement a polytropic profile in ss for a disc. If this routine is
!  called several times (for a piecewise polytropic atmosphere), on needs
!  to call it from bottom (middle of disc) to top.
!
!  zint    -- z at bottom of layer
!  zbot    -- z at top of layer (naming convention follows polytropic_ss_z)
!  zblend  -- smoothly blend (with width widthss) previous ss (for z>zblend)
!             with new profile (for z<zblend)
!  isoth   -- flag for isothermal stratification;
!  ssint   -- value of ss at interface, i.e. at the bottom on entry, at the
!             top on exit
!  cs2int  -- same for cs2
!
!  24-jun-03/ulf:  coded
!
      use EquationOfState, only: get_gamma_etc
      use Gravity, only: gravz, nu_epicycle
      use Sub, only: step
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension (mz) :: stp
      real :: tmp,mpoly,zint,zbot,zblend,beta1,cs2int,ssint, nu_epicycle2
      integer :: isoth
      real :: gamma,gamma_m1
!
      integer :: n,m
!
      call get_gamma_etc(gamma); gamma_m1=gamma-1.
!
!  Warning: beta1 is here not dT/dz, but dcs2/dz = (gamma-1)c_p dT/dz.
!
      stp = step(z,zblend,widthss)
      nu_epicycle2 = nu_epicycle**2
      do n=n1,n2; do m=m1,m2
        if (isoth /= 0) then ! isothermal layer
          beta1 = 0.
          tmp = ssint - gamma_m1*gravz*nu_epicycle2*(z(n)**2-zint**2)/cs2int/2.
        else
          beta1 = gamma*gravz*nu_epicycle2/(mpoly+1)
          tmp = 1 + beta1*(z(n)**2-zint**2)/cs2int/2.
          ! Abort if args of log() are negative
          if ( (tmp<=0.0) .and. (z(n)<=zblend) ) then
            call fatal_error_local('polytropic_ss_disc','imaginary entropy values -- z_inf is too low')
          endif
          tmp = max(tmp,epsi)  ! ensure arg to log is positive
          tmp = ssint + (1-mpoly*gamma_m1)/gamma*log(tmp)
        endif
!
!  Smoothly blend the old value (above zblend) and the new one (below
!  zblend) for the two regions.
!
        f(l1:l2,m,n,iss) = stp(n)*f(l1:l2,m,n,iss)  + (1-stp(n))*tmp
      enddo; enddo
!
      if (isoth/=0.0) then
        ssint = -gamma_m1*gravz*nu_epicycle2*(zbot**2-zint**2)/cs2int/2.
      else
        ssint = ssint + (1-mpoly*gamma_m1)/gamma * log(1 + beta1*(zbot**2-zint**2)/cs2int/2.)
      endif
!
      cs2int = cs2int + beta1*(zbot**2-zint**2)/2.
!
    endsubroutine polytropic_ss_disc
!***********************************************************************
    subroutine hydrostatic_isentropic(f,lnrho_bot,ss_const)
!
!  Hydrostatic initial condition at constant entropy.
!  Full ionization equation of state.
!
!  Solves dlnrho/dz=gravz/cs2 using 2nd order Runge-Kutta.
!  Currently only works for vertical gravity field.
!  Starts at bottom boundary where the density has to be set in the gravity
!  module.
!
!  This should be done in the density module but entropy has to initialize
!  first.
!
!  20-feb-04/tobi: coded
!
      use EquationOfState, only: eoscalc
      use Gravity, only: gravz
!
      real, contiguous, dimension(:,:,:,:), intent(inout) :: f
      real, intent(in) :: lnrho_bot,ss_const
      real :: cs2_,lnrho,lnrho_m
!
      if (.not. lgravz) call fatal_error('hydrostatic_isentropic','only works for vertical gravity')
!
!  In case this processor is not located at the very bottom perform
!  integration through lower lying processors.
!
      lnrho=lnrho_bot
      do n=1,nz*ipz
        call eoscalc(ilnrho_ss,lnrho,ss_const,cs2=cs2_)
        lnrho_m=lnrho+dz*gravz/cs2_/2
        call eoscalc(ilnrho_ss,lnrho_m,ss_const,cs2=cs2_)
        lnrho=lnrho+dz*gravz/cs2_
      enddo
!
!  Do the integration on this processor
!
      call putlnrho(f(:,:,n1,ilnrho),lnrho)

      do n=n1+1,n2

        call eoscalc(ilnrho_ss,lnrho,ss_const,cs2=cs2_)
        lnrho_m=lnrho+dz*gravz/cs2_/2
        call eoscalc(ilnrho_ss,lnrho_m,ss_const,cs2=cs2_)
        lnrho=lnrho+dz*gravz/cs2_

        call putlnrho(f(:,:,n,ilnrho),lnrho)

      enddo
!
!  Entropy is simply constant.
!
      f(:,:,:,iss)=ss_const
!
    endsubroutine hydrostatic_isentropic
!***********************************************************************
    subroutine strat_const_chit(f)
!
!  Solve:
!  ds/dz=-(F/rho*chit)
!  dlnrho/dz=-ds/dz-|gravz|/cs2 using 2nd order Runge-Kutta.
!
!   2-mar-13/axel: coded
!
      use EquationOfState, only: get_gamma_etc
      use Gravity, only: gravz
!
      real, contiguous, dimension(:,:,:,:), intent(inout) :: f
      real :: zz,lnrho,ss,rho,cs2,dlnrho,dss
      integer :: iz
      real :: gamma,gamma_m1
!
      if (.not.lgravz) call fatal_error('strat_const_chit','works only for vertical gravity')
      if (headtt) print*,'init_energy : strat_const_chit stratification'
!
      call get_gamma_etc(gamma); gamma_m1=gamma-1.
!
!  Integrate downward.
!
      if (lroot) open(11,file='data/zprof_const_chit.dat',status='unknown')
      lnrho=lnrho0
      ss=0.
      zz=xyz0(3)+Lxyz(3)
      do iz=nzgrid+nghost,0,-1
        n=iz-ipz*nz
!
!  compute right-hand side
!
        rho=exp(lnrho)
        cs2=cs20*exp(gamma_m1*(lnrho-lnrho0)+gamma*ss)
!
!  write data
!
        if (lroot) write(11,'(4(2x,1pe12.4))') zz,lnrho,ss,cs2
        if (n>=1.and.n<=mz) then
          call putlnrho(f(:,:,n,ilnrho),lnrho)
          f(:,:,n,iss)=ss
        endif
!
!  right-hand sides
!
        dss=-entropy_flux/rho
        dlnrho=-dss+gravz/cs2
!
!  integrate
!
        zz=zz-dz
        lnrho=lnrho-dlnrho*dz
        ss=ss-dss*dz
      enddo
      if (lroot) close(11)
!
    endsubroutine strat_const_chit
!***********************************************************************
    subroutine mixinglength(mixinglength_flux,f)
!
!  Mixing length initial condition.
!
!  ds/dz=-HT1*(F/rho*cs3)^(2/3) in the convection zone.
!  ds/dz=-HT1*(1-F/gK) in the radiative interior, where ...
!  Solves dlnrho/dz=-ds/dz-gravz/cs2 using 2nd order Runge-Kutta.
!
!  Currently only works for vertical gravity field.
!  Starts at bottom boundary where the density has to be set in the gravity
!  module. Use mixinglength_flux as flux in convection zone (no further
!  scaling is applied, ie no further free parameter is assumed.)
!
!  12-jul-05/axel: coded
!  17-Nov-05/dintrans: updated using strat_MLT
!
      use EquationOfState, only: eoscalc, get_gamma_etc
      use General, only: safe_character_assign
      use Gravity, only: z1
!
      real, contiguous, dimension(:,:,:,:), intent(inout) :: f
      real, dimension (nzgrid) :: tempm,lnrhom
      real :: zm,ztop,mixinglength_flux,lnrho,ss,lnTT
      real :: zbot,rbot,rt_old,rt_new,rb_old,rb_new,crit,rhotop,rhobot
      integer :: iter,iz
      character (len=120) :: wfile
      real :: gamma,gamma_m1
!
      if (headtt) print*,'init_energy : mixinglength stratification'
      if (.not.lgravz) call fatal_error('mixinglength','works only for vertical gravity')
!
      call get_gamma_etc(gamma); gamma_m1=gamma-1.
!
!  Do the calculation on all processors, and then put the relevant piece
!  into the f array.
!  Choose value zbot where rhobot should be applied and give two first
!  estimates for rhotop.
!
      ztop=xyz0(3)+Lxyz(3)
      zbot=z1
      rbot=rho0
      rt_old=.1*rbot
      rt_new=.12*rbot
!
!  Need to iterate for rhobot=1.
!  Produce first estimate.
!
      rhotop=rt_old
      cs2top=cs20  ! just to be sure...
      call strat_MLT (rhotop,mixinglength_flux,lnrhom,tempm,rhobot)
      rb_old=rhobot
!
!  Next estimate.
!
      rhotop=rt_new
      call strat_MLT (rhotop,mixinglength_flux,lnrhom,tempm,rhobot)
      rb_new=rhobot
!
      do iter=1,10
!
!  New estimate.
!
        rhotop=rt_old+(rt_new-rt_old)/(rb_new-rb_old)*(rbot-rb_old)
!
!  Check convergence.
!
        crit=abs(rhotop/rt_new-1.)
        if (crit<=1e-4) exit
!
        call strat_MLT (rhotop,mixinglength_flux,lnrhom,tempm,rhobot)
!
!  Update new estimates.
!
        rt_old=rt_new
        rb_old=rb_new
        rt_new=rhotop
        rb_new=rhobot
      enddo
      if (lfirst_proc_z) print*,'- iteration completed: rhotop,crit=',rhotop,crit
!
!  Redefine rho0 and lnrho0 as we don't have rho0=1 at the top.
!  (important for eoscalc!)
!  Put density and entropy into f-array.
!  Write the initial stratification in data/proc*/zprof_stratMLT.dat.
!
      rho0=rhotop
      lnrho0=log(rhotop)
      print*,'new rho0 and lnrho0=',rho0,lnrho0
!
      if (lfirst_proc_xy) then
        call safe_character_assign(wfile,trim(directory)//'/zprof_stratMLT.dat')
        open(11+ipz,file=wfile,status='unknown')
      endif
      do n=1,nz
        iz=n+ipz*nz
        zm=xyz0(3)+(iz-1)*dz      ! only valid for equidistant grid
        lnrho=lnrhom(nzgrid-iz+1)
        lnTT=log(tempm(nzgrid-iz+1))
        call eoscalc(ilnrho_lnTT,lnrho,lnTT,ss=ss)
        if (ldensity_nolog) then
          f(:,:,n+nghost,irho)=exp(lnrho)   ! reference state?
        else
          f(:,:,n+nghost,ilnrho)=lnrho
        endif
        f(:,:,n+nghost,iss)=ss
        if (lfirst_proc_xy) write(11+ipz,'(4(2x,1pe12.5))') zm,exp(lnrho),ss,gamma_m1*tempm(nzgrid-iz+1)
      enddo
      if (lfirst_proc_xy) close(11+ipz)
!
    endsubroutine mixinglength
!***********************************************************************
    subroutine shell_ss(f)
!
!  Initialize entropy based on specified radial temperature profile in
!  a spherical shell.
!
!  20-oct-03/dave -- coded
!  21-aug-08/dhruba: added spherical coordinates
!
      use EquationOfState, only: eoscalc, get_gamma_etc
      use Gravity, only: g0
!
      real, contiguous, dimension(:,:,:,:), intent(inout) :: f
      real, dimension (nx) :: lnrho,lnTT,TT,pert_TT,r_mn
      real :: beta1
      real :: gamma,gamma_m1,cp,cp1
!
      call get_gamma_etc(gamma,cp=cp); gamma_m1=gamma-1.; cp1=1./cp
!
!  beta1 is the temperature gradient
!  1/beta = (g/cp) 1./[(1-1/gamma)*(m+1)]
!
      beta1=cp1*g0/(mpoly+1)*gamma/gamma_m1
!
!  Set initial condition.
!
      if (lspherical_coords)then
        do imn=1,nyz
          n=nn(imn)
          m=mm(imn)
          call shell_ss_perturb(pert_TT)
!
          TT(1)=TT_int
          TT(2:nx-1)=TT_ext*(1.+beta1*(x(l2)/x(l1+1:l2-1)-1))+pert_TT(2:nx-1)
          TT(nx)=TT_ext
!
          call getlnrho(f(:,m,n,ilnrho),lnrho)
          lnTT=log(TT)
          call eoscalc(ilnrho_lnTT,lnrho,lnTT,ss=f(l1:l2,m,n,iss))
!
        enddo
      elseif (lcylindrical_coords) then
        call fatal_error('shell_ss','not valid in cylindrical coordinates')
      else
        do imn=1,nyz
          n=nn(imn)
          m=mm(imn)
!
          r_mn=sqrt(x(l1:l2)**2+y(m)**2+z(n)**2)
          call shell_ss_perturb(pert_TT)
!
          where (r_mn >= r_ext) TT = TT_ext
          where (r_mn < r_ext .AND. r_mn > r_int) TT = TT_ext+beta1*(1./r_mn-1./r_ext)+pert_TT
          where (r_mn <= r_int) TT = TT_int
!
          call getlnrho(f(:,m,n,ilnrho),lnrho)
          lnTT=log(TT)
          call eoscalc(ilnrho_lnTT,lnrho,lnTT,ss=f(l1:l2,m,n,iss))
!
        enddo
!
      endif
!
    endsubroutine shell_ss
!***********************************************************************
    subroutine shell_ss_perturb(pert_TT)
!
!  Compute perturbation to initial temperature profile.
!
!  22-june-04/dave -- coded
!  21-aug-08/dhruba : added spherical coords
!
      real, dimension (nx), intent(out) :: pert_TT
      real, dimension (nx) :: xr,cos_4phi,sin_theta4,r_mn,rcyl_mn,phi_mn
      real, parameter :: ampl0=.885065
!
      select case (initss(1))
!
        case ('geo-kws')
          pert_TT=0.
!
        case ('geo-benchmark')
          if (lspherical_coords)then
            xr=x(l1:l2)
            sin_theta4=sin(y(m))**4
            pert_TT=ampl0*ampl_TT*(1-3*xr**2+3*xr**4-xr**6)*(sin(y(m))**4)*cos(4*z(n))
          else
            r_mn=sqrt(x(l1:l2)**2+y(m)**2+z(n)**2)
            rcyl_mn=sqrt(x(l1:l2)**2+y(m)**2)
            phi_mn=atan2(spread(y(m),1,nx),x(l1:l2))
            xr=2*r_mn-r_int-r_ext              ! radial part of perturbation
            cos_4phi=cos(4*phi_mn)             ! azimuthal part
            sin_theta4=(rcyl_mn/r_mn)**4       ! meridional part
            pert_TT=ampl0*ampl_TT*(1-3*xr**2+3*xr**4-xr**6)*sin_theta4*cos_4phi
          endif
!
      endselect
!
    endsubroutine shell_ss_perturb
!***********************************************************************
    subroutine layer_ss(f)
!
!  Initial state entropy profile used for initss='polytropic_simple',
!  for `conv_slab' style runs, with a layer of polytropic gas in [z0,z1].
!  generalised for cp/=1.
!
      use EquationOfState, only: eoscalc, get_gamma_etc
      use Gravity, only: gravz, zinfty
!
      real, contiguous, dimension(:,:,:,:), intent(inout) :: f
!
      real, dimension (nx) :: lnrho,TT
      real :: beta1
      real :: gamma,gamma_m1,cp,cp1
!
      call get_gamma_etc(gamma,cp=cp); gamma_m1=gamma-1.; cp1=1./cp
!
!  beta1 is the temperature gradient
!  1/beta = (g/cp) 1./[(1-1/gamma)*(m+1)]
!  Also set dcs2top_ini in case one uses radiative b.c.
!  NOTE: cs2top_ini=cs20 would be wrong if zinfty is not correct in gravity
!
      beta1=cp1*gamma/gamma_m1*gravz/(mpoly+1)
      dcs2top_ini=gamma_m1*gravz
      cs2top_ini=cs20
!
!  Set initial condition (first in terms of TT, and then in terms of ss).
!
      do m=m1,m2
      do n=n1,n2
        TT = beta1*(z(n)-zinfty)
        call getlnrho(f(:,m,n,ilnrho),lnrho)
        call eoscalc(ilnrho_lnTT,lnrho,log(TT),ss=f(l1:l2,m,n,iss))
      enddo
      enddo
!
    endsubroutine layer_ss
!***********************************************************************
    subroutine ferriere(f)
!
!  Density profile from K. Ferriere, ApJ 497, 759, 1998,
!   eqns (6), (7), (9), (13), (14) [with molecular H, n_m, neglected]
!   at solar radius.  (for interstellar runs)
!  Entropy is set via pressure, assuming a constant T for each gas component
!   (cf. eqn 15) and crudely compensating for non-thermal sources.
!  [An alternative treatment of entropy, based on hydrostatic equilibrium,
!   might be preferable. This was implemented in serial (in e.g. r1.59)
!   but abandoned as overcomplicated to adapt for nprocz /= 0.]
!
!  AJ: PLEASE IDENTIFY AUTHOR
!
      use EquationOfState, only: eoscalc
      use Mpicomm, only: mpibcast_real, MPI_COMM_PENCIL
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension(nx) :: absz
      real(KIND=rkind8), dimension(nx) :: n_c,n_w,n_i,n_h
!  T in K, k_B s.t. pp is in code units ( = 9.59e-15 erg/cm/s^2)
!  (i.e. k_B = 1.381e-16 (erg/K) / 9.59e-15 (erg/cm/s^2) )
      real, parameter :: T_c_cgs=500.0,T_w_cgs=8.0e3,T_i_cgs=8.0e3,T_h_cgs=1.0e6
      real :: T_c,T_w,T_i,T_h
      real, dimension(nx) :: rho,pp
      real :: kpc,fmpi1
      real(KIND=rkind8) :: rhoscale
!
      if (lroot) print*,'ferriere: Ferriere density and entropy profile'
!
!  First define reference values of pp, cs2, at midplane.
!  Pressure is set to 6 times thermal pressure, this factor roughly
!  allowing for other sources, as modelled by Ferriere.
!
      kpc = real(3.086D21 / unit_length)
      rhoscale = 1.36 * m_p * unit_length**3
      print*, 'ferriere: kpc, rhoscale =', kpc, rhoscale
      T_c=real(T_c_cgs/unit_temperature)
      T_w=real(T_w_cgs/unit_temperature)
      T_i=real(T_i_cgs/unit_temperature)
      T_h=real(T_h_cgs/unit_temperature)
!
      do n=n1,n2            ! nb: don't need to set ghost-zones here
      absz=abs(z(n))
      do m=m1,m2
!
!  Cold gas profile n_c (eq 6).
!
        n_c=0.340*(0.859*exp(-(z(n)/(0.127*kpc))**2) + &
                   0.047*exp(-(z(n)/(0.318*kpc))**2) + &
                   0.094*exp(-absz/(0.403*kpc)))
!
!  Warm gas profile n_w (eq 7).
!
        n_w=0.226*(0.456*exp(-(z(n)/(0.127*kpc))**2) + &
                   0.403*exp(-(z(n)/(0.318*kpc))**2) + &
                   0.141*exp(-absz/(0.403*kpc)))
!
!  Ionized gas profile n_i (eq 9).
!
        n_i=0.0237*exp(-absz/kpc) + 0.0013* exp(-absz/(0.150*kpc))
!
!  Hot gas profile n_h (eq 13).
!
        n_h=0.00048*exp(-absz/(1.5*kpc))
!
!  Normalised s.t. rho0 gives mid-plane density directly (in 10^-24 g/cm^3).
!
        rho=real((n_c+n_w+n_i+n_h)*rhoscale)
        call putrho(f(:,m,n,ilnrho),rho)
!
!  Define entropy via pressure, assuming fixed T for each component.
!
        if (lentropy) then
!
!  Thermal pressure (eq 15).
!
          pp=real(k_B*unit_length**3 * (1.09*n_c*T_c + 1.09*n_w*T_w + 2.09*n_i*T_i + 2.27*n_h*T_h))

          call eoscalc(irho_pp,rho,pp,ss=f(l1:l2,m,n,iss))
!
          fmpi1=cs2bot
          call mpibcast_real(fmpi1,0,comm=MPI_COMM_PENCIL)
          cs2bot=fmpi1
          fmpi1=cs2top
          call mpibcast_real(fmpi1,ncpus-1,comm=MPI_COMM_PENCIL)
          cs2top=fmpi1
!
        endif
      enddo
      enddo
!
      if (lroot) print*, 'ferriere: cs2bot=', cs2bot, ' cs2top=', cs2top
!
    endsubroutine ferriere
!***********************************************************************
    subroutine ferriere_hs(f,rho0hs)
!
!  Density and isothermal entropy profile in hydrostatic equilibrium
!  with the Ferriere profile set in gravity_simple.f90.
!  Use gravz_profile='Ferriere'(gravity) and initlnrho='Galactic-hs'
!  both in grav_init_pars and in entropy_init_pars to obtain hydrostatic
!  equilibrium. Constants g_A..D from gravz_profile.
!
!  12-feb-11/fred: older subroutine now use thermal_hs_equilibrium_ism.
!  20-jan-15/MR: changes for use of reference state.
!
      use EquationOfState , only: eoscalc, getmu, get_gamma_etc
      use Mpicomm, only: mpibcast_real, MPI_COMM_PENCIL
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension(nx) :: rho,pp
      real :: rho0hs,muhs,fmpi1
      real :: g_A, g_C
      real, parameter :: g_A_cgs=4.4e-9, g_C_cgs=1.7e-9
      real(KIND=rkind8) :: g_B, g_D
      real(KIND=rkind8), parameter :: g_B_cgs=6.172D20, g_D_cgs=3.086D21
      real :: gamma,gamma_m1
!
      call get_gamma_etc(gamma); gamma_m1=gamma-1.
!
!  Set up physical units.
!
      if (unit_system=='cgs') then
          g_A = real(g_A_cgs/unit_velocity*unit_time)
          g_B = real(g_B_cgs/unit_length)
          g_C = real(g_C_cgs/unit_velocity*unit_time)
          g_D = real(g_D_cgs/unit_length)
      else if (unit_system=='SI') then
        call not_implemented('ferriere_hs','SI unit conversions')
      endif
!
!  Uses gravity profile from K. Ferriere, ApJ 497, 759, 1998, eq (34)
!  at solar radius.  (for interstellar runs)
!
      if (leos_idealgas) then
        call getmu(f,muhs)
      else
        muhs = 0.62
        if (lroot) print*, 'Ferriere-hs: mu not set by eos:',muhs
      endif
!
      if (lroot) print*, 'Ferriere-hs: hydrostatic equilibrium density and entropy profiles'
      T0=0.8    ! cs20/gamma_m1
      do n=n1,n2
      do m=m1,m2

        rho=real(rho0hs*exp(-m_u*muhs/T0/k_B*(-g_A*g_B+g_A*sqrt(g_B**2 + z(n)**2)+g_C/g_D*z(n)**2/2.)))
        call putrho(f(:,m,n,ilnrho),rho)

!  Isothermal
        pp=rho*gamma_m1/gamma*T0
        call eoscalc(irho_pp,rho,pp,ss=f(l1:l2,m,n,iss))
!
        fmpi1=cs2bot
        call mpibcast_real(fmpi1,0,comm=MPI_COMM_PENCIL)
        cs2bot=fmpi1
        fmpi1=cs2top
        call mpibcast_real(fmpi1,ncpus-1,comm=MPI_COMM_PENCIL)
        cs2top=fmpi1
!
       enddo
     enddo
!
      if (lroot) print*, 'Ferriere-hs: cs2bot=',cs2bot, ' cs2top=',cs2top
!
    endsubroutine ferriere_hs
!***********************************************************************
    subroutine galactic_hs(f,rho0hs,cs0hs,H0hs)
!
!   Density and isothermal entropy profile in hydrostatic equilibrium
!   with the galactic-hs-gravity profile set in gravity_simple.
!   Parameters cs0hs and H0hs need to be set consistently
!   both in grav_init_pars and in entropy_init_pars to obtain hydrostatic
!   equilibrium.
!
!   22-jan-10/fred
!   20-jan-15/MR: changes for use of reference state.
!
      use EquationOfState, only: eoscalc
      use Mpicomm, only: mpibcast_real, MPI_COMM_PENCIL
!
      real, contiguous, dimension(:,:,:,:) :: f

      real, dimension(nx) :: rho,pp,ss
      real :: rho0hs,cs0hs,H0hs,fmpi1
!
      if (lroot) print*, 'Galactic-hs: hydrostatic equilibrium density and entropy profiles'
!
      do n=n1,n2
      do m=m1,m2
!
        rho=rho0hs*exp(1 - sqrt(1 + (z(n)/H0hs)**2))
        call putrho(f(:,m,n,ilnrho),rho)
!
!  Isothermal
!
        pp=rho*cs0hs**2
        call eoscalc(irho_pp,rho,pp,ss=f(l1:l2,m,n,iss))
        if (ldensity_nolog) then
          if (lreference_state) then
            ss=log(f(l1:l2,m,n,irho)+reference_state(:,iref_rho))
          else
            ss=log(f(l1:l2,m,n,irho))
          endif
        else
          ss=f(l1:l2,m,n,ilnrho)
        endif

        fmpi1=cs2bot
        call mpibcast_real(fmpi1,0,comm=MPI_COMM_PENCIL)
        cs2bot=fmpi1
        fmpi1=cs2top
        call mpibcast_real(fmpi1,ncpus-1,comm=MPI_COMM_PENCIL)
        cs2top=fmpi1
!
      enddo
      enddo
!
      if (lroot) print*, 'Galactic-hs: cs2bot=', cs2bot, ' cs2top=', cs2top
!
    endsubroutine galactic_hs
!***********************************************************************
    subroutine shock2d(f)
!
!  AJ: DOCUMENT ME!
!  AJ: MOVE ME TO SUBMODULE OR SPECIAL OR INITIAL CONDITION!
!
!  shock2d
!
! taken from clawpack:
!     -----------------------------------------------------
!       subroutine ic2rp2(maxmx,maxmy,meqn,mbc,mx,my,x,y,dx,dy,q)
!     -----------------------------------------------------
!
!     # Set initial conditions for q.
!
!      # Data is piecewise constant with 4 values in 4 quadrants
!      # 2D Riemann problem from Figure 4 of
!        @article{csr-col-glaz,
!          author="C. W. Schulz-Rinne and J. P. Collins and H. M. Glaz",
!          title="Numerical Solution of the {R}iemann Problem for
!                 Two-Dimensional Gas Dynamics",
!          journal="SIAM J. Sci. Comput.",
!          volume="14",
!          year="1993",
!          pages="1394-1414" }
!
      use EquationOfState, only: get_gamma_etc
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      real, dimension (4) :: rpp,rpr,rpu,rpv
      integer :: l,ind,n,m
      real :: gamma
!
      call get_gamma_etc(gamma)
      if (lroot) print*,'shock2d: initial condition, gamma=',gamma
!
!  First quadrant:
!
        rpp(1) = 1.5
        rpr(1) = 1.5
        rpu(1) = 0.
        rpv(1) = 0.
!
!  Second quadrant:
!
        rpp(2) = 0.3
        rpr(2) = 0.532258064516129
        rpu(2) = 1.206045378311055
        rpv(2) = 0.0
!
!  Third quadrant:
!
        rpp(3) = 0.029032258064516
        rpr(3) = 0.137992831541219
        rpu(3) = 1.206045378311055
        rpv(3) = 1.206045378311055
!
!  Fourth quadrant:
!
        rpp(4) = 0.3
        rpr(4) = 0.532258064516129
        rpu(4) = 0.0
        rpv(4) = 1.206045378311055
!
!  s=-lnrho+log(gamma*p)/gamma
!
        do n=n1,n2; do m=m1,m2; do l=l1,l2
          if ( x(l)>=0.0 .and. y(m)>=0.0 ) then
            ind=1
          elseif ( x(l)<0.0 .and. y(m)>=0.0 ) then
            ind=2
          elseif ( x(l)<0.0 .and. y(m)<0.0 ) then
            ind=3
          elseif ( x(l)>=0.0 .and. y(m)<0.0 ) then
            ind=4
          else
            cycle
          endif
          if (ldensity_nolog) then
            f(l,m,n,irho)=rpr(ind)
            if (lreference_state) f(l,m,n,irho)=f(l,m,n,irho)-reference_state(l-l1+1,iref_rho)
            f(l,m,n,iss)=log(gamma*rpp(ind))/gamma-log(rpr(ind))
          else
            f(l,m,n,ilnrho)=log(rpr(ind))
            f(l,m,n,iss)=log(gamma*rpp(ind))/gamma-f(l,m,n,ilnrho)
          endif
          f(l,m,n,iux)=rpu(ind)
          f(l,m,n,iuy)=rpv(ind)
        enddo; enddo; enddo
!
    endsubroutine shock2d
!***********************************************************************
    subroutine pencil_criteria_energy
!
!  All pencils that the Entropy module depends on are specified here.
!
!  20-nov-04/anders: coded
!
      integer :: i
!
      if (lheatc_Kconst .or. lheatc_chiconst .or. tau_cor>0 .or. lheatc_sqrtrhochiconst) &
        lpenc_requested(i_cp1)=.true.
      if (lheatc_Kprof) lpenc_requested(i_cv1)=.true.
      if (ldt) then
        lpenc_requested(i_cs2)=.true.
        lpenc_requested(i_ee)=.true.
      endif
      do i=1,3
        if (gradS0_imposed(i)/=0.) lpenc_requested(i_uu)=.true.
      enddo
      if (lpressuregradient_gas) lpenc_requested(i_fpres)=.true.
      if (ladvection_entropy) then
        if (lweno_transport.and.ldensity_nolog) then
          lpenc_requested(i_rho1)=.true.
          lpenc_requested(i_transprho)=.true.
          lpenc_requested(i_transprhos)=.true.
        elseif (lfargo_advection) then
          lpenc_requested(i_uuadvec_gss)=.true.
        else
          lpenc_requested(i_ugss)=.true.
        endif
      endif
      if (lviscosity.and.lviscosity_heat) then
        lpenc_requested(i_TT1)=.true.
        lpenc_requested(i_visc_heat)=.true.
        if (pretend_lnTT) lpenc_requested(i_cv1)=.true.
      endif
      if (lthdiff_Hmax) lpenc_requested(i_cv1)=.true.
      if (lcalc_cs2mean) lpenc_requested(i_cv1)=.true.
      if (tau_cor>0.0) then
        lpenc_requested(i_cp1)=.true.
        lpenc_requested(i_TT1)=.true.
        lpenc_requested(i_rho1)=.true.
      endif
      if (tauheat_buffer>0.0) then
        lpenc_requested(i_ss)=.true.
        lpenc_requested(i_TT1)=.true.
        lpenc_requested(i_rho1)=.true.
      endif
!
      if (cool/=0.0 .or. cool_ext/=0.0 .or. cool_int/=0.0 .or. luminosity/=0.0 .or. &
          heat_int/=0.0) then
        if (cooltype=='Lambda-constant') then
          lpenc_requested(i_rho)=.true.
        elseif (cooltype=='corona') then
          lpenc_requested(i_TT)=.true.
          lpenc_requested(i_cv)=.true.
          lpenc_requested(i_rho)=.true.
        elseif (cooltype=='rho_cs2' &
          .or. cooltype=='two-layer' &
          .or. cooltype=='square-well' &
          .or. cooltype=='two-layer-mean') then
          lpenc_requested(i_cs2)=.true.
          lpenc_requested(i_rho)=.true.
        elseif (cooltype=='cs2-rho'.or.cooltype=='Temp-rho') then
          lpenc_requested(i_cs2)=.true.
          lpenc_requested(i_rho1)=.true.
        elseif (cooltype=='entropy') then
          lpenc_requested(i_ss)=.true.
        elseif (cooltype=='pressure'.or.cooling_profile=='surface_pp') then
          lpenc_requested(i_cs2)=.true.
          lpenc_requested(i_pp)=.true.
        elseif (heattype=='imposed-cs2-core') then
          lpenc_requested(i_cs2)=.true.
        else
          lpenc_requested(i_cs2)=.true.
        endif
      endif
!
      if (luminosity/=0 .or. cool/=0 .or. tau_cor/=0 .or. &
          tauheat_buffer/=0 .or. heat_uniform/=0 .or. &
          cool_uniform/=0 .or. cool_newton/=0 .or. &
          (cool_ext/=0 .and. cool_int /= 0) .or. &
          heat_gaussianblob/=0.0 .or. heat_gaussianz/=0 .or. &
          lturbulent_heat ) then
        lpenc_requested(i_rho1)=.true.
        lpenc_requested(i_TT1)=.true.
      endif
!
      if (pretend_lnTT) then
        lpenc_requested(i_uglnTT)=.true.
        lpenc_requested(i_divu)=.true.
        lpenc_requested(i_cv1)=.true.
        lpenc_requested(i_cp1)=.true.
      endif
      if (lgravr) then
        if (lcylindrical_coords) then
          lpenc_requested(i_rcyl_mn)=.true.
        else
          lpenc_requested(i_r_mn)=.true.
        endif
      endif
      if (lheatc_Kconst) then
        lpenc_requested(i_rho1)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_del2lnTT)=.true.
      endif
      if (lheatc_sfluct) then
        lpenc_requested(i_del2ss)=.true.
        lpenc_requested(i_glnrho)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_gss)=.true.
!needed?lpenc_requested(i_cp1)=.true.
!needed?lpenc_requested(i_rho1)=.true.
!needed?lpenc_requested(i_del2lnTT)=.true.
      endif
      if (lheatc_sqrtrhochiconst) then
        lpenc_requested(i_rho1)=.true.
        lpenc_requested(i_lnTT)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_del2lnTT)=.true.
      endif
      if (lheatc_Kprof) then
        if (hcond0/=0..or.lread_hcond.or.lhcond_global) then
          lpenc_requested(i_rho1)=.true.
          lpenc_requested(i_glnTT)=.true.
          lpenc_requested(i_del2lnTT)=.true.
          lpenc_requested(i_cp1)=.true.
          if (lmultilayer) then
            if (lgravz) then
              lpenc_requested(i_z_mn)=.true.
            elseif (lgravx) then
            else
              lpenc_requested(i_r_mn)=.true.
              lpenc_requested(i_r_mn1)=.true.
            endif
          endif
          if (l1davgfirst) then
            lpenc_requested(i_TT)=.true.
            lpenc_requested(i_gss)=.true.
            lpenc_requested(i_rho)=.true.
          endif
        endif
        if (chi_t/=0) then
          lpenc_requested(i_del2ss)=.true.
          lpenc_requested(i_glnrho)=.true.
          lpenc_requested(i_gss)=.true.
        endif
      endif
      if (lheatc_spitzer) then
        lpenc_requested(i_rho)=.true.
        lpenc_requested(i_lnrho)=.true.
        lpenc_requested(i_glnrho)=.true.
        lpenc_requested(i_TT)=.true.
        lpenc_requested(i_lnTT)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_hlnTT)=.true.
        lpenc_requested(i_bb)=.true.
        lpenc_requested(i_bij)=.true.
        lpenc_requested(i_cv1)=.true.
      endif
      if (lheatc_hubeny) then
        lpenc_requested(i_rho)=.true.
        lpenc_requested(i_TT)=.true.
      endif
      if (lheatc_kramers) then
        lpenc_requested(i_rho)=.true.
        !lpenc_requested(i_lnrho)=.true.
        !lpenc_requested(i_lnTT)=.true.
        lpenc_requested(i_cp1)=.true.
        lpenc_requested(i_rho1)=.true.
        lpenc_requested(i_TT)=.true.
        lpenc_requested(i_glnrho)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_cv1)=.true.
        lpenc_requested(i_del2lnTT)=.true.
      endif
      if (lheatc_chit) then
        lpenc_requested(i_glnrho)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_gss)=.true.
        lpenc_requested(i_del2ss)=.true.
      endif
      if (lheatc_corona) then
        lpenc_requested(i_rho)=.true.
        lpenc_requested(i_lnrho)=.true.
        lpenc_requested(i_glnrho)=.true.
        lpenc_requested(i_TT)=.true.
        lpenc_requested(i_lnTT)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_hlnTT)=.true.
        lpenc_requested(i_bb)=.true.
        lpenc_requested(i_bij)=.true.
      endif
      if (lheatc_chiconst) then
        lpenc_requested(i_cp)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_del2lnTT)=.true.
        lpenc_requested(i_glnrho)=.true.
        if (chi_t/=0.) then
          lpenc_requested(i_gss)=.true.
          lpenc_requested(i_del2ss)=.true.
          if (chiB/=0.0.and.(.not.lchiB_simplified)) lpenc_requested(i_bij)=.true.
        endif
      endif
      if (lheatc_chi_cspeed) then
        lpenc_requested(i_cp)=.true.
        lpenc_requested(i_lnTT)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_del2lnTT)=.true.
        lpenc_requested(i_glnrho)=.true.
        if (chi_t/=0.) then
          lpenc_requested(i_gss)=.true.
          lpenc_requested(i_del2ss)=.true.
        endif
      endif
      if (lheatc_sqrtrhochiconst) then
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_del2lnTT)=.true.
        lpenc_requested(i_rho1)=.true.
        lpenc_requested(i_glnrho)=.true.
        if (chi_t/=0.) then
          lpenc_requested(i_gss)=.true.
          lpenc_requested(i_del2ss)=.true.
        endif
      endif
      if (lheatc_tensordiffusion) then
        lpenc_requested(i_bb)=.true.
        lpenc_requested(i_bij)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_hlnTT)=.true.
        lpenc_requested(i_rho1)=.true.
        lpenc_requested(i_cv1)=.true.
      endif
      if (lheatc_shock.or.lheatc_shock2) then
        lpenc_requested(i_glnrho)=.true.
        lpenc_requested(i_gss)=.true.
        lpenc_requested(i_del2lnTT)=.true.
        lpenc_requested(i_gshock)=.true.
        lpenc_requested(i_shock)=.true.
        lpenc_requested(i_glnTT)=.true.
        if (pretend_lnTT) lpenc_requested(i_del2lnrho)=.true.
      endif
      if (lheatc_shock_profr) then
        lpenc_requested(i_glnrho)=.true.
        lpenc_requested(i_gss)=.true.
        lpenc_requested(i_del2lnTT)=.true.
        lpenc_requested(i_gshock)=.true.
        lpenc_requested(i_shock)=.true.
        lpenc_requested(i_glnTT)=.true.
      endif
      if (lheatc_hyper3ss) lpenc_requested(i_del6ss)=.true.
      if (cooltype=='shell' .and. deltaT_poleq/=0.) then
        lpenc_requested(i_z_mn)=.true.
        lpenc_requested(i_rcyl_mn)=.true.
      endif
      if (lheatc_smagorinsky) then
        lpenc_requested(i_gss)=.true.
        lpenc_requested(i_del2ss)=.true.
        lpenc_requested(i_glnrho)=.true.
        lpenc_requested(i_glnTT)=.true.
        lpenc_requested(i_nu_smag)=.true.
        lpenc_requested(i_cv1)=.true.
      endif
      if (lcalc_heat_cool) then
        lpenc_requested(i_cv1)=.true.
        lpenc_requested(i_cv)=.true.
        lpenc_requested(i_TT)=.true.
        lpenc_requested(i_rho)=.true.
!
!  extra pencils for variable cooling time
!
        if (ltau_cool_variable) lpenc_requested(i_rcyl_mn1)=.true.
!
!  for photoelectric dust heating in debris disks
!
        if (lphotoelectric_heating) lpenc_requested(i_rhop)=.true.
        if (lphotoelectric_heating_radius) lpenc_requested(i_peh)=.true.
      endif
!
      if (tau_cool2/=0.0) lpenc_requested(i_rho)=.true.
      if (tau_cool_pp/=0.0) lpenc_requested(i_pp)=.true.
!
! To be used to make the radiative cooling term propto exp(-P/P0), where P is the gas pressure
!
      if (Pres_cutoff/=impossible) then
        lpenc_requested(i_rho)=.true.
        lpenc_requested(i_cs2)=.true.
      endif

      if (cool_newton/=0.0) then
        lpenc_requested(i_TT)=.true.
        lpenc_requested(i_rho)=.true.
        lpenc_requested(i_cp)=.true.
      endif
!
      if (any(beta_glnrho_scaled/=0.0)) lpenc_requested(i_cs2)=.true.
!
!  magnetic chi-quenching
!
      if (chiB/=0.0) lpenc_requested(i_b2)=.true.
!
      if (lfargo_advection) then
        lpenc_requested(i_uu_advec)=.true.
        lpenc_requested(i_gss)=.true.
        lpenc_requested(i_uuadvec_gss)=.true.
      endif
!
      if (borderss == 'initial-temperature') lpenc_requested(i_lnrho)=.true.
!
      lpenc_diagnos2d(i_ss)=.true.
!
      if (idiag_dtchi/=0) then
              lpenc_diagnos(i_rho1)=.true.
              ltimestep_diagnostics = .true.
      endif
      if (idiag_dtH/=0) lpenc_diagnos(i_ee)=.true.
      if (idiag_Hmax/=0) lpenc_diagnos(i_ee)=.true.
      if (idiag_tauhmin/=0) then
        if (lthdiff_Hmax) then
          lpenc_diagnos(i_cv1)=.true.
        else
          lpenc_diagnos(i_ee)=.true.
        endif
      endif
      if (idiag_ethdivum/=0) lpenc_diagnos(i_divu)=.true.
      if (idiag_cgam/=0) then
        lpenc_diagnos(i_TT)=.true.
        lpenc_diagnos(i_cp1)=.true.
        lpenc_diagnos(i_rho1)=.true.
      endif
      if (idiag_csm/=0 .or. idiag_csmax/=0) lpenc_diagnos(i_cs2)=.true.
      if (idiag_eem/=0) lpenc_diagnos(i_ee)=.true.
      if (idiag_ppm/=0 .or. idiag_ppmax/=0 .or. idiag_ppmin/=0) lpenc_diagnos(i_pp)=.true.
      if (idiag_pdivum/=0.or.idiag_pdivumz/=0) then
        lpenc_diagnos(i_pp)=.true.
        lpenc_diagnos(i_divu)=.true.
      endif
      if (idiag_ssruzm/=0 .or. idiag_ssuzm/=0 .or. idiag_ssm/=0 .or. &
        idiag_ssbycpm/=0 .or. &
        idiag_ss2m/=0 .or. idiag_ssmz/=0 .or. idiag_ss2mz/=0 .or. &
        idiag_ssupmz/=0 .or. idiag_ssdownmz/=0 .or. &
        idiag_ss2upmz/=0 .or. idiag_ss2downmz/=0 .or. &
        idiag_ssf2mz/=0 .or. idiag_ssf2upmz/=0 .or. idiag_ssf2downmz/=0 .or. &
        idiag_ssmy/=0 .or. idiag_ssmx/=0 .or. idiag_ss2mx/=0 .or. &
        idiag_ssmr/=0) &
        lpenc_diagnos(i_ss)=.true.
      if (idiag_ssbycpm/=0) &
        lpenc_diagnos(i_cp1)=.true.
      if (idiag_fpreszmz/=0) lpenc_diagnos(i_fpres)=.true.
      if (idiag_ppmx/=0 .or. idiag_ppmy/=0 .or. idiag_ppmz/=0) &
        lpenc_diagnos(i_pp)=.true.
      if (idiag_ppmphi/=0) lpenc_diagnos2d(i_pp)=.true.
      if (idiag_ethm/=0 .or. idiag_ethtot/=0 .or. idiag_ethdivum/=0 .or. idiag_ethmz/=0) then
        lpenc_diagnos(i_rho)=.true.
        lpenc_diagnos(i_ee)=.true.
      endif
      if (idiag_ugradpm/=0.or.idiag_ugradpmz/=0) then
        lpenc_diagnos(i_cs2)=.true.
        lpenc_diagnos(i_ugss)=.true.
        if (ldensity_nolog) then
          lpenc_diagnos(i_ugrho)=.true.
          lpenc_diagnos(i_rho1)=.true.
        else
          lpenc_diagnos(i_uglnrho)=.true.
        endif
      endif
      if (idiag_gradpxmz/=0.or.idiag_gradpymz/=0.or.idiag_gradpzmz/=0) then
        lpenc_diagnos(i_cs2)=.true.
        lpenc_diagnos(i_glnrho)=.true.
        lpenc_diagnos(i_gss)=.true.
      endif
      if (idiag_ssuzm/=0) lpenc_diagnos(i_uu)=.true.
      if (idiag_ssruzm/=0 .or. idiag_fconvm/=0 .or. idiag_fconvz/=0 .or. &
          idiag_Fenthz/=0 .or. idiag_Fenthupz/=0 .or. idiag_Fenthdownz/=0 .or. &
          idiag_fconvxmx/=0 .or. idiag_fconvrsphmphi/=0 .or. idiag_fconvthsphmphi/=0 .or. &
          idiag_fconvpsphmphi/=0 .or. idiag_fturbrsphmphi/=0) then
        lpenc_diagnos(i_cp)=.true.
        lpenc_diagnos(i_uu)=.true.
        lpenc_diagnos(i_rho)=.true.
        lpenc_diagnos(i_TT)=.true.  !(to be replaced by enthalpy)
      endif
      if (idiag_fradz/=0 .or. idiag_fradrsphmphi_kramers/=0.or. idiag_fradrsphmphi_Kconst/=0 .or. &
          idiag_gTT2mz/=0 .or. idiag_TT2m/=0 .or. idiag_fradrsphmphi_Kprof/=0) &
        lpenc_diagnos(i_gTT)=.true.
      if (idiag_fradrsphmphi_Kconst/=0 .or. idiag_fradrsphmphi_kramers/=0 .or. &
          idiag_fconvrsphmphi/=0 .or. idiag_ursphTTmphi/=0 .or. idiag_fradrsphmphi_Kprof/=0) &
        lpenc_diagnos(i_evr)=.true.
      if (idiag_fconvthsphmphi/=0) lpenc_diagnos(i_evth)=.true.
      if (idiag_fconvxy/=0 .or. idiag_fconvyxy/=0 .or. idiag_fconvzxy/=0) then
        lpenc_diagnos2d(i_cp)=.true.
        lpenc_diagnos2d(i_uu)=.true.
        lpenc_diagnos2d(i_rho)=.true.
        lpenc_diagnos2d(i_TT)=.true.
      endif
      if (idiag_fturbz/=0 .or. idiag_fturbtz/=0 .or. idiag_fturbmz/=0 .or. &
          idiag_fturbfz/=0 .or. idiag_fturbmx/=0) then
        lpenc_diagnos(i_rho)=.true.
        lpenc_diagnos(i_TT)=.true.
        lpenc_diagnos(i_gss)=.true.
      endif
      if (idiag_fturbxy/=0 .or. idiag_fturbrxy/=0 .or. idiag_fturbthxy/=0 .or. idiag_fturbymxy/=0) then
        lpenc_diagnos2d(i_rho)=.true.
        lpenc_diagnos2d(i_TT)=.true.
        lpenc_diagnos2d(i_gss)=.true.
      endif
      if (idiag_fradxy_Kprof/=0 .or. idiag_fradymxy_Kprof/=0) then
        lpenc_diagnos2d(i_TT)=.true.
        lpenc_diagnos2d(i_glnTT)=.true.
      endif
      if (idiag_fradxy_kramers/=0) then
        lpenc_diagnos2d(i_rho)=.true.
        lpenc_diagnos2d(i_TT)=.true.
        lpenc_diagnos2d(i_glnTT)=.true.
      endif
      if (idiag_TTm/=0 .or. idiag_TTmx/=0 .or. idiag_TTmy/=0 .or. &
          idiag_TTmz/=0 .or. idiag_TTmr/=0 .or. idiag_TTmax/=0 .or. &
          idiag_TTdownmz/=0 .or. idiag_TTupmz/=0 .or. &
          idiag_TTmin/=0 .or. idiag_uxTTmz/=0 .or.idiag_uyTTmz/=0 .or. &
          idiag_uzTTmz/=0 .or. idiag_TT2mx/=0 .or. idiag_TT2mz/=0 .or. &
          idiag_uzTTupmz/=0 .or. idiag_uzTTdownmz/=0 .or. &
          idiag_TT2downmz/=0 .or. idiag_TT2upmz/=0 .or. &
          idiag_uxTTmx/=0 .or. idiag_uyTTmx/=0 .or. idiag_uzTTmx/=0 .or. &
          idiag_TTmphi/=0) &
          lpenc_diagnos(i_TT)=.true.
      if (idiag_TTupmz/=0 .or. idiag_TTdownmz/=0 .or. &
          idiag_TT2upmz/=0 .or. idiag_TT2downmz/=0 .or. &
          idiag_TTf2mz/=0 .or. idiag_TTf2upmz/=0 .or. idiag_TTf2downmz/=0 .or. &
          idiag_ssupmz/=0 .or. idiag_ssdownmz/=0 .or. &
          idiag_ss2upmz/=0 .or. idiag_ss2downmz/=0 .or. &
          idiag_ssf2mz/=0 .or. idiag_ssf2upmz/=0 .or. idiag_ssf2downmz/=0 .or. &
          idiag_uzTTupmz/=0 .or. idiag_uzTTdownmz/=0) &
        lpenc_diagnos(i_uu)=.true.
      if (idiag_fracvph1mz/=0 .or. idiag_fracvph2mz/=0 .or. idiag_fracvph3mz/=0) lpenc_diagnos(i_ss)=.true.
      if (idiag_gTmax/=0) then
        lpenc_diagnos(i_glnTT) =.true.
        lpenc_diagnos(i_TT) =.true.
      endif
      if (idiag_TTmxy/=0 .or. idiag_TTmxz/=0 .or. idiag_uxTTmxy/=0 .or. &
          idiag_uyTTmxy/=0 .or. idiag_uzTTmxy/=0 .or. idiag_ursphTTmphi/=0) &
        lpenc_diagnos2d(i_TT)=.true.
      if (idiag_yHm/=0 .or. idiag_yHmax/=0) lpenc_diagnos(i_yH)=.true.
      if (idiag_dtc/=0) then
        ltimestep_diagnostics = .true.
        lpenc_diagnos(i_cs2)=.true.
      endif
      if (idiag_TTp/=0) then
        lpenc_diagnos(i_rho)=.true.
        lpenc_diagnos(i_cs2)=.true.
        lpenc_diagnos(i_rcyl_mn)=.true.
      endif
      if (idiag_fradbot/=0 .or. idiag_fradtop/=0) then
        lpenc_diagnos(i_rho)=.true.
        lpenc_diagnos(i_cp)=.true.
        lpenc_diagnos(i_TT)=.true.
        lpenc_diagnos(i_glnTT)=.true.
      endif
      if (idiag_cs2mphi/=0) lpenc_diagnos(i_cs2)=.true.
!
!  diagnostics for baroclinic term
!
      if (idiag_gTrms/=0.or.idiag_gTxgsrms/=0.or.idiag_gTxgsom/=0) &
        lpenc_diagnos(i_gTT)=.true.
      if (idiag_gTxmxy/=0 .or. idiag_gTymxy/=0 .or. idiag_gTzmxy/=0 .or. &
          idiag_gTxgsxmz/=0 .or. idiag_gTxgsymz/=0 .or. idiag_gTxgszmz/=0 .or. &
          idiag_gTxgsx2mz/=0 .or. idiag_gTxgsy2mz/=0 .or. idiag_gTxgsz2mz/=0 .or. &
          idiag_gTxgsxmxy/=0 .or. idiag_gTxgsymxy/=0 .or. idiag_gTxgszmxy/=0 .or. &
          idiag_gTxgsx2mxy/=0 .or. idiag_gTxgsy2mxy/=0 .or. idiag_gTxgsz2mxy/=0) &
        lpenc_diagnos2d(i_gTT)=.true.
      if (idiag_gsrms/=0 .or. idiag_gTxgsrms/=0 .or. idiag_gss2mz/=0 .or. &
          idiag_gTxgsom/=0) lpenc_diagnos(i_gss)=.true.
      if (idiag_gsxmxy/=0 .or. idiag_gsymxy/=0 .or. idiag_gszmxy/=0 .or. &
          idiag_gTxgsxmz/=0 .or. idiag_gTxgsymz/=0 .or. idiag_gTxgszmz/=0 .or. &
          idiag_gTxgsx2mz/=0 .or. idiag_gTxgsy2mz/=0 .or. idiag_gTxgsz2mz/=0 .or. &
          idiag_gTxgsxmxy/=0 .or. idiag_gTxgsymxy/=0 .or. idiag_gTxgszmxy/=0 .or. &
          idiag_gTxgsx2mxy/=0 .or. idiag_gTxgsy2mxy/=0 .or. idiag_gTxgsz2mxy/=0) &
        lpenc_diagnos2d(i_gss)=.true.
      if (idiag_slopelimrsphmphi/=0) lpenc_diagnos2d(i_evr)=.true.
!
!  Cooling for cold core collapse
!
      if (lprestellar_cool_iso) then
        lpenc_requested(i_TT)=.true.
        lpenc_requested(i_rho)=.true.
        lpenc_requested(i_divu)=.true.
        lpenc_requested(i_pp)=.true.
      endif
!
      if (heattype == 'cs2-rho') then
         lpenc_requested(i_rho)=.true.
         lpenc_requested(i_cs2)=.true.
      endif
!
      if (lcooling_patches) then
         lpenc_requested(i_cool_prof)=.true.
      endif
!
      if (heattype == 'global-heat') then
         lpenc_requested(i_cool_prof)=.true.
      endif
!
! Store initial stratification as pencils if f-array space allocated
!
      if (iglobal_lnrho0/=0) lpenc_requested(i_initlnrho)=.true.
      if (iglobal_ss0/=0) lpenc_requested(i_initss)=.true.
!
    endsubroutine pencil_criteria_energy
!***********************************************************************
    subroutine pencil_interdep_energy(lpencil_in)
!
!  Interdependency among pencils from the Entropy module is specified here.
!
!  20-11-04/anders: coded
!
      logical, dimension(npencils) :: lpencil_in
!
      if (lpencil_in(i_ugss)) then
        lpencil_in(i_uu)=.true.
        lpencil_in(i_gss)=.true.
      endif
      if (lpencil_in(i_uglnTT)) then
        lpencil_in(i_uu)=.true.
        lpencil_in(i_glnTT)=.true.
      endif
      if (lpencil_in(i_sglnTT)) then
        lpencil_in(i_sij)=.true.
        lpencil_in(i_glnTT)=.true.
      endif
      if (lpencil_in(i_Ma2)) then
        lpencil_in(i_u2)=.true.
        lpencil_in(i_cs2)=.true.
      endif
      if (lpencil_in(i_fpres)) then
        if (lfpres_from_pressure) then
          lpencil_in(i_rho1)=.true.
        else
          lpencil_in(i_cs2)=.true.
          lpencil_in(i_glnrho)=.true.
          if (leos_idealgas) then
            lpencil_in(i_glnTT)=.true.
          else
            lpencil_in(i_cp1tilde)=.true.
            lpencil_in(i_gss)=.true.
          endif
        endif
      endif
      if (lpencil_in(i_uuadvec_gss)) then
        lpencil_in(i_uu_advec)=.true.
        lpencil_in(i_gss)=.true.
      endif
!
    endsubroutine pencil_interdep_energy
!***********************************************************************
    subroutine calc_pencils_energy(f,p)
!
!  Calculate Entropy pencils.
!  Most basic pencils should come first, as others may depend on them.
!
!  20-nov-04/anders: coded
!  15-mar-15/MR: changes for use of reference state.
!
      use EquationOfState, only: get_gamma_etc
      use Sub, only: u_dot_grad, grad, multmv, h_dot_grad
      use WENO_transport, only: weno_transp
!
      real, contiguous, dimension(:,:,:,:), intent(IN)   :: f
      type(pencil_case),                 intent(INOUT):: p
!
      integer :: j
      real :: gamma,gamma1
!
! Ma2
      if (lpencil(i_Ma2)) p%Ma2=p%u2/p%cs2
! ugss
      if (lpencil(i_ugss)) then
        call u_dot_grad(f,iss,p%gss,p%uu,p%ugss,UPWIND=lupw_ss)
        if (lreference_state) p%ugss = p%ugss + p%uu(:,1)*reference_state(:,iref_gs)  ! suppress if grad(s)=0
      endif
! for pretend_lnTT
      if (lpencil(i_uglnTT)) call u_dot_grad(f,iss,p%glnTT,p%uu,p%uglnTT,UPWIND=lupw_ss)
! sglnTT
      if (lpencil(i_sglnTT)) call multmv(p%sij,p%glnTT,p%sglnTT)
! dsdr
     !if (lpencil(i_dsdr)) then
     !    call grad(f,iss,gradS)
     !    p%dsdr=gradS(:,1)
     !endif
! fpres
      if (lpencil(i_fpres)) then
        if (lfpres_from_pressure) then
          call grad(f,ippaux,p%fpres)
          do j=1,3
            p%fpres(:,j)=-p%rho1*p%fpres(:,j)
          enddo
        else
          if (leos_idealgas) then
            call get_gamma_etc(gamma); gamma1=1./gamma
            do j=1,3
              p%fpres(:,j)=-p%cs2*(p%glnrho(:,j) + p%glnTT(:,j))*gamma1
            enddo
!  TH: The following would work if one uncomments the intrinsic operator
!  extensions in sub.f90. Please Test.
!          p%fpres      =-p%cs2*(p%glnrho + p%glnTT)*gamma1
!if(iproc==3) print*, 'n,m,fpres=', n,m,maxval(p%fpres),minval(p%fpres)
          else
            do j=1,3
              p%fpres(:,j)=-p%cs2*(p%glnrho(:,j) + p%cp1tilde*p%gss(:,j))
            enddo
          endif
        endif
      endif
!  transprhos
      if (lpencil(i_transprhos).and.ldensity_nolog) then
        if (lreference_state) then
          call weno_transp(f,m,n,iss,irho,iux,iuy,iuz,p%transprhos,dx_1,dy_1,dz_1, &
                           reference_state(:,iref_s), reference_state(:,iref_rho))
        else
          call weno_transp(f,m,n,iss,irho,iux,iuy,iuz,p%transprhos,dx_1,dy_1,dz_1)
        endif
      endif
! initlnrho
      if (lpencil(i_initlnrho).and.iglobal_lnrho0/=0) p%initlnrho=f(l1:l2,m,n,iglobal_lnrho0)
! initss
      if (lpencil(i_initss).and.iglobal_ss0/=0) p%initss=f(l1:l2,m,n,iglobal_ss0)
!
      if (lpencil(i_uuadvec_gss)) call h_dot_grad(p%uu_advec,p%gss,p%uuadvec_gss)

!
!  ``cs2/dx^2'' for timestep
!
      if (lupdate_courant_dt) then
        if (lhydro.and.ldensity) then
          if (lreduced_sound_speed) then
            if (lscale_to_cs2top) then
              p%advec_cs2=reduce_cs2*cs2top*dxyz_2
            else
              p%advec_cs2=reduce_cs2*p%cs2*dxyz_2
            endif
          else
            p%advec_cs2=p%cs2*dxyz_2
          endif
          if (headtt.or.ldebug) print*, 'calc_pencils_energy: max(advec_cs2) =', maxval(p%advec_cs2)
        endif
      endif

!
      if (lcool_prof_as_var) p%cool_prof=f(l1:l2,m,n,icool_prof)
!
      if (lupdate_courant_dt) then
        if (lhydro.and.ldensity) advec_cs2=max(advec_cs2,p%advec_cs2)
      endif
!
    endsubroutine calc_pencils_energy
!***********************************************************************
    subroutine calc_energy_slope_limited(f,df)
!
!   16-apr-26/TP: carved from denergy_dt
!
      use Sub, only: calc_slope_diff_flux

      real, intent(in),  contiguous, dimension(:,:,:,:) :: f
      real, intent(out), dimension(mx,my,mz,mvar) :: df

      real, dimension(nx) :: tmp

      call calc_slope_diff_flux(f,iss,h_sld_ene,nlf_sld_ene,tmp,div_sld_ene)

      df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)+tmp

    endsubroutine calc_energy_slope_limited
!***********************************************************************
    subroutine denergy_dt(f,df,p)
!
!  Calculate right hand side of entropy equation,
!  ds/dt = -u.grads + [H-C + div(K*gradT) + mu0*eta*J^2 + ...]/(rho*T)
!
!  17-sep-01/axel: coded
!   9-jun-02/axel: pressure gradient added to du/dt already here
!   2-feb-03/axel: added possibility of ionization
!
      use Diagnostics
      use EquationOfState, only: get_gamma_etc
      use Interstellar, only: calc_heat_cool_interstellar
      use Special, only: special_calc_energy
      use Sub
      use Viscosity, only: calc_viscous_heat
      use General, only: notanumber
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
!
      intent(inout)  :: f,p
      intent(inout) :: df
!
      real :: ztop,xi,profile_cor
      integer :: j
      real :: gamma,gamma_m1
!
      Hmax = 1./impossible
      ssmax = 1./impossible
      if (lfirstpoint) lproc_print=.true.
!
!  Identify module and boundary conditions.
!
      if (headtt.or.ldebug) print*,'denergy_dt: SOLVE denergy_dt'
      if (headtt) then
        call identify_bcs('ss',iss)
        print*,'denergy_dt: lnTT,cs2,cp1=', p%lnTT(1), p%cs2(1), p%cp1(1)
      endif
!
!  Pressure term in momentum equation (setting lpressuregradient_gas to
!  .false. allows suppressing pressure term for test purposes).
!
      if (lhydro) then
        if (lpressuregradient_gas) then
          if (notanumber(p%fpres)) then
            if (lproc_print) then
              print*, 'denergy_dt: it',it,'t',t,'p%fpres contains a NaN at iproc=', iproc
              if (.not.allproc_print) lproc_print=.false.
            endif
            if (ip<6) print*, 'p%fpres =',p%fpres
            !call fatal_error('denergy_dt','fatal_error w/o FORCE')
            !Fred reverted Axel's change above, reapplying FORCE to ensure all processes terminate, otherwise job hangs costing billing units
            !Axel to revisit why change was needed in due course
            call fatal_error('denergy_dt','fatal_error with FORCE', FORCE=.true.)
          endif
          df(l1:l2,m,n,iux:iuz) = df(l1:l2,m,n,iux:iuz) + p%fpres
!
!  If reference state is used, -grad(p')/rho is needed in momentum equation, hence fpres -> fpres + grad(p0)/rho.
!
          if (lreference_state) &
            df(l1:l2,m,n,iux) = df(l1:l2,m,n,iux) + reference_state(:,iref_gp)*p%rho1
        endif
!
!  Add pressure force from global density gradient.
!
        if (any(beta_glnrho_scaled/=0.0)) then
          if (headtt) print*, 'denergy_dt: adding global pressure gradient force'
          df(l1:l2,m,n,iux) = df(l1:l2,m,n,iux) - p%cs2*beta_glnrho_scaled(1)
          df(l1:l2,m,n,iuy) = df(l1:l2,m,n,iuy) - p%cs2*beta_glnrho_scaled(2)
          df(l1:l2,m,n,iuz) = df(l1:l2,m,n,iuz) - p%cs2*beta_glnrho_scaled(3)
        endif
!
!  Velocity damping in the coronal heating zone.
!  NOTE: same functionality as uuprof='damp_corona' in hydro.f90
!
        if (tau_cor>0) then
          ztop=xyz0(3)+Lxyz(3)
          if (z(n)>=z_cor) then
            xi=(z(n)-z_cor)/(ztop-z_cor)
            profile_cor=xi**2*(3-2*xi)
            df(l1:l2,m,n,iux:iuz) = df(l1:l2,m,n,iux:iuz) - profile_cor*f(l1:l2,m,n,iux:iuz)/tau_cor
          endif
        endif
!
      endif
!
!  Advection of entropy.
!  If pretend_lnTT=.true., we pretend that ss is actually lnTT
!  Otherwise, in the regular case with entropy, s is the dimensional
!  specific entropy, i.e. it is not divided by cp.
!  NOTE: in the entropy module it is lnTT that is advanced, so
!  there are additional cv1 terms on the right hand side.
!
      if (ladvection_entropy) then
        if (pretend_lnTT) then
          call get_gamma_etc(gamma); gamma_m1=gamma-1.
          df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) - p%divu*gamma_m1-p%uglnTT
        else
          if (lweno_transport) then
            df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss) - p%transprhos*p%rho1 + p%ss*p%rho1*p%transprho
          elseif (lfargo_advection) then
            df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) - p%uuadvec_gss
          else
            df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) - p%ugss
          endif
        endif
      endif
!
!  Add advection term from an imposed spatially constant gradient of S.
!  This makes sense really only for periodic boundary conditions.
!
      do j=1,3
        if (gradS0_imposed(j)/=0.) df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)-gradS0_imposed(j)*p%uu(:,j)
      enddo
!
!  Calculate viscous contribution to entropy.
!
      diffus_chi=0.; diffus_chi3=0.

      if (lviscosity .and. lviscosity_heat) call calc_viscous_heat(df,p,Hmax)
!
!  Entry possibility for "personal" entries.
!  In that case you'd need to provide your own "special" routine.
!
      if (lspecial) call special_calc_energy(f,df,p)
!
!  Thermal conduction delegated to different subroutines.
!
      if (lheatc_Kprof)    call calc_heatcond(f,df,p)
      if (lheatc_Kconst)   call calc_heatcond_constK(df,p)
      if (lheatc_sfluct)   call calc_heatcond_sfluct(df,p)
      if (lheatc_chiconst) call calc_heatcond_constchi(f,df,p)
      if (lheatc_chi_cspeed) call calc_heatcond_cspeed_chi(df,p)
      if (lheatc_sqrtrhochiconst) call calc_heatcond_sqrtrhochi(df,p)
      if (lheatc_shock.or.lheatc_shock2) call calc_heatcond_shock(df,p)
      if (lheatc_shock_profr) call calc_heatcond_shock_profr(df,p)
      if (lheatc_hyper3ss)    call calc_heatcond_hyper3(df,p)
      if (lheatc_spitzer)     call calc_heatcond_spitzer(df,p)
      if (lheatc_hubeny)      call calc_heatcond_hubeny(df,p)
      if (lheatc_kramers)     call calc_heatcond_kramers(f,df,p)
      if (lheatc_chit)        call calc_heatcond_chit(f,df,p)
      if (lheatc_smagorinsky) call calc_heatcond_smagorinsky(f,df,p)
      if (lheatc_corona) then
        call calc_heatcond_spitzer(df,p)
        call newton_cool(df,p)
        call calc_heat_cool_RTV(df,p)
      endif
      if (lheatc_tensordiffusion)call calc_heatcond_tensor(df,p)
      if (lheatc_hyper3ss_polar) call calc_heatcond_hyper3_polar(f,df)
      if (lheatc_hyper3ss_mesh)  call calc_heatcond_hyper3_mesh(f,df)
      if (lheatc_hyper3ss_aniso) call calc_heatcond_hyper3_aniso(f,df)
!
      if (lupdate_courant_dt) then
        maxdiffus=max(maxdiffus,diffus_chi)
        maxdiffus3=max(maxdiffus3,diffus_chi3)
      endif
      !!!if (lenergy_slope_limited.and.llast) &
      !!!  df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)-f(l1:l2,m,n,iFF_div_ss)
!
!     Slope-limited diffusion
!
      if (lenergy_slope_limited.and.llast) then
        if (lsld_every_step .or. lrmv) call calc_energy_slope_limited(f,df)
      endif
!
!  Explicit heating/cooling terms.
!
      if (lcalc_heat_cool) call calc_heat_cool(df,p,Hmax)
      if (tdown/=0.0) call newton_cool(df,p)
      if (cool_RTV/=0.0) call calc_heat_cool_RTV(df,p)
      if (lprestellar_cool_iso) call calc_heat_cool_prestellar(f,df,p)
!
!  Interstellar radiative cooling and UV heating.
!
      if (linterstellar) call calc_heat_cool_interstellar(f,df,p,Hmax)
!
!  Possibility of entropy relaxation in exterior region.
!
      if (tau_ss_exterior/=0.0) call calc_tau_ss_exterior(df,p)
!
!  Apply border profile
!
      if (lborder_profiles) call set_border_entropy(f,df,p)
!
!  Enforce maximum heating rate timestep constraint
!

      if (lupdate_courant_dt) then
        if (lthdiff_Hmax.or.idiag_dtH/=0) then
          if (lthdiff_Hmax) then
            ssmax=max(ssmax,abs(df(l1:l2,m,n,iss))*p%cv1)
            dt1_max=max(dt1_max,ssmax/cdts)
          elseif (lrhs_max) then
            dt1_max=max(dt1_max,abs(Hmax/p%ee/cdts))
          endif
        elseif (ldiagnos.and.idiag_tauhmin/=0) then
          ssmax=max(ssmax,abs(df(l1:l2,m,n,iss))*p%cv1)
        endif
      endif
!
!  Calculate entropy related diagnostics.
!
      call calc_diagnostics_energy(f,p)

    endsubroutine denergy_dt
!***********************************************************************
    subroutine calc_0d_diagnostics_energy(f,p)
!
!  Calculate entropy related diagnostics.
!
      use Diagnostics
      use EquationOfState, only: get_gamma_etc
      use Sub, only: cross, dot, dot2

      type(pencil_case) :: p

      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension(nx) :: ufpres, glnTT2, Ktmp
      real, dimension(nx) :: gT2,gs2,gTxgso,gTxgs2,chix
      real, dimension(nx,3) :: gTxgs
      real :: uT,fradz,TTtop
      integer :: i
      real :: gamma,gamma1

      if (ldiagnos) then

        !uT=unit_temperature !(define shorthand to avoid long lines below)
        uT=1. !(AB: for the time being; to keep compatible with auto-test

        if (ldt) then
          if (idiag_dtchi/=0) call max_mn_name(diffus_chi/cdtv,idiag_dtchi,l_dt=.true.)
          if (.not.lmultithread) then
            if (idiag_dtH/=0) then
              if (lthdiff_Hmax) then
                call max_mn_name(ssmax/cdts,idiag_dtH,l_dt=.true.)
              else
                call max_mn_name(Hmax/p%ee/cdts,idiag_dtH,l_dt=.true.)
              endif
            endif
          endif
          if (idiag_dtc/=0) call max_mn_name(sqrt(p%advec_cs2)/cdt,idiag_dtc,l_dt=.true.)
        endif

        if (idiag_Hmax/=0) call max_mn_name(Hmax/p%ee,idiag_Hmax)
        if (idiag_tauhmin/=0) then
          if (lthdiff_Hmax.and.ldt) then
            call max_mn_name(ssmax,idiag_tauhmin,lreciprocal=.true.)
          else
            call max_mn_name(Hmax/p%ee,idiag_tauhmin,lreciprocal=.true.)
          endif
        endif
        if (idiag_ssmax/=0) call max_mn_name(p%ss*uT,idiag_ssmax)
        if (idiag_ssmin/=0) call max_mn_name(-p%ss*uT,idiag_ssmin,lneg=.true.)
        if (idiag_TTmax/=0) call max_mn_name(p%TT*uT,idiag_TTmax)
        if (idiag_TTmin/=0) call max_mn_name(-p%TT*uT,idiag_TTmin,lneg=.true.)
        if (idiag_gTmax/=0) then
          call dot2(p%glnTT,glnTT2)
          call max_mn_name(p%TT*sqrt(glnTT2),idiag_gTmax)
        endif
        if (idiag_TTm/=0)    call sum_mn_name(p%TT*uT,idiag_TTm)
        if (idiag_pdivum/=0) call sum_mn_name(p%pp*p%divu,idiag_pdivum)
        call max_mn_name(p%yH,idiag_yHmax)
        call sum_mn_name(p%yH,idiag_yHm)
        if (idiag_ethm/=0)   call sum_mn_name(p%rho*p%ee,idiag_ethm)
        if (idiag_ethtot/=0) call integrate_mn_name(p%rho*p%ee,idiag_ethtot)
        if (idiag_ethdivum/=0) call sum_mn_name(p%rho*p%ee*p%divu,idiag_ethdivum)
        if (idiag_ssruzm/=0) call sum_mn_name(p%ss*p%rho*p%uu(:,3),idiag_ssruzm)
        if (idiag_ssuzm/=0) call sum_mn_name(p%ss*p%uu(:,3),idiag_ssuzm)
        call sum_mn_name(p%ss,idiag_ssm)
        if(idiag_ss_run_averm /= 0) call sum_mn_name(f(l1:l2,m,n,iss_run_aver),idiag_ss_run_averm)
        if (idiag_ssbycpm/=0) call sum_mn_name(p%ss*p%cp1,idiag_ssbycpm)
        if (idiag_ss2m/=0) call sum_mn_name(p%ss**2,idiag_ss2m)
        call sum_mn_name(p%ee,idiag_eem)
        call sum_mn_name(p%pp,idiag_ppm)
        if (idiag_ppmax/=0) call max_mn_name( p%pp,idiag_ppmax)
        if (idiag_ppmin/=0) call max_mn_name(-p%pp,idiag_ppmin,lneg=.true.)
        call sum_mn_name(p%cs2,idiag_csm,lsqrt=.true.)
        call max_mn_name(p%cs2,idiag_csmax,lsqrt=.true.)
        if (idiag_cgam/=0) call sum_mn_name(16.*real(sigmaSB)*p%TT**3*p%cp1*p%rho1,idiag_cgam)
        if (idiag_ugradpm/=0) then
          if (ldensity_nolog) then
            call sum_mn_name(p%cs2*(p%rho1*p%ugrho+p%ugss),idiag_ugradpm)
          else
            call sum_mn_name(p%cs2*(p%uglnrho+p%ugss),idiag_ugradpm)
          endif
        endif
        if (idiag_fconvm/=0) call sum_mn_name(p%cp*p%rho*p%uu(:,3)*p%TT,idiag_fconvm)
        if (idiag_ufpresm/=0) then
            ufpres=0.
            do i = 1,3
              ufpres=ufpres+p%uu(:,i)*p%fpres(:,i)
            enddo
            call sum_mn_name(ufpres,idiag_ufpresm)
        endif
        if (idiag_TT2m/=0) call sum_mn_name(p%TT**2,idiag_TT2m)
!
!  Analysis for the baroclinic term.
!
        if (idiag_gTrms/=0) then
          call dot2(p%gTT,gT2)
          call sum_mn_name(gT2,idiag_gTrms,lsqrt=.true.)
        endif
!
        if (idiag_gsrms/=0) then
          call dot2(p%gss,gs2)
          call sum_mn_name(gs2,idiag_gsrms,lsqrt=.true.)
        endif
!
        if (idiag_gTxgsrms/=0) then
          call cross(p%gTT,p%gss,gTxgs)
          call dot2(gTxgs,gTxgs2)
          call sum_mn_name(gTxgs2,idiag_gTxgsrms,lsqrt=.true.)
        endif

        if (idiag_gTxgsom/=0) then
          call cross(p%gTT,p%gss,gTxgs)
          call dot(p%oo,gTxgS,gTxgso)
          call sum_mn_name(gTxgso,idiag_gTxgsom)
        endif
!
!  Radiative heat flux at the bottom (assume here that hcond=hcond0=const).
!
        if (idiag_fradbot/=0) then
          if (n==n1 .and. lfirst_proc_z) then
            if (hcond0==0.) then
              Ktmp=chi*p%rho*p%cp
            else
              Ktmp=hcond0
            endif
            fradz=sum(-Ktmp*p%TT*p%glnTT(:,3)*dsurfxy)
          endif
          call surf_mn_name(fradz,idiag_fradbot,n1,lfirst_proc_z)
        endif
!
!  Radiative heat flux at the top (assume here that hcond=hcond0=const).
!
        if (idiag_fradtop/=0) then
          if (n==n2 .and. llast_proc_z) then
            if (hcond0==0.) then
              Ktmp=chi*p%rho*p%cp
            else
              Ktmp=hcond0
            endif
            fradz=sum(-Ktmp*p%TT*p%glnTT(:,3)*dsurfxy)
          endif
          call surf_mn_name(fradz,idiag_fradtop,n2,llast_proc_z)
        endif
!
!  Mean temperature at the top.
!
        if (idiag_TTtop/=0) then
          if (n==n2 .and. llast_proc_z) TTtop=sum(p%TT*dsurfxy)
          call surf_mn_name(TTtop,idiag_TTtop,n2,llast_proc_z)
        endif
!
!  Calculate integrated temperature in limited radial range.
!
        if (idiag_TTp/=0) then
          call get_gamma_etc(gamma); gamma1=1./gamma
          call sum_lim_mn_name(p%rho*p%cs2*gamma1,idiag_TTp,p)
        endif
!
!from calc_heatcond_kramers
        call sum_mn_name(K_kramers,idiag_Kkramersm)
        if (idiag_chikrammax/=0 .or. idiag_chikrammin/=0) then
          chix = p%cp1*K_kramers*p%rho1
          call max_mn_name(chix,idiag_chikrammax)
          if (idiag_chikrammin/=0) call max_mn_name(-chix,idiag_chikrammin,lneg=.true.)
        endif
        if (idiag_fracvph1m/=0) call sum_mn_name(penc_ones,idiag_fracvph1m,MASK=(p%ss <= ssmask1))
        if (idiag_fracvph2m/=0) call sum_mn_name(penc_ones,idiag_fracvph2m,MASK=(p%ss > ssmask1 .and. p%ss <= ssmask2))
        if (idiag_fracvph3m/=0) call sum_mn_name(penc_ones,idiag_fracvph3m,MASK=(p%ss > ssmask2))
      endif

    endsubroutine calc_0d_diagnostics_energy
!***********************************************************************
    subroutine calc_1d_diagnostics_energy(f,p)
!
      use Diagnostics
      use Sub, only: cross, dot2
!
      real, contiguous, dimension(:,:,:,:) :: f
      type(pencil_case) :: p
!
      real, dimension (nx,3) :: gTxgs
      real, dimension (nx) :: uzmask, gTT2
!
!  1-D averages.
!
      if (l1davgfirst) then
!
        if (idiag_ethmz/=0) call xysum_mn_name_z(p%rho*p%ee,idiag_ethmz)
        if (idiag_fradz/=0) call xysum_mn_name_z(-hcond0*p%gTT(:,3),idiag_fradz)
        if (idiag_fconvz/=0) call xysum_mn_name_z(p%cp*p%rho*p%uu(:,3)*p%TT,idiag_fconvz)
        if (idiag_fconvxmx/=0) call yzsum_mn_name_x(p%cp*p%rho*p%uu(:,1)*p%TT,idiag_fconvxmx)
        call yzsum_mn_name_x(p%ss,idiag_ssmx)
        if (idiag_ss2mx/=0) call yzsum_mn_name_x(p%ss**2,idiag_ss2mx)
        call xzsum_mn_name_y(p%ss,idiag_ssmy)
        call xysum_mn_name_z(p%ss,idiag_ssmz)
        if (idiag_ss2mz/=0) call xysum_mn_name_z(p%ss**2,idiag_ss2mz)
        call yzsum_mn_name_x(p%pp,idiag_ppmx)
        call xzsum_mn_name_y(p%pp,idiag_ppmy)
        call xysum_mn_name_z(p%pp,idiag_ppmz)
        call yzsum_mn_name_x(p%TT,idiag_TTmx)
        call xzsum_mn_name_y(p%TT,idiag_TTmy)
        call xysum_mn_name_z(p%TT,idiag_TTmz)
        if (idiag_fradz_constchi/=0) call xysum_mn_name_z(-chi*p%rho*p%TT*p%glnTT(:,3)/p%cp1,idiag_fradz_constchi)
        if (idiag_TT2mx/=0) call yzsum_mn_name_x(p%TT**2,idiag_TT2mx)
        if (idiag_TT2mz/=0) call xysum_mn_name_z(p%TT**2,idiag_TT2mz)
        if (idiag_ugradpmz/=0) then
          if (ldensity_nolog) then
            call xysum_mn_name_z(p%cs2*(p%rho1*p%ugrho+p%ugss),idiag_ugradpmz)
          else
            call xysum_mn_name_z(p%cs2*(p%uglnrho+p%ugss),idiag_ugradpmz)
          endif
        endif
        if (idiag_gradpxmz/=0) call xysum_mn_name_z(p%cs2*(p%glnrho(:,1)+p%gss(:,1)),idiag_gradpxmz)
        if (idiag_gradpymz/=0) call xysum_mn_name_z(p%cs2*(p%glnrho(:,2)+p%gss(:,2)),idiag_gradpymz)
        if (idiag_gradpzmz/=0) call xysum_mn_name_z(p%cs2*(p%glnrho(:,3)+p%gss(:,3)),idiag_gradpzmz)
        if (idiag_pdivumz/=0) call xysum_mn_name_z(p%pp*p%divu,idiag_pdivumz)
        if (idiag_uxTTmz/=0) call xysum_mn_name_z(p%uu(:,1)*p%TT,idiag_uxTTmz)
        if (idiag_uxTTmx/=0) call yzsum_mn_name_x(p%uu(:,1)*p%TT,idiag_uxTTmx)
        if (idiag_uyTTmx/=0) call yzsum_mn_name_x(p%uu(:,2)*p%TT,idiag_uyTTmx)
        if (idiag_uzTTmx/=0) call yzsum_mn_name_x(p%uu(:,3)*p%TT,idiag_uzTTmx)
        if (idiag_uyTTmz/=0) call xysum_mn_name_z(p%uu(:,2)*p%TT,idiag_uyTTmz)
        if (idiag_uzTTmz/=0) call xysum_mn_name_z(p%uu(:,3)*p%TT,idiag_uzTTmz)
        call phizsum_mn_name_r(p%ss,idiag_ssmr)
        call phizsum_mn_name_r(p%TT,idiag_TTmr)
        call xysum_mn_name_z(p%fpres(:,3),idiag_fpreszmz)
        if (idiag_gTT2mz/=0) then
          call dot2(p%gTT,gTT2)
          call xysum_mn_name_z(gTT2,idiag_gTT2mz)
        endif
        if (idiag_gss2mz/=0) then
          call dot2(p%gss,gTT2) ! gTT2 now gss^2
          call xysum_mn_name_z(gTT2,idiag_gss2mz)
        endif
        if (lFenth_as_aux) call xysum_mn_name_z(f(l1:l2,m,n,iFenth),idiag_Fenthz)
        if (lss_flucz_as_aux) then
          if (idiag_ssf2mz/=0) call xysum_mn_name_z(f(l1:l2,m,n,iss_flucz)**2,idiag_ssf2mz)
        endif
        if (lTT_flucz_as_aux) then
          if (idiag_TTf2mz/=0) call xysum_mn_name_z(f(l1:l2,m,n,iTT_flucz)**2,idiag_TTf2mz)
        endif
!
        if (idiag_Fenthupz/=0 .or. idiag_ssupmz/=0 .or. idiag_ss2upmz/=0 .or. &
            idiag_ssf2upmz/=0 .or. idiag_TTupmz/=0 .or. idiag_TT2upmz/=0 .or. &
            idiag_TTf2upmz/=0 .or. idiag_uzTTupmz/=0) then
          where (p%uu(:,3) > 0.)
            uzmask = 1
          elsewhere
            uzmask = 0.
          endwhere
!
          if (lFenth_as_aux) then
            if (idiag_Fenthupz/=0) call xysum_mn_name_z(uzmask*f(l1:l2,m,n,iFenth),idiag_Fenthupz)
          endif
          if (idiag_ssupmz  /=0) call xysum_mn_name_z(uzmask*p%ss,idiag_ssupmz)
          if (idiag_ss2upmz /=0) call xysum_mn_name_z(uzmask*p%ss**2,idiag_ss2upmz)
          if (lss_flucz_as_aux) then
            if (idiag_ssf2upmz/=0) call xysum_mn_name_z(uzmask*f(l1:l2,m,n,iss_flucz)**2,idiag_ssf2upmz)
          endif
          if (idiag_TTupmz  /=0) call xysum_mn_name_z(uzmask*p%TT,idiag_TTupmz)
          if (idiag_TT2upmz /=0) call xysum_mn_name_z(uzmask*p%TT**2,idiag_TT2upmz)
          if (lTT_flucz_as_aux) then
            if (idiag_TTf2upmz/=0) call xysum_mn_name_z(uzmask*f(l1:l2,m,n,iTT_flucz)**2,idiag_TTf2upmz)
          endif
          if (idiag_uzTTupmz/=0) call xysum_mn_name_z(uzmask*p%uu(:,3)*p%TT,idiag_uzTTupmz)
        endif
!
        if (idiag_Fenthdownz/=0 .or. idiag_ssdownmz/=0 .or. idiag_ss2downmz/=0 .or. &
            idiag_ssf2downmz/=0 .or. idiag_TTdownmz/=0 .or. idiag_TT2downmz/=0 .or. &
            idiag_TTf2downmz/=0 .or. idiag_uzTTdownmz/=0) then
          where (p%uu(:,3) < 0.)
            uzmask = 1
          elsewhere
            uzmask = 0.
          endwhere
          if (lFenth_as_aux) then
            if (idiag_Fenthdownz/=0) call xysum_mn_name_z(uzmask*f(l1:l2,m,n,iFenth),idiag_Fenthdownz)
          endif
          if (idiag_ssdownmz  /=0) call xysum_mn_name_z(uzmask*p%ss,idiag_ssdownmz)
          if (idiag_ss2downmz /=0) call xysum_mn_name_z(uzmask*p%ss**2,idiag_ss2downmz)
          if (lss_flucz_as_aux) then
            if (idiag_ssf2downmz/=0) call xysum_mn_name_z(uzmask*f(l1:l2,m,n,iss_flucz)**2,idiag_ssf2downmz)
          endif
          if (idiag_TTdownmz  /=0) call xysum_mn_name_z(uzmask*p%TT,idiag_TTdownmz)
          if (idiag_TT2downmz /=0) call xysum_mn_name_z(uzmask*p%TT**2,idiag_TT2downmz)
          if (lTT_flucz_as_aux) then
            if (idiag_TTf2downmz/=0) call xysum_mn_name_z(uzmask*f(l1:l2,m,n,iTT_flucz)**2,idiag_TTf2downmz)
          endif
          if (idiag_uzTTdownmz/=0) call xysum_mn_name_z(uzmask*p%uu(:,3)*p%TT,idiag_uzTTdownmz)
        endif
        if (idiag_fracvph1mz/=0) call xysum_mn_name_z(penc_ones,idiag_fracvph1mz,MASK=(p%ss <= ssmask1))
        if (idiag_fracvph2mz/=0) call xysum_mn_name_z(penc_ones,idiag_fracvph2mz,MASK=(p%ss > ssmask1 .and. p%ss <= ssmask2))
        if (idiag_fracvph3mz/=0) call xysum_mn_name_z(penc_ones,idiag_fracvph3mz,MASK=(p%ss > ssmask2))
!
!  For the 1D averages of the baroclinic term
!
        if (idiag_gTxgsxmz/=0 .or. idiag_gTxgsx2mz/=0 .or. &
            idiag_gTxgsymz/=0 .or. idiag_gTxgsy2mz/=0 .or. &
            idiag_gTxgszmz/=0 .or. idiag_gTxgsz2mz/=0) then
          call cross(p%gTT,p%gss,gTxgs)
          call xysum_mn_name_z(gTxgs(:,1),idiag_gTxgsxmz)
          call xysum_mn_name_z(gTxgs(:,2),idiag_gTxgsymz)
          call xysum_mn_name_z(gTxgs(:,3),idiag_gTxgszmz)
          if (idiag_gTxgsx2mz/=0) call xysum_mn_name_z(gTxgs(:,1)**2,idiag_gTxgsx2mz)
          if (idiag_gTxgsy2mz/=0) call xysum_mn_name_z(gTxgs(:,2)**2,idiag_gTxgsy2mz)
          if (idiag_gTxgsz2mz/=0) call xysum_mn_name_z(gTxgs(:,3)**2,idiag_gTxgsz2mz)
        endif
!
        if (idiag_fturbz>0) then
! from calc_heatcond_smagorinsky
          if (lheatc_smagorinsky) call xysum_mn_name_z(-Pr_smag1*p%nu_smag*p%rho*p%TT*gss1(:,3),idiag_fturbz)
! from calc_heatcond_constchi, calc_heatcond_kramers, calc_heatcond
          if (lheatc_Kprof.or.lheatc_chiconst.or.lheatc_kramers) then
            if (idiag_fturbz/=0) then
              if(chi_t == 0.) then
                call xysum_mn_name_z(spread(0.,1,nx),idiag_fturbz)
              else
                call xysum_mn_name_z(-chi_t*chit_prof*p%rho*p%TT*p%gss(:,3),idiag_fturbz)
              endif
            endif
          endif
        endif

! from calc_heatcond_chit
        if (idiag_fturbtz/=0) call xysum_mn_name_z(-chi_t0*chit_prof*p%rho*p%TT*p%gss(:,3),idiag_fturbtz)
! from calc_heatcond
        if (idiag_fturbmx/=0) call yzsum_mn_name_x(-chi_t*chit_prof*p%rho*p%TT*p%gss(:,1),idiag_fturbmx)
! from calc_heatcond_chit
        if (idiag_fturbfz/=0) call xysum_mn_name_z(-chit_prof_fluct*p%rho*p%TT*gss1(:,3),idiag_fturbfz)
! from calc_heatcond_chit
        if (idiag_fturbmz/=0) call xysum_mn_name_z(-chi_t0*chit_prof*p%rho*p%TT*gss0(:,3),idiag_fturbmz)
!
!  Radiative flux.
!
! from calc_heatcond
        if (lheatc_Kprof) then
!         if statement above guards against using uninitialized hcond
!         Note that when lread_hcond=T, hcond is read from a file, and
!         so hcond0 is irrelevant.
          if (idiag_fradz_Kprof/=0) call xysum_mn_name_z(-hcond*p%TT*p%glnTT(:,3),idiag_fradz_Kprof)
          if (idiag_fradmx/=0) call yzsum_mn_name_x(-hcond*p%TT*p%glnTT(:,1),idiag_fradmx)
        endif
! from calc_heatcond_constK
        if (lheatc_Kconst) then
!         if statement above guards against using uninitialized hcond_Kconst
!         (initializing it to zero would still presumably lead to lots of
!         unnecessary computation).
          if (idiag_fradmx/=0) call yzsum_mn_name_x(-hcond_Kconst*p%TT*p%glnTT(:,1),idiag_fradmx)
        endif
! from calc_heatcond_kramers
        if (idiag_fradz_kramers/=0) call xysum_mn_name_z(-K_kramers*p%TT*p%glnTT(:,3),idiag_fradz_kramers)
        call xysum_mn_name_z(K_kramers, idiag_Kkramersmz)
        call yzsum_mn_name_x(K_kramers, idiag_Kkramersmx)
        if (idiag_fradx_kramers/=0) call yzsum_mn_name_x(-K_kramers*p%rho*p%TT*p%glnTT(:,1),idiag_fradx_kramers)
! from calc_heatcond_constchi
        if (idiag_fradx_constchi/=0) call yzsum_mn_name_x(-chi*p%rho*p%TT*p%glnTT(:,1)/p%cp1,idiag_fradx_constchi)

      endif
!
    endsubroutine calc_1d_diagnostics_energy
!***********************************************************************
    subroutine calc_2d_diagnostics_energy(f,p)
!
!  2-D averages.
!
      use Diagnostics
      use Sub, only: cross, calc_slope_diff_flux

      type(pencil_case) :: p
      real, contiguous, dimension(:,:,:,:) :: f

      real, dimension (nx,3) :: gTxgs, tmpvec
      real, dimension (nx) :: tmp,sld_flux1,sld_flux2,sld_flux3

      if (l2davgfirst) then
!
!  Phi-averages
!
        call phisum_mn_name_rz(p%ss,idiag_ssmphi)
        if (idiag_ss2mphi/=0) call phisum_mn_name_rz(p%ss**2,idiag_ss2mphi)
        call phisum_mn_name_rz(p%cs2,idiag_cs2mphi)
        call phisum_mn_name_rz(p%TT,idiag_TTmphi)
        call phisum_mn_name_rz(p%pp,idiag_ppmphi)
        if (idiag_fconvrsphmphi/=0) call phisum_mn_name_rz(p%cp*p%rho*p%TT*(p%uu(:,1)*p%evr(:,1)+ &
                                    p%uu(:,2)*p%evr(:,2)+p%uu(:,3)*p%evr(:,3)),idiag_fconvrsphmphi)
        if (idiag_fconvthsphmphi/=0) call phisum_mn_name_rz(p%cp*p%rho*p%TT*(p%uu(:,1)*p%evth(:,1)+ &
                                     p%uu(:,2)*p%evth(:,2)+p%uu(:,3)*p%evth(:,3)),idiag_fconvthsphmphi)
        if (idiag_fconvpsphmphi/=0) call phisum_mn_name_rz(p%cp*p%rho*p%TT*p%uu(:,3),idiag_fconvpsphmphi)
        if (idiag_ursphTTmphi/=0) call phisum_mn_name_rz(p%TT*(p%uu(:,1)*p%evr(:,1)+ &
                                  p%uu(:,2)*p%evr(:,2)+p%uu(:,3)*p%evr(:,3)),idiag_ursphTTmphi)

        call zsum_mn_name_xy(p%TT,idiag_TTmxy)
        call ysum_mn_name_xz(p%TT,idiag_TTmxz)
        call zsum_mn_name_xy(p%ss,idiag_ssmxy)
        call ysum_mn_name_xz(p%ss,idiag_ssmxz)
        if (idiag_uxTTmxy/=0) call zsum_mn_name_xy(p%uu(:,1)*p%TT,idiag_uxTTmxy)
        call zsum_mn_name_xy(p%uu,idiag_uyTTmxy,(/0,1,0/),p%TT)
        call zsum_mn_name_xy(p%uu,idiag_uzTTmxy,(/0,0,1/),p%TT)
        if (idiag_fconvxy/=0) call zsum_mn_name_xy(p%cp*p%rho*p%uu(:,1)*p%TT,idiag_fconvxy)
        if (idiag_fconvyxy/=0) call zsum_mn_name_xy(p%uu,idiag_fconvyxy,(/0,1,0/),p%cp*p%rho*p%TT)
        if (idiag_fconvzxy/=0) call zsum_mn_name_xy(p%uu,idiag_fconvzxy,(/0,0,1/),p%cp*p%rho*p%TT)
        if (idiag_fradr_constchixy/=0) &
           call zsum_mn_name_xy(-chi*p%rho*p%TT*p%glnTT(:,1)/p%cp1,idiag_fradr_constchixy)
        call zsum_mn_name_xy(p%gTT(:,1),idiag_gTxmxy)
        call zsum_mn_name_xy(p%gTT,idiag_gTymxy,(/0,1,0/))
        call zsum_mn_name_xy(p%gTT,idiag_gTzmxy,(/0,0,1/))
        call zsum_mn_name_xy(p%gss(:,1),idiag_gsxmxy)
        call zsum_mn_name_xy(p%gss,idiag_gsymxy,(/0,1,0/))
        call zsum_mn_name_xy(p%gss,idiag_gszmxy,(/0,0,1/))

        if (chi_t/=0..and.chit_aniso/=0.) then
          if (idiag_fturbrxy/=0) call zsum_mn_name_xy(-chit_aniso_prof*p%rho*p%TT* &
                                 (costh(m)**2*p%gss(:,1)-sinth(m)*costh(m)*p%gss(:,2)),idiag_fturbrxy)
          if (idiag_fturbthxy/=0) then
            tmpvec(:,(/1,3/))=0.
            tmpvec(:,2)= -chit_aniso_prof*p%rho*p%TT*(-sinth(m)*costh(m)*p%gss(:,1)+sinth(m)**2*p%gss(:,2))
            call zsum_mn_name_xy(tmpvec,idiag_fturbthxy,(/0,1,0/))   ! not correct for Yin-Yang: phi component in tmpvec missing

          endif
        endif
! from calc_heatcond, calc_heatcond_kramers
        if (idiag_fturbxy/=0  ) call zsum_mn_name_xy(-chi_t*chit_prof*p%rho*p%TT*p%gss(:,1),idiag_fturbxy)
! from calc_heatcond
        if (idiag_fturbymxy/=0) call zsum_mn_name_xy(p%gss,idiag_fturbymxy,(/0,1,0/),-chi_t*chit_prof*p%rho*p%TT)
! from calc_heatcond_chit
        if (idiag_fturbrsphmphi/=0) call phisum_mn_name_rz(-chi_t1*p%rho*(gss0(:,1)*p%evr(:,1)+ &
                                    gss0(:,2)*p%evr(:,2)+gss0(:,3)*p%evr(:,3)),idiag_fturbrsphmphi)
! from calc_heatcond
        if (hcond0/=0.) then
          if (idiag_fradxy_Kprof/=0) call zsum_mn_name_xy(-hcond*p%TT*p%glnTT(:,1),idiag_fradxy_Kprof)
          if (idiag_fradymxy_Kprof/=0) call zsum_mn_name_xy(p%glnTT,idiag_fradymxy_Kprof,(/0,1,0/),-hcond*p%TT)
        endif
        if (idiag_fradrsphmphi_Kprof/=0) &
           call phisum_mn_name_rz(-hcond*p%TT*(p%glnTT(:,1)*p%evr(:,1)+ &
              p%glnTT(:,2)*p%evr(:,2)+p%glnTT(:,3)*p%evr(:,3)),idiag_fradrsphmphi_Kprof)
! from calc_heatcond_constK
        if (idiag_fradrsphmphi_Kconst/=0) &
           call phisum_mn_name_rz(-hcond_Kconst*p%TT*(p%glnTT(:,1)*p%evr(:,1)+ &
              p%glnTT(:,2)*p%evr(:,2)+p%glnTT(:,3)*p%evr(:,3)),idiag_fradrsphmphi_Kconst)

! from calc_heatcond_kramers
        if (idiag_fradxy_kramers/=0) call zsum_mn_name_xy(-K_kramers*p%TT*p%glnTT(:,1),idiag_fradxy_kramers)
        if (idiag_fradrsphmphi_kramers/=0) call phisum_mn_name_rz(-K_kramers*p%TT*(p%glnTT(:,1)*p%evr(:,1)+ &
            p%glnTT(:,2)*p%evr(:,2)+p%glnTT(:,3)*p%evr(:,3)),idiag_fradrsphmphi_kramers)
!
!  2D averages of the baroclinic term.
!
        if (idiag_gTxgsxmxy/=0 .or. idiag_gTxgsx2mxy/=0 .or. &
            idiag_gTxgsymxy/=0 .or. idiag_gTxgsy2mxy/=0 .or. &
            idiag_gTxgszmxy/=0 .or. idiag_gTxgsz2mxy/=0) then
          call cross(p%gTT,p%gss,gTxgs)
          call zsum_mn_name_xy(gTxgs(:,1),idiag_gTxgsxmxy)
          call zsum_mn_name_xy(gTxgs,idiag_gTxgsymxy,(/0,1,0/))
          call zsum_mn_name_xy(gTxgs,idiag_gTxgszmxy,(/0,0,1/))
          if (idiag_gTxgsx2mxy/=0) call zsum_mn_name_xy(gTxgs(:,1)**2,idiag_gTxgsxmxy)
          if (idiag_gTxgsy2mxy/=0) call zsum_mn_name_xy(gTxgs**2,idiag_gTxgsymxy,(/0,1,0/))
          if (idiag_gTxgsz2mxy/=0) call zsum_mn_name_xy(gTxgs**2,idiag_gTxgszmxy,(/0,0,1/))
        endif

        if (lenergy_slope_limited .and. it>1) then   !!!.and.lgpu) then
          if (idiag_slopelimrsphmphi/=0) then
            call calc_slope_diff_flux(f,iss,h_sld_ene,nlf_sld_ene,tmp,div_sld_ene, &
                                      flux1=sld_flux1,flux2=sld_flux2,flux3=sld_flux3)
            call phisum_mn_name_rz(sld_flux1*p%evr(:,1)+sld_flux2*p%evr(:,2)+sld_flux3*p%evr(:,3), &
                                   idiag_slopelimrsphmphi)
!print*, maxval(sld_flux1*p%evr(:,1)+sld_flux2*p%evr(:,2)+sld_flux3*p%evr(:,3))
          endif
        endif
      endif

    endsubroutine calc_2d_diagnostics_energy
!***********************************************************************
    subroutine calc_diagnostics_energy(f,p)

      real, contiguous, dimension(:,:,:,:) :: f
      type(pencil_case) :: p

      real, dimension(nx) :: thdiff
      real, dimension(nx) :: g2,Krho1
      real, dimension(nx,3) :: dummy
!
! Done here since with GPU, RHS is not evaluated and thus not diffus_chi.
!
      if (lmultithread .and. lupdate_courant_dt) then

        diffus_chi = 0.0
        if (lheatc_Kprof)    call calc_heatcond_arrays(f,p,thdiff)
        if (lheatc_chiconst) call calc_heatcond_constchi_arr(f,p,thdiff)
        if (lheatc_Kconst)   call calc_heatcond_constK_arrays(p,thdiff)
        if (lheatc_kramers) then
          call kramers_get_K(p,g2,Krho1)
          diffus_chi=diffus_chi+(p%cv1*Krho1+chi_t)*dxyz_2
        endif
        !TP: a bit ugly that we have this so explicitly here but works for now
        if (chi_t1/=0..and.lchit_fluct) then
          call get_chit_prof_fluct(dummy)
          diffus_chi=diffus_chi+chit_prof_fluct*dxyz_2
        endif
        maxdiffus=max(maxdiffus,diffus_chi)
      endif

      call calc_2d_diagnostics_energy(f,p)
      call calc_1d_diagnostics_energy(f,p)
      call calc_0d_diagnostics_energy(f,p)

    endsubroutine calc_diagnostics_energy
!***********************************************************************
    subroutine calc_ssmeanxy(f,ssmxy)
!
!  Calculate azimuthal (z) average of entropy
!
!  26-feb-14/MR: outsourced from energy_after_boundary
!
      use Sub, only: finalize_aver
!
      real, contiguous, dimension(:,:,:,:), intent(IN) :: f
      real, dimension (mx,my),            intent(OUT):: ssmxy
!
      integer :: l,m
      real :: fact
!
      fact=1./nzgrid
      do l=1,mx
        do m=1,my
          ssmxy(l,m)=fact*sum(f(l,m,n1:n2,iss))
        enddo
      enddo
!
      call finalize_aver(nprocz,3,ssmxy)
!
    endsubroutine calc_ssmeanxy
!***********************************************************************
    subroutine energy_before_boundary(f)
!
!  Actions to take before boundary conditions are set.
!
!   1-apr-20/joern: coded
!
      use EquationOfState, only: get_gamma_etc
      use Sub, only : step
!
      real, contiguous, dimension(:,:,:,:),target, intent(inout) :: f
      real, dimension (mx) :: cs2, prof_cs, fact_rho
      real :: rhotop, lnrhotop
      real :: gamma,gamma_m1,cv,cv1
!
!  Slope limited diffusion: update characteristic speed
!  Not staggered yet
!
      if (lslope_limit_diff .and. llast) then
!
        call get_gamma_etc(gamma,cv=cv); gamma_m1=gamma-1.; cv1=1./cv
!
        if (ldensity_nolog) then
          rhotop=exp(lnrho0)*((cs2top/cs20)**(1./gamma_m1))
        else
          lnrhotop=lnrho0+(1./gamma_m1)*log(cs2top/cs20)
        endif

        fact_rho=1.

        !!$omp target if (loffload) data map(to: ilnrho,iss,isld_char,w_sldchar_ene,w_sldchar_ene2,lnrho0,ldensity_nolog,gamma_m1,cv1,cs20,rhotop,lsld_char_rholimit,cs2top,lnrhotop,w_sldrat2,fact_wsld) is_device_ptr(cf)
        !!$omp teams distribute parallel do collapse(2)
        do n=1,mz
        do m=1,my
          if (ldensity_nolog) then
            cs2 = cs20*exp(gamma_m1*(log(f(:,m,n,irho))-lnrho0)+cv1*f(:,m,n,iss))
!
!  apply density correction, to enhance sld_char in regions of low density
!
            if (lsld_char_rholimit) fact_rho=1.+(rhotop/f(:,m,n,irho))**cs2top/cs2
!
          else
            cs2 = cs20*exp(gamma_m1*(f(:,m,n,ilnrho)-lnrho0)+cv1*f(:,m,n,iss))
!
!  apply density correction, to enhance sld_char in regions of low density
!
            if (lsld_char_rholimit) fact_rho=1.+exp((lnrhotop-f(:,m,n,ilnrho)))*cs2top/cs2
!
          endif
!
!  make sure cs2 contribution is always larger than cs2top
!  with a continuous transition from w_slchar_ene_top*sqrt(cs2top) to w_sldchar_ene*sqrt(cs2)
!
          if (lsld_char_cslimit) then
            if (w_sldchar_ene==0.0) then
              f(:,m,n,isld_char)=f(:,m,n,isld_char) + w_sldchar_ene2*sqrt(cs2top)
            else
              prof_cs=step(cs2,w_sldrat2*cs2top+cs2top/200.,cs2top/200.)
              f(:,m,n,isld_char) = f(:,m,n,isld_char) + w_sldchar_ene*prof_cs*sqrt(cs2) &
                                  + (1.-prof_cs)*w_sldchar_ene2*sqrt(cs2top)
            endif
          else   !MR: makes only sense for lsld_char_rholimit=T, but lsld_char_rholimit and lsld_char_cslimit should
                 !    then be mutually exclusive
!            f(:,m,n,isld_char)=f(:,m,n,isld_char)+w_sldchar_ene*cs2*fact_rho*fact_cs
            f(:,m,n,isld_char)=f(:,m,n,isld_char) + w_sldchar_ene*fact_wsld*sqrt(cs2*fact_rho)
          endif
        enddo
        enddo
        !!$omp end target

      endif
!
    endsubroutine energy_before_boundary
!***********************************************************************
    subroutine compute_z_average_sound_speed(f)

      use EquationOfState, only: get_gamma_etc
      use Sub, only: finalize_aver
      real, contiguous, dimension(:,:,:,:), intent(inout) :: f
!
!
      integer :: l
      real :: gamma,gamma_m1,cv,cv1,fact

!
      call get_gamma_etc(gamma,cv=cv); gamma_m1=gamma-1.; cv1=1./cv
!
      fact=1./nxygrid
      cs2mz=0.
      if (ldensity_nolog) then
        if (lreference_state) then
          do n=1,mz
            cs2mz(n)= fact*sum(cs20*exp(gamma_m1*(log(f(l1:l2,m1:m2,n,irho) &
                     +spread(reference_state(:,iref_rho),2,ny)) &
                     -lnrho0)+cv1*(f(l1:l2,m1:m2,n,iss)+reference_state(l-l1+1,iref_s))))
          enddo
        else
          do n=1,mz
            cs2mz(n)= fact*sum(cs20*exp(gamma_m1*(log(f(l1:l2,m1:m2,n,irho)) &
                     -lnrho0)+cv1*f(l1:l2,m1:m2,n,iss)))
          enddo
        endif
      else
        do n=1,mz
          cs2mz(n)= fact*sum(cs20*exp(gamma_m1*(f(l1:l2,m1:m2,n,ilnrho) &
                   -lnrho0)+cv1*f(l1:l2,m1:m2,n,iss)))
        enddo
      endif
      call finalize_aver(nprocxy,12,cs2mz)
    endsubroutine compute_z_average_sound_speed
!***********************************************************************
    subroutine energy_after_boundary_diagnostics(f)

      use EquationOfState, only: get_gamma_etc
      use Sub, only: finalize_aver

      real, contiguous, dimension(:,:,:,:),intent(INOUT) :: f
      real, dimension (mz) :: ruzmz
      real, dimension (mx,my) :: cs2p, ruzp
      real :: gamma,gamma_m1,cv,cv1,cp,cp1
      real :: fact, tmp1
!
!
!  Compute average sound speed cs2(z)
!
      if (lcalc_cs2mz_mean .or. lcalc_cs2mz_mean_diag) then
        if (lcalc_cs2mz_mean_diag) call compute_z_average_sound_speed(f)
!
!
!  Sound speed fluctuations as auxilliary array
!
        if (lTT_flucz_as_aux) then
          call get_gamma_etc(gamma,cp=cp,cv=cv); gamma_m1=gamma-1.; cp1=1./cp; cv1=1./cv
          tmp1=cp1/gamma_m1
          do n=1,mz
            f(l1:l2,m1:m2,n,iTT_flucz) = tmp1* &
            (cs20*exp(gamma_m1*(f(l1:l2,m1:m2,n,ilnrho)-lnrho0)+cv1*f(l1:l2,m1:m2,n,iss))-cs2mz(n))
          enddo
        endif
      endif
!
!  Enthalpy flux as auxilliary array
!
      if (lFenth_as_aux) then
!
        call get_gamma_etc(gamma,cp=cp,cv=cv); gamma_m1=gamma-1.; cp1=1./cp; cv1=1./cv
!
        tmp1=cp1/gamma_m1
!
        f(:,:,:,iFenth)=0.
!
        fact=1./nxygrid
        cs2p=0.
        ruzp=0.
        ruzmz=0.
        do n=1,mz
          ruzmz(n)= fact*sum(exp(f(l1:l2,m1:m2,n,ilnrho))*f(l1:l2,m1:m2,n,iuz))
        enddo
        call finalize_aver(nprocxy,12,ruzmz)
!
        do n=1,mz
          cs2p(l1:l2,m1:m2) = cs20*exp(gamma_m1*(f(l1:l2,m1:m2,n,ilnrho)-lnrho0)+cv1*f(l1:l2,m1:m2,n,iss))-cs2mz(n)
          ruzp(l1:l2,m1:m2) = exp(f(l1:l2,m1:m2,n,ilnrho))*f(l1:l2,m1:m2,n,iuz)-ruzmz(n)
          f(l1:l2,m1:m2,n,iFenth)=tmp1*cs2p(l1:l2,m1:m2)*ruzp(l1:l2,m1:m2)
        enddo
!
      endif
!
    endsubroutine energy_after_boundary_diagnostics
!***********************************************************************
    subroutine energy_after_boundary(f)
!
!  Calculate <s>, which is needed for diffusion with respect to xy-flucts.
!
!  17-apr-10/axel: adapted from magnetic_after_boundary
!  12-feb-15/MR  : changed for reference state; not yet done in averages of entropy.
!
      use EquationOfState, only: get_gamma_etc
      use Deriv, only: der_x, der2_x, der_z, der2_z
      use Mpicomm, only: mpiallreduce_sum, mpibcast_real_arr
      use Sub, only: finalize_aver,calc_all_diff_fluxes,div,smooth,global_mean
      Use General, only: random_number_wrapper
!
      real, contiguous, dimension(:,:,:,:),intent(INOUT) :: f
!
!
!
      integer :: l,m,n,lf
      real :: fact, tmp1
      real :: gamma,gamma_m1,cv,cv1
!
!  Compute horizontal average of entropy. Include the ghost zones,
!  because they have just been set.
!
      if (lcalc_ssmean) then
        fact=1./nxygrid
        do n=1,mz
          ssmz(n)=fact*sum(f(l1:l2,m1:m2,n,iss))
        enddo
        call finalize_aver(nprocxy,12,ssmz)
!
!  Entropy fluctuations as auxilliary array
!
        if (lss_flucz_as_aux) then
          do n=1,mz
            f(l1:l2,m1:m2,n,iss_flucz) = f(l1:l2,m1:m2,n,iss) - ssmz(n)
          enddo
        endif
!
!  Compute first and second derivatives.
!
        gssmz(n1:n2,1:2)=0.
        call der_z(ssmz,gssmz(n1:n2,3))
        call der2_z(ssmz,del2ssmz(n1:n2))
      endif
!
!  Compute yz- and z-averages of entropy.
!
      if (lcalc_ssmeanxy) then
!
!  Radial (yz) average
!
        fact=1./nyzgrid
        do l=1,mx
          ssmx(l)=fact*sum(f(l,m1:m2,n1:n2,iss))
        enddo
        call finalize_aver(nprocyz,23,ssmx)
!
        gssmx(:,2:3)=0.
        call der_x(ssmx,gssmx(:,1))
        call der2_x(ssmx,del2ssmx)
        if (lspherical_coords) del2ssmx=del2ssmx+2.*gssmx(:,1)/x(l1:l2)
!
!  Azimuthal (z) average
!
        fact=1./nzgrid
        do l=1,nx
          lf=l+nghost
          do m=1,my
            ssmxy(l,m)=fact*sum(f(lf,m,n1:n2,iss))
          enddo
        enddo
        call finalize_aver(nprocz,3,ssmxy)
!
      endif
!
!  Compute average sound speed cs2(x) and cs2(x,y)
!
      if (lcalc_cs2mean) then
!
        call get_gamma_etc(gamma,cv=cv); gamma_m1=gamma-1.; cv1=1./cv
!
        if (lcartesian_coords) then
          fact=1./nyzgrid
          do l=1,nx
            lf=l+nghost
            if (ldensity_nolog) then
              if (lreference_state) then
                cs2mx(l)= fact*sum(cs20*exp(gamma_m1*(log(f(lf,m1:m2,n1:n2,irho)+reference_state(l,iref_rho)) &
                         -lnrho0)+cv1*(f(lf,m1:m2,n1:n2,iss)+reference_state(l,iref_s))))
              else
                cs2mx(l)= fact*sum(cs20*exp(gamma_m1*(log(f(lf,m1:m2,n1:n2,irho)) &
                         -lnrho0)+cv1*f(lf,m1:m2,n1:n2,iss)))
              endif
            else
              cs2mx(l)= fact*sum(cs20*exp(gamma_m1*(f(lf,m1:m2,n1:n2,ilnrho) &
                       -lnrho0)+cv1*f(lf,m1:m2,n1:n2,iss)))
            endif
          enddo
        elseif (lspherical_coords) then
          fact=1./((cos(y0)-cos(y0+Lxyz(2)))*Lxyz(3))
          do l=1,nx
            lf=l+nghost
            tmp1=0.
            do n=n1,n2
              if (ldensity_nolog) then
                if (lreference_state) then
                  tmp1= tmp1+sum(cs20*exp(gamma_m1*(log(f(lf,m1:m2,n,irho)+reference_state(l,iref_rho)) &
                       -lnrho0)+cv1*(f(lf,m1:m2,n,iss)+reference_state(l,iref_s)))*dVol_y(m1:m2))*dVol_z(n)
                else
                  tmp1= tmp1+sum(cs20*exp(gamma_m1*(log(f(lf,m1:m2,n,irho)) &
                       -lnrho0)+cv1*f(lf,m1:m2,n,iss))*dVol_y(m1:m2))*dVol_z(n)
                endif
              else
                tmp1= tmp1+sum(cs20*exp(gamma_m1*(f(lf,m1:m2,n,ilnrho) &
                     -lnrho0)+cv1*f(lf,m1:m2,n,iss))*dVol_y(m1:m2))*dVol_z(n)
              endif
            enddo
            cs2mx(l)=tmp1
          enddo
          cs2mx=fact*cs2mx
        elseif (lcylindrical_coords) then
          call not_implemented('energy_after_boundary','calculation of mean c_s for cylidrical coordinates')
        endif
        call finalize_aver(nprocyz,23,cs2mx)
!
!  Do 2D averages at the same time
!
        fact=1./nzgrid
        cs2mxy = 0.
!
        do l=1,nx
          lf=l+nghost
          do m=1,my
            if (ldensity_nolog) then
              if (lreference_state) then
                cs2mxy(l,m)= fact*sum(cs20*exp(gamma_m1*(log(f(lf,m,n1:n2,irho)+reference_state(l,iref_rho)) &
                            -lnrho0)+cv1*(f(lf,m,n1:n2,iss)+reference_state(l,iref_s))))
              else
                cs2mxy(l,m)= fact*sum(cs20*exp(gamma_m1*(log(f(lf,m,n1:n2,irho)) &
                            -lnrho0)+cv1*f(lf,m,n1:n2,iss)))
              endif
            else
              cs2mxy(l,m)= fact*sum(cs20*exp(gamma_m1*(f(lf,m,n1:n2,ilnrho)-lnrho0)+cv1*f(lf,m,n1:n2,iss)))
            endif
          enddo
        enddo
        call finalize_aver(nprocz,3,cs2mxy)
!
      endif
!
!  Compute average sound speed cs2(z)
!
      if (lcalc_cs2mz_mean) call compute_z_average_sound_speed(f)
!
!  Compute volume average of entropy.
!
      if (lcalc_ss_volaverage) call global_mean(f,iss,ss_volaverage)
!
!  Slope limited diffusion following Rempel (2014)
!  First calculating the flux in a subroutine below
!  using a slope limiting procedure then storing in the
!  auxilaries variables in the f array. Finally the divergence
!  of the flux is calculated and stored in the f array.
!
      !!!if (lenergy_slope_limited.and.llast) then

        !!!f(:,:,:,iFF_diff1:iFF_diff2)=0.
        !!!call calc_all_diff_fluxes(f,iss,islope_limiter,h_slope_limited)
!if (ldiagnos.and.iproc==0) print'(a,i2,22(1x,e14.8))','iss,IPROC=', iproc, f(4,10,:,iss)
!if (ldiagnos.and.iproc==0) print'(a,i2,22(1x,e14.8)/)','iFF_diff1,IPROC=', iproc, f(4,10,:,iFF_diff1)
        !!!do n=n1,n2; do m=m1,m2
          !!!call div(f,iFF_diff,f(l1:l2,m,n,iFF_div_ss),.true.)
       !!! enddo; enddo

      !!!endif
!
!  Compute running average of entropy
!
      if (lss_running_aver) then
        if (t == 0. .or. t<dt) then
          f(:,:,:,iss_run_aver)=f(:,:,:,iss)
        endif
        f(:,:,:,iss_run_aver)=(1.-dt/tau_aver1)*f(:,:,:,iss_run_aver)+dt/tau_aver1*f(:,:,:,iss)
        if (lsmooth_ss_run_aver.and.lrmv) call smooth(f,iss_run_aver)
      endif
!
    endsubroutine energy_after_boundary
!***********************************************************************
    subroutine update_char_vel_energy(f)
!
!  Updates characteristic velocity for slope-limited diffusion.
!
!  25-sep-15/MR+joern: coded
!   9-oct-15/MR: added updating of characteristic velocity by sound speed
!  29-dec-15/joern: changed to staggered_max_scale
!
      use EquationOfState, only: eoscalc
!      use General, only: staggered_mean_scal
      use General, only: staggered_max_scal
!
      real, contiguous, dimension(:,:,:,:), intent(INOUT) :: f
!
      real, dimension(mx) :: cs2
!
      if (lslope_limit_diff) then
!
!  Calculate sound speed and store temporarily in first slot of diffusive fluxes.
!
        do n=1,mz; do m=1,my
          call eoscalc(f,mx,cs2=cs2)
          f(:,m,n,iFF_diff) = sqrt(cs2)   ! sqrt needed as we need the speed.
        enddo; enddo
!
!        call staggered_mean_scal(f,iFF_diff,iFF_char_c,w_sldchar_ene)
        call staggered_max_scal(f,iFF_diff,iFF_char_c,w_sldchar_ene)
!
      endif
!
    endsubroutine update_char_vel_energy
!***********************************************************************
    subroutine set_border_entropy(f,df,p)
!
!  Calculates the driving term for the border profile
!  of the ss variable.
!
!  28-jul-06/wlad: coded
!  28-apr-16/wlad: added case initial-temperature
!
      use EquationOfState, only: get_gamma_etc
      use BorderProfiles, only: border_driving, set_border_initcond
!
      real, contiguous, dimension(:,:,:,:) :: f
      type (pencil_case) :: p
      real, dimension(mx,my,mz,mvar) :: df
      real, dimension(nx) :: f_target
      real, dimension(nx) :: lnrho_init,ss_init,rho_init
      real :: gamma,gamma_m1,cv
!
      select case (borderss)
!
      case ('zero','0')
        f_target=0.0
        call border_driving(f,df,p,f_target,iss)
      case ('constant')
        f_target=ss_const
        call border_driving(f,df,p,f_target,iss)
      case ('initial-condition')
        call set_border_initcond(f,iss,f_target)
        call border_driving(f,df,p,f_target,iss)
      case ('initial-temperature')
!
!  This boundary condition drives the entropy back not to the initial entropy,
!  but to the initial _temperature_. It is useful for situations when the density
!  in the boundary goes very low and the initial entropy corresponds to a very high
!  temperature, making the simulation break. The sounds speed is
!
!    cs2=cs20*exp(ss/cv+gamma_m1*(lnrho-lnrho0))
!
!  So the entropy it corresponds to is
!
!    ss = cv*(log(cs2/cs20)-gamma_m1*(lnrho-lnrho0))
!
!  Keep the density and replace cs2 by the initial cs2 to drive ss to the initial temperature.
!
        call get_gamma_etc(gamma,cv=cv); gamma_m1=gamma-1.
!
        call set_border_initcond(f,iss,ss_init)
        if (ldensity_nolog) then
          call set_border_initcond(f,irho,rho_init)
          lnrho_init = log(rho_init)
        else
          call set_border_initcond(f,ilnrho,lnrho_init)
        endif
        !cs2_init = cs20*exp(gamma*cp1*ss_init+gamma_m1*(lnrho_init-lnrho0))
        !f_target = 1./(gamma*cp1)*(log(cs2_init/cs20)-gamma_m1*(p%lnrho-lnrho0))
!
!  The two lines above reduce to the one below
!
        f_target = ss_init - gamma_m1*cv*(p%lnrho-lnrho_init)
        call border_driving(f,df,p,f_target,iss)
!
      endselect
!
    endsubroutine set_border_entropy
!***********************************************************************
    subroutine calc_heatcond_constchi_arr(f,p,thdiff)
!
      use Diagnostics!, only: max_mn_name
      use EquationOfState, only: get_gamma_etc
      use Sub, only: dot, multmv_transp, multsv_mn

      real, dimension (nx), intent(out) :: thdiff
      real, contiguous, dimension(:,:,:,:) :: f
      type (pencil_case) :: p
!
      real, dimension(nx) :: g2
      real, dimension(nx,3) :: gradchit_prof
      real :: gamma
!
!  Check that chi is ok.
!
      if (headtt) print*,'calc_heatcond_constchi_arr: chi=',chi
!
!  Heat conduction
!  Note: these routines require revision when ionization turned on
!  The variable g2 is reused to calculate glnP.gss a few lines below.
!
!  diffusion of the form:
!  rho*T*Ds/Dt = ... + nab.(rho*cp*chi*gradT)
!        Ds/Dt = ... + cp*chi*[del2lnTT+(glnrho+glnTT).glnTT]
!
!  with additional turbulent diffusion
!  rho*T*Ds/Dt = ... + nab.(rho*T*chit*grads)
!        Ds/Dt = ... + chit*[del2ss+(glnrho+glnTT).gss]
!
      call dot(p%glnrho+p%glnTT,p%glnTT,g2)
      if (pretend_lnTT) then
        call get_gamma_etc(gamma)
        thdiff=gamma*chi*(p%del2lnTT+g2)
      else
        thdiff=chi*p%cp*(p%del2lnTT+g2)
      endif
      if (chi_t/=0.) then
        call get_prof_pencil(chit_prof,gradchit_prof,lsphere_in_a_box,1.,chit_prof1,chit_prof2,xbot,xtop,p,f, &
                             stored_prof=chit_prof_stored,stored_dprof=dchit_prof_stored)

        call dot(p%glnrho+p%glnTT,p%gss,g2)
        thdiff=thdiff+chi_t*chit_prof*(p%del2ss+g2)
        call dot(gradchit_prof,p%gss,g2)
        thdiff=thdiff+chi_t*g2

      endif
!
!  Check maximum diffusion from thermal diffusion.
!  With heat conduction, the second-order term for entropy is
!  gamma*chi*del2ss.
!
      if (lupdate_courant_dt) then
        if (leos_idealgas) then
          call get_gamma_etc(gamma)
          diffus_chi=diffus_chi+(gamma*chi)*dxyz_2
        else
          diffus_chi=diffus_chi+chi*dxyz_2
        endif
        if (chi_t/=0.) diffus_chi = diffus_chi+chi_t*chit_prof*dxyz_2
      endif
!
    endsubroutine calc_heatcond_constchi_arr
!***********************************************************************
    subroutine calc_heatcond_constchi(f,df,p)
!
!  Heat conduction for constant value of chi=K/(rho*cp)
!  This routine also adds in turbulent diffusion, if chi_t /= 0.
!  Ds/Dt = ... + 1/(rho*T) grad(flux), where
!  flux = chi*rho*gradT + chi_t*rho*T*grads
!  This routine is currently not correct when ionization is used.
!
!  29-sep-02/axel: adapted from calc_heatcond_simple
!  12-mar-06/axel: used p%glnTT and p%del2lnTT, so that general cp work ok
!
      use Diagnostics!, only: max_mn_name
      use EquationOfState, only: get_gamma_etc
      use Sub, only: dot, multmv_transp, multsv_mn
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
!
      intent(inout) :: df
      intent(in) :: p
!
      real, dimension(nx) :: thdiff

      call calc_heatcond_constchi_arr(f,p,thdiff)
!
!  Add heat conduction to entropy equation.
!
      df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)+thdiff
      if (headtt) print*,'calc_heatcond_constchi: added thdiff'

    endsubroutine calc_heatcond_constchi
!***********************************************************************
    subroutine calc_heatcond_cspeed_chi(df,p)
!
!  Adapted from Heat conduction for constant value to
!  include temperature dependence to handle high temperatures
!  in hot diffuse cores of SN remnants in interstellar chi propto sqrt(T)
!  This routine also adds in turbulent diffusion, if chi_t /= 0.
!  Ds/Dt = ... + 1/(rho*T) grad(flux), where
!  flux = chi*rho*gradT + chi_t*rho*T*grads
!  This routine is currently not correct when ionization is used.
!
!  19-mar-10/fred: adapted from calc_heatcond_constchi - still need to test
!                  physics
!  12-mar-06/axel: used p%glnTT and p%del2lnTT, so that general cp work ok
!
      use Diagnostics, only: max_mn_name
      use EquationOfState, only: get_gamma_etc
      use Sub, only: dot
!
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real, dimension (nx) :: thdiff,g2,thchi
      real :: gamma
!
      intent(inout) :: df
!
!  Check that chi is ok.
!
      if (headtt) print*,'calc_heatcond_cspeed_chi: chi=',chi
!
!  Heat conduction
!  Note: these routines require revision when ionization turned on
!  The variable g2 is reused to calculate glnP.gss a few lines below.
!
!  diffusion of the form:
!  rho*T*Ds/Dt = ... + nab.(rho*cp*chi*gradT)
!        Ds/Dt = ... + cp*chi*[del2lnTT+(glnrho+glnTT).glnTT]
!
!  Now chi=chi_0 sqrt(T) so additional 0.5*glnTT.glnTT
!
!  with additional turbulent diffusion
!  rho*T*Ds/Dt = ... + nab.(rho*T*chit*grads)
!        Ds/Dt = ... + chit*[del2ss+(glnrho+glnTT).gss]
!
!  Note: need thermally sensitive diffusion without magnetic field
!  for interstellar hydro runs to contrain SNr core temp
!  fred: 23.9.17 replaced 0.5 with chi_cspeed so exponent can be generalised
!
      thchi=chi*exp(chi_cspeed*p%lnTT)
      if (pretend_lnTT) then
        call dot(p%glnrho+(1.+chi_cspeed)*p%glnTT,p%glnTT,g2)
        call get_gamma_etc(gamma)
        thdiff=gamma*thchi*(p%del2lnTT+g2)
        if (chi_t/=0.) then
          call dot(p%glnrho+p%glnTT,p%gss,g2)
          thdiff=thdiff+chi_t*(p%del2ss+g2)
        endif
      else
        call dot(p%glnrho+(1.+chi_cspeed)*p%glnTT,p%glnTT,g2)
        thdiff=thchi*(p%del2lnTT+g2)*p%cp
        if (chi_t/=0.) then
          call dot(p%glnrho+p%glnTT,p%gss,g2)
!
!  Provisional expression for magnetic chi_t quenching;
!  (Derivatives of B are still missing.
!
          if (chiB==0.) then
            thdiff=thdiff+chi_t*(p%del2ss+g2)
          else
            thdiff=thdiff+chi_t*(p%del2ss+g2)/(1.+chiB*p%b2)
          endif
        endif
      endif
!
!  Add heat conduction to entropy equation.
!
      df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)+thdiff
      if (headtt) print*,'calc_heatcond_cspeed_chi: added thdiff'
!
!  Check maximum diffusion from thermal diffusion.
!  With heat conduction, the second-order term for entropy is
!  gamma*chi*del2ss.
!
      if (lupdate_courant_dt) then
        if (leos_idealgas) then
          call get_gamma_etc(gamma)
          diffus_chi=diffus_chi+(gamma*thchi+chi_t)*dxyz_2
        else
          diffus_chi=diffus_chi+(thchi+chi_t)*dxyz_2
        endif
      endif
!
    endsubroutine calc_heatcond_cspeed_chi
!***********************************************************************
    subroutine calc_heatcond_sqrtrhochi(df,p)
!
!  Adapted from Heat conduction for constant value to
!  include temperature dependence to handle high temperatures
!  in hot diffuse cores of SN remnants in interstellar chi propto sqrt(rho)
!  This routine also adds in turbulent diffusion, if chi_t /= 0.
!  Ds/Dt = ... + 1/(rho*T) grad(flux), where
!  flux = chi*rho*gradT + chi_t*rho*T*grads
!  This routine is currently not correct when ionization is used.
!
!  19-mar-10/fred: adapted from calc_heatcond_constchi - still need to test
!                  physics
!  12-mar-06/axel: used p%glnTT and p%del2lnTT, so that general cp work ok
!
      use Diagnostics, only: max_mn_name
      use EquationOfState, only: get_gamma_etc
      use Sub, only: dot
!
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real, dimension (nx) :: thdiff,g2,rhochi
      real :: gamma
!
      intent(inout) :: df
!
!  Check that chi is ok.
!
      if (headtt) print*,'calc_heatcond_sqrtrhochi: chi_rho=',chi_rho
!
!  Heat conduction
!  Note: these routines require revision when ionization turned on
!  The variable g2 is reused to calculate glnP.gss a few lines below.
!
!  diffusion of the form:
!  rho*T*Ds/Dt = ... + nab.(rho*cp*chi*gradT)
!        Ds/Dt = ... + cp*chi*[del2lnTT+(glnrho+glnTT).glnTT]
!
!  with additional turbulent diffusion
!  rho*T*Ds/Dt = ... + nab.(rho*T*chit*grads)
!        Ds/Dt = ... + chit*[del2ss+(glnrho+glnTT).gss]
!
!  Note: need thermally sensitive diffusion without magnetic field
!  for interstellar hydro runs to contrain SNr core temp
!
      rhochi=chi_rho*sqrt(p%rho1)
      if (pretend_lnTT) then
        call dot(p%glnrho+p%glnTT,p%glnTT,g2)
        call get_gamma_etc(gamma)
        thdiff=gamma*rhochi*(p%del2lnTT+g2)
        if (chi_t/=0.) then
          call dot(p%glnrho+p%glnTT,p%gss,g2)
          thdiff=thdiff+chi_t*(p%del2ss+g2)
        endif
      else
        call dot(p%glnrho+p%glnTT,p%glnTT,g2)
!AB:  divide by p%cp1, since we don't have cp here.
        thdiff=rhochi*(p%del2lnTT+g2)/p%cp1
        if (chi_t/=0.) then
          call dot(p%glnrho+p%glnTT,p%gss,g2)
!
!  Provisional expression for magnetic chi_t quenching;
!  derivatives of B are still missing.
!
          if (chiB==0.) then
            thdiff=thdiff+chi_t*(p%del2ss+g2)
          else
            thdiff=thdiff+chi_t*(p%del2ss+g2)/(1.+chiB*p%b2)
          endif
        endif
      endif
!
!  Add heat conduction to entropy equation.
!
      df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)+thdiff
      if (headtt) print*,'calc_heatcond_sqrtrhochi: added thdiff'
!
!  Check maximum diffusion from thermal diffusion.
!  With heat conduction, the second-order term for entropy is
!  gamma*chi*del2ss.
!
      if (lupdate_courant_dt) then
        if (leos_idealgas) then
          call get_gamma_etc(gamma)
          diffus_chi=diffus_chi+(gamma*rhochi+chi_t)*dxyz_2
        else
          diffus_chi=diffus_chi+(rhochi+chi_t)*dxyz_2
        endif
      endif
!
    endsubroutine calc_heatcond_sqrtrhochi
!***********************************************************************
    subroutine calc_heatcond_hyper3(df,p)
!
!  Naive hyperdiffusivity of entropy.
!
!  17-jun-05/anders: coded
!
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
!
      real, dimension (nx) :: thdiff
!
      intent(inout) :: df
!
!  Check that chi_hyper3 is ok.
!
      if (headtt) print*, 'calc_heatcond_hyper3: chi_hyper3=', chi_hyper3
!
!  Heat conduction.
!
      thdiff = chi_hyper3 * p%del6ss
!
!  Add heat conduction to entropy equation.
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
      if (headtt) print*,'calc_heatcond_hyper3: added thdiff'
!
!  Check maximum diffusion from thermal diffusion.
!
      if (lupdate_courant_dt) diffus_chi3=diffus_chi3+chi_hyper3*dxyz_6
!
    endsubroutine calc_heatcond_hyper3
!***********************************************************************
    subroutine calc_heatcond_hyper3_aniso(f,df)
!
!  Naive anisotropic hyperdiffusivity of entropy.
!
!  11-may-09/wlad: coded
!
      use Sub, only: del6fj
!
      real, contiguous, dimension(:,:,:,:),intent(in) :: f
      real, contiguous, dimension(:,:,:,:),intent(inout) :: df
!
      real, dimension (nx) :: thdiff
!
!  Check that chi_hyper3_aniso is ok.
!
      if (headtt) print*,'calc_heatcond_hyper3_aniso: chi_hyper3_aniso=',chi_hyper3_aniso
!
!  Heat conduction.
!
      call del6fj(f,chi_hyper3_aniso,iss,thdiff)
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
!
      if (lupdate_courant_dt) &
        diffus_chi3=diffus_chi3 + (chi_hyper3_aniso(1)*dline_1(:,1)**6 + &
                                   chi_hyper3_aniso(2)*dline_1(:,2)**6 + &
                                   chi_hyper3_aniso(3)*dline_1(:,3)**6)
!
    endsubroutine calc_heatcond_hyper3_aniso
!***********************************************************************
    subroutine calc_heatcond_hyper3_polar(f,df)
!
!  Naive hyperdiffusivity of entropy in polar coordinates.
!
!  03-aug-08/wlad: coded
!
      use Deriv, only: der6
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
!
      intent(in)  :: f
      intent(inout) :: df
!
      integer :: j
      real, dimension (nx) :: thdiff,tmp
!
      if (headtt) print*, 'calc_heatcond_hyper3_polar: chi_hyper3=', chi_hyper3
!
      thdiff=0.
      do j=1,3
        call der6(f,iss,tmp,j,IGNOREDX=.true.)
        thdiff = thdiff + chi_hyper3*pi4_1*tmp*dline_1(:,j)**2
      enddo
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
!
      if (headtt) print*,'calc_heatcond_hyper3_polar: added thdiff'
!
      if (lupdate_courant_dt) diffus_chi3=diffus_chi3+chi_hyper3*pi4_1*dxmin_pencil**4
!
    endsubroutine calc_heatcond_hyper3_polar
!***********************************************************************
    subroutine calc_heatcond_hyper3_mesh(f,df)
!
!  Naive resolution-independent hyperdiffusivity of entropy
!
!  25-dec-10/wlad: coded
!
      use Deriv, only: der6
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
!
      intent(in)  :: f
      intent(inout) :: df
!
      real, dimension (nx) :: thdiff,tmp,advec_hypermesh_ss
      integer :: j
!
      if (headtt) print*, 'calc_heatcond_hyper3_mesh: chi_hyper3=', chi_hyper3
!
      thdiff=0.0
      do j=1,3
        call der6(f,iss,tmp,j,IGNOREDX=.true.)
        if (ldynamical_diffusion) then
          thdiff = thdiff + chi_hyper3_mesh * tmp * dline_1(:,j)
        else
          thdiff = thdiff + chi_hyper3_mesh*pi5_1/60.*tmp*dline_1(:,j)
        endif
      enddo
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
!
      if (headtt) print*,'calc_heatcond_hyper3_mesh: added thdiff'
!
      if (lupdate_courant_dt) then
        if (ldynamical_diffusion) then
          diffus_chi3 = diffus_chi3 + chi_hyper3_mesh * sum(abs(dline_1),2)
          advec_hypermesh_ss = 0.0
        else
          advec_hypermesh_ss=chi_hyper3_mesh*pi5_1*sqrt(dxyz_2)
        endif
        advec2_hypermesh=advec2_hypermesh+advec_hypermesh_ss**2
      endif
!
    endsubroutine calc_heatcond_hyper3_mesh
!***********************************************************************
    subroutine calc_heatcond_shock(df,p)
!
!  Adds in shock entropy diffusion. There is potential for
!  recycling some quantities from previous calculations.
!  Ds/Dt = ... + 1/(rho*T) grad(flux), where
!  flux = chi_shock*rho*T*grads
!  (in comments we say chi_shock, but in the code this is "chi_shock*shock")
!  This routine should be ok with ionization.
!
!  20-jul-03/axel: adapted from calc_heatcond_constchi
!  19-nov-03/axel: added chi_t also here.
!  22-aug-14/joern: removed chi_t from here.
!
      use Diagnostics, only: max_mn_name
      use EquationOfState, only: get_gamma_etc
      use Sub, only: dot
!
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real, dimension (nx) :: thdiff,g2,gshockglnTT,gshockgss
      real :: gamma
!
      intent(in) :: p
      intent(inout) :: df
!
!  Check that chi is ok.
!
      if (headtt) print*,'calc_heatcond_shock: use shock diffusion'
      if (headtt) print*,'calc_heatcond_shock: chi_shock=',chi_shock
!
!  Calculate terms for shock diffusion:
!  Ds/Dt = ... + chi_shock*[del2ss + (glnchi_shock+glnpp).gss]
!
      call dot(p%gshock,p%glnTT,gshockglnTT)
      call dot(p%glnrho+p%glnTT,p%glnTT,g2)
!
!  Shock entropy diffusivity.
!  Write: chi_shock = chi_shock0*shock, and gshock=grad(shock), so
!  Ds/Dt = ... + chi_shock0*[shock*(del2ss+glnpp.gss) + gshock.gss]
!
      if (lheatc_shock) then
        if (pretend_lnTT) then
          call get_gamma_etc(gamma)
          thdiff=gamma*chi_shock*(p%shock*(p%del2lnrho+g2)+gshockglnTT)
        else
          if (lchi_shock_density_dep) then
            call dot(p%gshock,p%gss,gshockgss)
            call dot(twothird*p%glnrho+p%glnTT,p%gss,g2)
            thdiff=exp(-onethird*p%lnrho)*chi_shock* &
                   (p%shock*(exp(twothird*p%lnrho)*p%del2ss+g2)+gshockgss)
          else
            thdiff=chi_shock*(p%shock*(p%del2lnTT+g2)+gshockglnTT)
          endif
        endif
      endif
      if (lheatc_shock2) then
        if (pretend_lnTT) then
          call get_gamma_etc(gamma)
          thdiff=gamma*chi_shock2*(p%shock**2*(p%del2lnrho+g2)+gshockglnTT)
        else
          if (lchi_shock_density_dep) then
            call dot(p%gshock,p%gss,gshockgss)
            call dot(twothird*p%glnrho+p%glnTT,p%gss,g2)
            thdiff=exp(-onethird*p%lnrho)*chi_shock2* &
                   (p%shock**2*(exp(twothird*p%lnrho)*p%del2ss+g2)+2*p%shock*gshockgss)
          else
            thdiff=chi_shock2*(p%shock**2*(p%del2lnTT+g2)+2*p%shock*gshockglnTT)
          endif
        endif
      endif
!
!  Add heat conduction to entropy equation.
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
      if (headtt) print*,'calc_heatcond_shock: added thdiff'
!
!  Check maximum diffusion from thermal diffusion.
!  With heat conduction, the second-order term for entropy is
!  gamma*chi*del2ss.
!
      if (lupdate_courant_dt) then
        if (leos_idealgas) then
          if (lchi_shock_density_dep) then
            if (lheatc_shock) &
                diffus_chi=diffus_chi+exp(-onethird*p%lnrho)*chi_shock*p%shock*p%cp1*dxyz_2
            if (lheatc_shock2) &
                diffus_chi=diffus_chi+exp(-onethird*p%lnrho)*chi_shock2*p%shock**2*p%cp1*dxyz_2
          else
            call get_gamma_etc(gamma)
            if (lheatc_shock ) diffus_chi=diffus_chi+(gamma*chi_shock*p%shock)*dxyz_2
            if (lheatc_shock2) diffus_chi=diffus_chi+(gamma*chi_shock2*p%shock**2)*dxyz_2
          endif
        else
          if (lheatc_shock ) diffus_chi=diffus_chi+(chi_shock*p%shock)*dxyz_2
          if (lheatc_shock2) diffus_chi=diffus_chi+(chi_shock2*p%shock**2)*dxyz_2
        endif
      endif
!
    endsubroutine calc_heatcond_shock
!***********************************************************************
    subroutine calc_heatcond_shock_profr(df,p)
!.
!  21-aug-14/joern: adapted from calc_heatcond_shock
!                   but no chit adding anymore
!
      use Diagnostics, only: max_mn_name
      use EquationOfState, only: get_gamma_etc
      use Sub, only: dot, step, der_step
!
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real, dimension (nx) :: thdiff,g2,gshockglnTT,gchiglnTT,pchi_shock
      real, dimension (nx,3) :: gradchi_shock
      real :: gamma
!
      intent(in) :: p
      intent(inout) :: df
!
!  Check that chi is ok.
!
      if (headtt) print*,'calc_heatcond_shock_profr: chi_shock,chi_jump_shock=',chi_shock,chi_jump_shock
!
      pchi_shock = chi_shock + chi_shock*(chi_jump_shock-1.)*step(p%r_mn,xchi_shock,widthchi_shock)
!
      gradchi_shock(:,1) = chi_shock*(chi_jump_shock-1.)*der_step(p%r_mn,xchi_shock,widthchi_shock)
      gradchi_shock(:,2:3) = 0.

      call dot(p%gshock,p%glnTT,gshockglnTT)
      call dot(p%glnrho+p%glnTT,p%glnTT,g2)
!
!  Shock entropy diffusivity with a radial profile
!  Write: chi_shock = pchi_shock*shock, gshock=grad(shock)
!  and gradchi_shock=grad(pchi_shock) so
!  Ds/Dt = ... + pchi_shock*[shock*(del2ss+glnTT.gss+glnrho.gss) + gshock.gss]
!              + shock*gradchi_shock.gss
!
      if (headtt) print*,'calc_heatcond_shock_profr: use shock diffusion with radial profile'

      call dot(p%gshock,p%glnTT,gshockglnTT)
      call dot(p%glnrho+p%glnTT,p%glnTT,g2)
      call dot(gradchi_shock,p%glnTT,gchiglnTT)
!
      if (pretend_lnTT) then
        call get_gamma_etc(gamma)
        thdiff=gamma*(pchi_shock*(p%shock*(p%del2lnrho+g2)+gshockglnTT)+gchiglnTT*p%shock)
      else
        thdiff=pchi_shock*(p%shock*(p%del2lnTT+g2)+gshockglnTT)+gchiglnTT*p%shock
      endif
!
!  Add heat conduction to entropy equation.
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
      if (headtt) print*,'calc_heatcond_shock_profr: added thdiff'
!
!  Check maximum diffusion from thermal diffusion.
!  With heat conduction, the second-order term for entropy is
!  gamma*pchi*del2ss.
!
      if (lupdate_courant_dt) then
        if (leos_idealgas) then
          call get_gamma_etc(gamma)
          diffus_chi=diffus_chi+(gamma*pchi_shock*p%shock)*dxyz_2
        else
          diffus_chi=diffus_chi+(pchi_shock*p%shock)*dxyz_2
        endif
      endif
!
    endsubroutine calc_heatcond_shock_profr
!***********************************************************************
    subroutine calc_heatcond_constK_arrays(p,thdiff)
!
!  Heat conduction.
!
!   8-jul-02/axel: adapted from Wolfgang's more complex version
!  30-mar-06/ngrs: simplified calculations using p%glnTT and p%del2lnTT
!
!
      use Diagnostics, only: max_mn_name, yzsum_mn_name_x, phisum_mn_name_rz
      use EquationOfState, only: get_gamma_etc
      use Sub, only: dot
      type (pencil_case) :: p

      real, dimension (nx) :: thdiff
      real :: gamma
      real, dimension (nx) :: chix,g2
!
!  This particular version assumes a simple polytrope, so mpoly is known.
!
      if (headtt) print*,'calc_heatcond_constK_arrays: hcond=', hcond_Kconst
!
!  Heat conduction
!  Note: these routines require revision when ionization turned on
!
! NB: the following left in for the record, but the version below,
!     using del2lnTT & glnTT, is simpler
!
!chix = p%rho1*hcond*p%cp1                    ! chix = K/(cp rho)
!glnT = gamma*p%gss*spread(p%cp1,2,3) + gamma_m1*p%glnrho ! grad ln(T)
!glnThcond = glnT !... + glhc/spread(hcond,2,3)    ! grad ln(T*hcond)
!call dot(glnT,glnThcond,g2)
!thdiff =  p%rho1*hcond * (gamma*p%del2ss*p%cp1 + gamma_m1*p%del2lnrho + g2)
!
!  diffusion of the form:
!  rho*T*Ds/Dt = ... + nab.(K*gradT)
!        Ds/Dt = ... + K/rho*[del2lnTT+(glnTT)^2]
!
! NB: chix = K/(cp rho) is needed for diffus_chi calculation
!
      chix = p%rho1*hcond_Kconst*p%cp1
!
!  Put empirical heat transport suppression by the B-field.
!
      if (chiB/=0.) chix = chix/(1.+chiB*p%b2)
      call dot(p%glnTT,p%glnTT,g2)
!
      if (pretend_lnTT) then
        call get_gamma_etc(gamma)
        thdiff = gamma*chix * (p%del2lnTT + g2)
      else
        thdiff = p%rho1*hcond_Kconst * (p%del2lnTT + g2)
      endif
!
!  Check maximum diffusion from thermal diffusion.
!  With heat conduction, the second-order term for entropy is
!  gamma*chix*del2ss.
!
      if (lupdate_courant_dt) then
        call get_gamma_etc(gamma)
        diffus_chi=diffus_chi+gamma*chix*dxyz_2
      endif
    endsubroutine calc_heatcond_constK_arrays
!***********************************************************************
    subroutine calc_heatcond_constK(df,p)
!
!  Heat conduction.
!
!   8-jul-02/axel: adapted from Wolfgang's more complex version
!  30-mar-06/ngrs: simplified calculations using p%glnTT and p%del2lnTT
!
!
      type (pencil_case) :: p
      real, contiguous, dimension(:,:,:,:) :: df
!
      intent(in) :: p
      intent(inout) :: df

      real, dimension (nx) :: thdiff

      call calc_heatcond_constK_arrays(p,thdiff)
!
!  Add heat conduction to entropy equation.
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
      if (headtt) print*,'calc_heatcond_constK: added thdiff'
!
    endsubroutine calc_heatcond_constK
!***********************************************************************
    subroutine calc_heatcond_spitzer(df,p)
!
!  Calculates heat conduction parallel and perpendicular (isotropic)
!  to magnetic field lines.
!
!  See: Solar MHD; Priest 1982
!
!  10-feb-04/bing: coded
!
      use Debug_IO, only: output_pencil
      use EquationOfState, only: get_gamma_etc
      use Sub, only: dot2_mn, multsv_mn, tensor_diffusion_coef
!
      real, contiguous, dimension(:,:,:,:) :: df
      real, dimension (nx,3) :: gvKpara,gvKperp,tmpv,tmpv2
      real, dimension (nx) :: bb2,thdiff,b1
      real, dimension (nx) :: tmps,vKpara,vKperp
      real :: gamma
!
      integer ::i,j
      type (pencil_case) :: p
!
      intent(in) :: p
      intent(inout) :: df
!
!  Calculate variable diffusion coefficients along pencils.
!
      call dot2_mn(p%bb,bb2)
      b1=1./max(tiny(bb2),bb2)
!
      vKpara = Kgpara * exp(p%lnTT)**3.5
      vKperp = Kgperp * b1*exp(2*p%lnrho+0.5*p%lnTT)
!
!  Calculate gradient of variable diffusion coefficients.
!
      tmps = 3.5 * vKpara
      call multsv_mn(tmps,p%glnTT,gvKpara)!
!
      do i=1,3
        tmpv(:,i)=0.
        do j=1,3
           tmpv(:,i)=tmpv(:,i) + p%bb(:,j)*p%bij(:,j,i)
        enddo
      enddo
      call multsv_mn(2*b1,tmpv,tmpv2)
      tmpv=2.*p%glnrho+0.5*p%glnTT-tmpv2
      call multsv_mn(vKperp,tmpv,gvKperp)
!
!  Calculate diffusion term.
!
      call tensor_diffusion_coef(p%glnTT,p%hlnTT,p%bij,p%bb,vKperp,vKpara,thdiff, &
                                 GVKPERP=gvKperp,GVKPARA=gvKpara)
!
      if (lfirst .and. ip == 13) then
        call output_pencil('spitzer.dat',thdiff,1)
        call output_pencil('viscous.dat',p%visc_heat*exp(p%lnrho),1)
      endif
!
      thdiff = thdiff*exp(-p%lnrho-p%lnTT)
!
      df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss) + thdiff
!
      if (lupdate_courant_dt) then
        call get_gamma_etc(gamma)
        dt1_max=max(dt1_max,maxval(abs(thdiff)*gamma)/(cdts))
        diffus_chi=diffus_chi+p%cv1*Kgpara*exp(2.5*p%lnTT-p%lnrho)*dxyz_2
      endif
!
    endsubroutine calc_heatcond_spitzer
!***********************************************************************
    subroutine calc_heatcond_tensor(df,p)
!
!  Calculates heat conduction parallel and perpendicular (isotropic)
!  to magnetic field lines.
!
!  24-aug-09/bing: moved from denergy_dt to here
!
      use Diagnostics, only: max_mn_name
      use Sub, only: tensor_diffusion_coef, dot, dot2
!
      real, contiguous, dimension(:,:,:,:) :: df
      real, dimension (nx) :: cosbgT,gT2,b2,rhs
      real, dimension (nx) :: vKpara,vKperp
!
      type (pencil_case) :: p
!
      vKpara(:) = Kgpara
      vKperp(:) = Kgperp
!
      call tensor_diffusion_coef(p%glnTT,p%hlnTT,p%bij,p%bb,vKperp,vKpara,rhs,llog=.true.)
      where (p%rho <= tiny(0.0)) p%rho1=0.0
!
      df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)+rhs*p%rho1
!
      call dot(p%bb,p%glnTT,cosbgT)
      call dot2(p%glnTT,gT2)
      call dot2(p%bb,b2)
!
      where ((gT2<=tini).or.(b2<=tini))
        cosbgT=0.
      elsewhere
        cosbgT=cosbgT/sqrt(gT2*b2)
      endwhere
!
      if (lupdate_courant_dt) then
        diffus_chi=diffus_chi + cosbgT*p%cv1*Kgpara*exp(-p%lnrho)*dxyz_2
      endif
!
    endsubroutine calc_heatcond_tensor
!***********************************************************************
    subroutine calc_heatcond_hubeny(df,p)
!
!  Vertically integrated heat flux from a thin globaldisc.
!  Taken from D'Angelo et al. 2003, ApJ, 599, 548, based on
!  the grey analytical model of Hubeny 1990, ApJ, 351, 632
!
!  07-feb-07/wlad+heidar : coded
!
      real, contiguous, dimension(:,:,:,:) :: df
      real, dimension (nx) :: tau,cooling,kappa,a1,a3
      real :: a2,kappa0,kappa0_cgs
!
      type (pencil_case) :: p
!
      intent(in) :: p
      intent(out) :: df
!
      if (headtt) print*,'enter heatcond hubeny'
!
      kappa0_cgs=2.0e-6  !cm2/g
      kappa0=real(kappa0_cgs*unit_density/unit_length)
      kappa=kappa0*p%TT**2
!
!  Optical Depth tau=kappa*rho*H
!  If we are using 2D, the pencil value p%rho is actually
!  sigma, the column density, sigma=rho*2*H.
!
      if (nzgrid==1) then
        tau = 0.5*kappa*p%rho
!
!  Analytical gray description of Hubeny (1990).
!  a1 is the optically thick contribution,
!  a3 the optically thin one.
!
        a1=0.375*tau ; a2=0.433013 ; a3=0.25/tau
!
        cooling = real(2*sigmaSB*p%TT**4/(a1+a2+a3))
!
        df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss) - cool_fac*cooling
!
      endif
!
    endsubroutine calc_heatcond_hubeny
!***********************************************************************
    subroutine hcond0_kramers_at_time(hcond_kramers_amp)
!
!  Use a cubic ramp with zero slope at both ends. The shared input
!  hcond0_kramers retains its initial value for boundary conditions.
!
      real, intent(OUT) :: hcond_kramers_amp
      real :: elapsed, fraction
!
      hcond_kramers_amp = hcond0_kramers
      if (t>tstart_kramers) then
        elapsed = t-tstart_kramers
        if (elapsed>=tau_kramers) then
          hcond_kramers_amp = hcond0_kramers+dhcond0_kramers
        else
          fraction = elapsed/tau_kramers
          hcond_kramers_amp = hcond0_kramers+dhcond0_kramers*fraction**2*(3.0-2.0*fraction)
        endif
      endif
!
    endsubroutine hcond0_kramers_at_time
!***********************************************************************
    subroutine kramers_get_K(p,g2,Krho1,hcond_kramers_amp_out)
!
!  23-oct-2025/TP: carved from calc_heatcond_kramers
!
      use Sub, only: dot

      type(pencil_case),   intent(IN)  :: p
      real, dimension(nx), intent(OUT) :: g2
      real, dimension(nx), intent(OUT) :: Krho1
      real, optional,      intent(OUT) :: hcond_kramers_amp_out

      real, dimension(nx) :: g2_chi
      real :: hcond_kramers_amp
!
      hcond_kramers_amp = hcond0_kramers
      if (dhcond0_kramers/=0.0) call hcond0_kramers_at_time(hcond_kramers_amp)
      if (present(hcond_kramers_amp_out)) hcond_kramers_amp_out = hcond_kramers_amp
!
      K_kramers = hcond_kramers_amp*p%rho1**(2.*nkramers)*p%TT**(6.5*nkramers)
      Krho1 = K_kramers*p%rho1   ! = K/rho
      call dot(-2.*nkramers*p%glnrho+(6.5*nkramers+1)*p%glnTT,p%glnTT,g2)
!
      if (chimax_kramers>0. .or. chimin_kramers>0.) &
        call dot(p%glnrho+p%glnTT, p%glnTT, g2_chi)

      if (chimax_kramers>0.) then
        where (Krho1 > chimax_kramers/p%cp1)
          Krho1 = chimax_kramers/p%cp1
          K_kramers = chimax_kramers*p%rho/p%cp1
          g2 = g2_chi
        endwhere
      endif
      if (chimin_kramers>0.) then
        where (Krho1 < chimin_kramers/p%cp1)
          Krho1 = chimin_kramers/p%cp1
          K_kramers = chimin_kramers*p%rho/p%cp1
          g2 = g2_chi
        endwhere
      endif

    endsubroutine kramers_get_K
!***********************************************************************
    subroutine calc_heatcond_kramers(f,df,p)
!
!  Heat conduction using Kramers' opacity law
!
!  23-feb-11/pete: coded
!  24-aug-15/MR: bounds for chi introduced
!  20-jun-2024/KG: fix implementation of the chi bounds
!
      use Sub, only: dot
      use General, only: notanumber
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
!
      intent(in) :: p
      intent(inout) :: df
!
      real, dimension(nx) :: thdiff, g2
      real, dimension(nx) :: Krho1, del2ss1
      real, dimension(nx,3) :: gradchit_prof
      real :: hcond_kramers_amp
      integer :: j
!
!  Diffusion of the form
!      rho*T*Ds/Dt = ... + nab.(K*gradT),
!  where
!      K = K_0*(T**6.5/rho**2)**n.
!  In reality n=1, but we may need to use n\=1 for numerical reasons.
!
!  g2 is grad(ln(K) + ln(T)).grad(ln(T))
!
      call kramers_get_K(p,g2,Krho1,hcond_kramers_amp)
!
      thdiff = Krho1*(p%del2lnTT+g2)
!
! MR: Why here? conductivities are cumulative!
!
      if (chi_t/=0.0) then
!
        gss1=p%gss
        if (lcalc_ssmean) then
          do j=1,3; gss1(:,j)=gss1(:,j)-gssmz(n,j); enddo
          del2ss1=p%del2ss-del2ssmz(n)
        else if (lcalc_ssmeanxy) then
          do j=1,3; gss1(:,j)=gss1(:,j)-gssmx(:,j); enddo
          del2ss1=p%del2ss-del2ssmx
        else
          del2ss1=p%del2ss
        endif
        call dot(p%glnrho+p%glnTT,gss1,g2)
        call get_prof_pencil(chit_prof,gradchit_prof,lsphere_in_a_box,1.,chit_prof1,chit_prof2,xbot,xtop,p,f, &
                             stored_prof=chit_prof_stored,stored_dprof=dchit_prof_stored)
        thdiff=thdiff+chi_t*chit_prof*(del2ss1+g2)
        call dot(gradchit_prof,gss1,g2)
        thdiff=thdiff+chi_t*g2
      endif
!
      if (pretend_lnTT) thdiff = p%cv1*thdiff
!
!  Check for NaNs initially.
!
      if (headt .and. (hcond_kramers_amp/=0.0)) then
        if (notanumber(p%rho1))   print*,'calc_heatcond_kramers: NaNs in rho1'
        if (notanumber(Krho1))    print*,'calc_heatcond_kramers: NaNs in K/rho'
        if (notanumber(p%del2ss)) print*,'calc_heatcond_kramers: NaNs in del2ss'
        if (notanumber(p%TT))     print*,'calc_heatcond_kramers: NaNs in TT'
        if (notanumber(p%glnTT))  print*,'calc_heatcond_kramers: NaNs in glnT'
        if (notanumber(g2))       print*,'calc_heatcond_kramers: NaNs in g2'
        if (notanumber(thdiff))   print*,'calc_heatcond_kramers: NaNs in thdiff'
!
!  Most of these should trigger the following trap.
!
        if (notanumber(thdiff)) then
          if (lproc_print) then
            print*,'calc_heatcond_kramers: m,n,y(m),z(n)=', m, n, y(m), z(n)
            if (.not.allproc_print) lproc_print=.false.
          endif
          call fatal_error_local('calc_heatcond_kramers','NaNs in thdiff')
        endif
      endif
!
!  At the end of this routine, add all contribution to
!  thermal diffusion on the rhs of the entropy equation,
!  so Ds/Dt = ... + thdiff = ... + (...)/(rho*T)
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
!
      if (headtt) print*,'calc_heatcond_kramers: added thdiff'
!
!  Check maximum diffusion from thermal diffusion.
!  NB: With heat conduction, the second-order term for entropy is
!    gamma*chix*del2ss.
!
      if (lupdate_courant_dt) diffus_chi=diffus_chi+(p%cv1*Krho1+chi_t)*dxyz_2
!
    endsubroutine calc_heatcond_kramers
!***********************************************************************
    subroutine calc_heatcond_smagorinsky(f,df,p)
!
!  Heat conduction using Smagorinsky viscosity
!
!  21-apr-17/pete: coded
!
      use Diagnostics
      use Sub, only: dot, grad
      use General, only: notanumber
!
      real, contiguous, dimension(:,:,:,:) :: df
      real, contiguous, dimension(:,:,:,:) :: f
      type (pencil_case) :: p
      real, dimension (nx) :: thdiff, chix, g2
!
      intent(in) :: p
      intent(inout) :: f,df
!
      real, dimension(nx) :: del2ss1
      real, dimension(nx,3) :: gradnu
      integer :: j
!
      thdiff=0.
!
!  Diffusion of the form
!     rho*T*Ds/Dt = ... + nab.((nu_smag/Pr_smag)*rho*T*grads),
!
      if (lcalc_ssmean) then
        do j=1,3; gss1(:,j)=p%gss(:,j)-gssmz(n,j); enddo
        del2ss1=p%del2ss-del2ssmz(n)
      else if (lcalc_ssmeanxy) then
        do j=1,3;gss1(:,j)=p%gss(:,j)-gssmx(:,j); enddo
        del2ss1=p%del2ss-del2ssmx
      else
        gss1=p%gss
        del2ss1=p%del2ss
      endif
      if (lchit_noT) then
        call dot(p%glnrho,gss1,g2)
      else
        call dot(p%glnrho+p%glnTT,gss1,g2)
      endif
      thdiff=Pr_smag1*p%nu_smag*(del2ss1+g2)
!
      call grad(f,inusmag,gradnu)
!
      call dot(gradnu,gss1,g2)
      thdiff=thdiff+Pr_smag1*g2
!
!  Here chix = nu_smag/Pr_smag is needed for diffus_chi calculation.
!
      chix = Pr_smag1*p%nu_smag
!
!  2d-averages
!
!      if (l2davgfirst) then
!        if (idiag_fradxy_kramers/=0) call zsum_mn_name_xy(-Krho1*p%TT*p%glnTT(:,1),idiag_fradxy_kramers)
!      endif
!
!  Check for NaNs initially.
!
      if (headt .and. (Pr_smag1/=0.0)) then
        if (notanumber(p%rho1))   print*,'calc_heatcond_smagorinsky: NaNs in rho1'
        if (notanumber(chix))     print*,'calc_heatcond_smagorinsky: NaNs in chix'
        if (notanumber(p%del2ss)) print*,'calc_heatcond_smagorinsky: NaNs in del2ss'
        if (notanumber(p%TT))     print*,'calc_heatcond_smagorinsky: NaNs in TT'
        if (notanumber(p%glnTT))  print*,'calc_heatcond_smagorinsky: NaNs in glnT'
        if (notanumber(g2))       print*,'calc_heatcond_smagorinsky: NaNs in g2'
        if (notanumber(thdiff))   print*,'calc_heatcond_smagorinsky: NaNs in thdiff'
!
!  Most of these should trigger the following trap.
!
        if (notanumber(thdiff)) then
          if (lproc_print) then
            print*,'calc_heatcond_smagorinsky: m,n,y(m),z(n)=', m, n, y(m), z(n)
            if (.not.allproc_print) lproc_print=.false.
          endif
          call fatal_error_local('calc_heatcond_smagorinsky','NaNs in thdiff')
        endif
      endif
!
!  At the end of this routine, add all contribution to
!  thermal diffusion on the rhs of the entropy equation,
!  so Ds/Dt = ... + thdiff = ... + (...)/(rho*T)
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
!
      if (headtt) print*,'calc_heatcond_smagorinsky: added thdiff'
!
!  Check maximum diffusion from thermal diffusion.
!  NB: With heat conduction, the second-order term for entropy is
!    gamma*chix*del2ss.
!
      if (lupdate_courant_dt) diffus_chi=diffus_chi+(p%cv1/p%cp1*chix)*dxyz_2
!
    endsubroutine calc_heatcond_smagorinsky
!***********************************************************************
    subroutine calc_heatcond_arrays(f,p,thdiff)
!
!  Non-mutating calculations of calc_heatcond
!
!  14-sep-25/TP: carved from calc_heatcond
!
      use Diagnostics
      use Debug_IO, only: output_pencil
      use Sub, only: dot, g2ij
      use General, only: notanumber

      type (pencil_case), intent(IN) :: p
      real, contiguous, dimension(:,:,:,:), intent(IN) :: f
      real, dimension (nx), intent(OUT) :: thdiff
      real, dimension (nx,3) :: glnThcond,glhc
      real, dimension (nx) :: g2,del2ss1,chix
      real, dimension (nx) :: glnrhoglnT
      real, dimension (nx,3) :: gradchit_prof
      real, dimension (nx,3,3) :: tmp
      !real, save :: z_prev=-1.23e20
      real :: s2,c2,sc
      integer :: j
!
!  Heat conduction.
!
      if (hcond0/=0..or.lread_hcond.or.lhcond_global) then
        if (headtt) then
          print*,'calc_heatcond_arrays: hcond0=',hcond0
          print*,'calc_heatcond_arrays: lgravz=',lgravz
          print*,'calc_heatcond: lhcond_global=',lhcond_global
          if (lgravz) print*,'calc_heatcond_arrays: Fbot,Ftop=',Fbot,Ftop
        endif

        call get_prof_pencil(hcond,glhc,lsphere_in_a_box.or.lcylinder_in_a_box, &
                             hcond0,hcond1,hcond2,r_bcz,r_ext,p,f,hcond_prof,dlnhcond_prof,llog=.true.)
!
!  Diffusion of the form
!
!  rho*T*Ds/Dt = ... + nab.(K*gradT)
!        Ds/Dt = ... + K/rho*[del2lnTT+(glnTT+glnhcond).glnTT]
!
!  where chix = K/(cp rho) is needed for diffus_chi calculation.
!  Kishore: While it is correct to use cp in the expression for chix, cv is used to preserve the old behaviour.
!
        if (notanumber(p%glnTT)) call fatal_error_local('calc_heatcond', 'NaNs in p%glnTT')

        glnThcond = p%glnTT + glhc    ! grad ln(T*hcond)
        call dot(p%glnTT,glnThcond,g2)
        if (pretend_lnTT) then
          thdiff = p%cv1*p%rho1*hcond * (p%del2lnTT + g2)
          chix = p%rho1*hcond*p%cv1
        else
          if (lhcond0_density_dep) then
            call dot(p%glnTT,p%glnrho,glnrhoglnT)
            thdiff = sqrt(p%rho1)*hcond * (p%del2lnTT + g2+0.5*glnrhoglnT)
            chix = sqrt(p%rho1)*hcond*p%cv1
          else
            thdiff = p%rho1*hcond * (p%del2lnTT + g2)
            chix = p%rho1*hcond*p%cv1
          endif
        endif
!
!DM+GG This is done earlier now. The profile writing done earlier in this
! code also includes the ghost zones. This commented line may stay longer
! than the ones above.
!      if (lgravz) call write_zprof('hcond',hcond)
!
      endif  ! hcond0/=0.
!
!  "Turbulent" entropy diffusion.
!
!  Traditionally only present if g.gradss > 0 (unstable stratification)
!  but this is not currently being checked.
!
      if (chi_t/=0.) then
        if (headtt) print*,'calc_headcond_arrays: "turbulent" entropy diffusion: chi_t=',chi_t
        call get_prof_pencil(chit_prof,gradchit_prof,lsphere_in_a_box,1.,chit_prof1,chit_prof2,xbot,xtop,p,f, &
                             stored_prof=chit_prof_stored,stored_dprof=dchit_prof_stored)
!
!  'Standard' formulation where the flux contains temperature:
!
!  ... + div(rho*T*chi_t*grads) = ... + chi_t*[del2s + (glnrho+glnTT+glnchi).grads]
!
!  Alternative (correct?) formulation where temperature is absent from the flux:
!
!  ... + div(rho*chi_t*grads) = ... + chi_t*[del2s + (glnrho+glnchi).grads]
!
!  If lcalc_ssmean=T or lcalc_ssmeanxy=T, mean stratification is subtracted.
!
        if (lcalc_ssmean .or. lcalc_ssmeanxy) then
          if (lcalc_ssmean) then
            do j=1,3; gss1(:,j)=p%gss(:,j)-gssmz(n,j); enddo
            del2ss1=p%del2ss-del2ssmz(n)
          else if (lcalc_ssmeanxy) then
            do j=1,3; gss1(:,j)=p%gss(:,j)-gssmx(:,j); enddo
            del2ss1=p%del2ss-del2ssmx
          endif
!
          if (lchit_noT) then
            call dot(p%glnrho,gss1,g2)
          else
            call dot(p%glnrho+p%glnTT,gss1,g2)
          endif
!
          thdiff=thdiff+chi_t*chit_prof*(del2ss1+g2)
          call dot(gradchit_prof,gss1,g2)
          thdiff=thdiff+chi_t*g2
        else
          if (lchit_noT) then
            call dot(p%glnrho,p%gss,g2)
          else
            call dot(p%glnrho+p%glnTT,p%gss,g2)
          endif
!
          thdiff=thdiff+chi_t*chit_prof*(p%del2ss+g2)
          call dot(gradchit_prof,p%gss,g2)
          thdiff=thdiff+chi_t*g2
        endif
!
!  Turbulent entropy diffusion with rotational anisotropy:
!    chi_ij = chi_t*(delta_{ij} + chit_aniso*Om_i*Om_j),
!  where chit_aniso=chi_Om/chi_t. The first term is the isotropic part,
!  which is already dealt with above. The current formulation works only
!  in spherical coordinates. Here we assume axisymmetry so all off-diagonals
!  involving phi-indices are neglected.
!
        if (chit_aniso/=0.0 .and. lspherical_coords) then
          if (headtt) print*, 'calc_heatcond: '// &
                      'anisotropic "turbulent" entropy diffusion: chit_aniso=',chit_aniso
!
          sc=sinth(m)*costh(m)
          c2=costh(m)**2
          s2=sinth(m)**2
!
!  Possibility to use a simplified version where only chi_{theta r} is
!  affected by rotation (cf. Brandenburg, Moss & Tuominen 1992).
!
          if (lchit_aniso_simplified) then
!
            call g2ij(f,iss,tmp)
            thdiff = thdiff+chit_aniso_prof*((1.-3.*c2)*r1_mn*p%gss(:,1) + &
                     (-sc*tmp(:,1,2))+(p%glnrho(:,2)+p%glnTT(:,2))*(-sc*p%gss(:,1)))
          else
!
!  Otherwise use the full formulation.
!
            thdiff=thdiff + ((dchit_aniso_prof*c2+chit_aniso_prof/x(l1:l2))*p%gss(:,1)+ &
                            sc*(chit_aniso_prof/x(l1:l2)-dchit_aniso_prof)*p%gss(:,2))
!
            call g2ij(f,iss,tmp)
            thdiff=thdiff+chit_aniso_prof* &
                ((-sc*(tmp(:,1,2)+tmp(:,2,1))+c2*tmp(:,1,1)+s2*tmp(:,2,2))+ &
                ((p%glnrho(:,1)+p%glnTT(:,1))*(c2*p%gss(:,1)-sc*p%gss(:,2))+ &
                ( p%glnrho(:,2)+p%glnTT(:,2))*(s2*p%gss(:,2)-sc*p%gss(:,1))))
          endif
        endif
      endif
!
!  Check maximum diffusion from thermal diffusion.
!  NB: With heat conduction, the second-order term for entropy is
!    gamma*chix*del2ss.
!
      if (lupdate_courant_dt) then
        if (hcond0/=0..or.lread_hcond.or.lhcond_global) diffus_chi=diffus_chi+chix*dxyz_2
        if (chi_t/=0.) diffus_chi=diffus_chi+chi_t*chit_prof*dxyz_2
      endif
!
!  Check for NaNs initially.
!
      if (hcond0/=0..or.lread_hcond.or.lhcond_global.or.chi_t/=0.) then
        if (headt) then
!
          if (notanumber(p%rho1))    print*,'calc_heatcond_arrays: NaNs in rho1'
          if (chi_t/=0.) then
            if (notanumber(p%del2ss))  print*,'calc_heatcond_arrays: NaNs in del2ss'
          endif
          if (hcond0/=0..or.lread_hcond.or.lhcond_global) then
            if (notanumber(hcond))     print*,'calc_heatcond_arrays: NaNs in hcond'
            if (notanumber(1/hcond))   print*,'calc_heatcond_arrays: NaNs in 1/hcond'
            if (notanumber(glhc))      print*,'calc_heatcond_arrays: NaNs in glhc'
            if (notanumber(chix))      print*,'calc_heatcond_arrays: NaNs in chix'
            if (notanumber(glnThcond)) print*,'calc_heatcond_arrays: NaNs in glnThcond'
          endif
          if (notanumber(g2))        print*,'calc_heatcond_arrays: NaNs in g2'
!
!  Most of these should trigger the following trap.
!
          if (notanumber(thdiff)) then
            if (lproc_print) then
              print*,'calc_heatcond_arrays: NaNs in thdiff'
              print*,'calc_heatcond_arrays: m,n,y(m),z(n)=', m, n, y(m), z(n)
              if (.not.allproc_print) lproc_print=.false.
            endif
            call fatal_error_local('calc_heatcond_arrays','NaNs in thdiff')
          endif
        endif
        if ((hcond0/=0..or.lread_hcond.or.lhcond_global).and.lwrite_prof .and. ip<=9) then
          call output_pencil('chi.dat',chix,1)
          call output_pencil('hcond.dat',hcond,1)
          call output_pencil('glhc.dat',glhc,3)
        endif

        if (headt .and. lfirst .and. ip == 13) call output_pencil('heatcond.dat',thdiff,1)
!
      endif

    endsubroutine calc_heatcond_arrays
!***********************************************************************
    subroutine calc_heatcond(f,df,p)
!
!  In this routine general heat conduction profiles are being provided
!  and applied to the entropy equation.
!
!  17-sep-01/axel: coded
!  14-jul-05/axel: corrected expression for chi_t diffusion.
!  30-mar-06/ngrs: simplified calculations using p%glnTT and p%del2lnTT
!  14-sep-25/TP:   separated calculation of thdiff and diffus_chi from update of df
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
!
      intent(in) :: f,p
      intent(inout) :: df
      real, dimension (nx) :: thdiff

      call calc_heatcond_arrays(f,p,thdiff)
      if (hcond0/=0..or.lread_hcond.or.lhcond_global.or.chi_t/=0.) then
!
!  At the end of this routine, add all contribution to
!  thermal diffusion on the rhs of the entropy equation,
!  so Ds/Dt = ... + thdiff = ... + (...)/(rho*T)
!
        df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
        if (headtt) print*,'calc_heatcond: added thdiff'
!
      endif
!
    endsubroutine calc_heatcond
!***********************************************************************
    subroutine calc_heatcond_sfluct(df,p)
!
!  In this routine general heat conduction profiles are being provided.
!
!   9-jun-16/axel: adapted from calc_heatcond
!
      use Sub, only: dot
!
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real, dimension (nx) :: thdiff,g2,del2ss1
      integer :: j
!
      intent(in) :: p
      intent(inout) :: df
!
!  Entropy diffusion on fluctuations only
!
      if (headtt) print*,'calc_heatcond_sfluct: chi_t=',chi_t
!
!  "Turbulent" entropy diffusion (operates on entropy fluctuations only).
!
      if (chi_t/=0.) then
        if (headtt) print*,'calc_heatcond_sfluct: "turbulent" entropy diffusion: chi_t=',chi_t
!
!  ... + div(rho*T*chi*grads) = ... + chi*[del2s + (glnrho+glnTT+glnchi).grads]
!  If lcalc_ssmean=T or lcalc_ssmeanxy=T, mean stratification is subtracted.
!
        if (lcalc_ssmean .or. lcalc_ssmeanxy) then
          if (lcalc_ssmean) then
            do j=1,3; gss1(:,j)=p%gss(:,j)-gssmz(n,j); enddo
            del2ss1=p%del2ss-del2ssmz(n)
          else if (lcalc_ssmeanxy) then
            do j=1,3; gss1(:,j)=p%gss(:,j)-gssmx(:,j); enddo
            del2ss1=p%del2ss-del2ssmx
          endif
          call dot(p%glnrho+p%glnTT,gss1,g2)
          thdiff=chi_t*(del2ss1+g2)
        endif
      endif
!
!  At the end of this routine, add all contribution to
!  thermal diffusion on the rhs of the entropy equation,
!  so Ds/Dt = ... + thdiff = ... + (...)/(rho*T)
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
!
      if (headtt) print*,'calc_heatcond_sfluct: added thdiff'
!
!  Check maximum diffusion from thermal diffusion.
!
      if (lupdate_courant_dt) diffus_chi=diffus_chi+chi_t*dxyz_2
!
    endsubroutine calc_heatcond_sfluct
!***********************************************************************
    subroutine get_chit_prof_fluct(gradchit_prof_fluct)

      real, dimension(nx,3) :: gradchit_prof_fluct

      if (lcalc_ssmean .or. lcalc_ssmeanxy .or. lss_running_aver) then
        if ((lgravr.or.lgravx.or.lgravz).and..not.(lsphere_in_a_box.or.lchi_t1_noprof)) then
          call get_prof_pencil(chit_prof_fluct,gradchit_prof_fluct,.false., &  ! no 2D/3D profiles of chit_fluct implemented
                               stored_prof=chit_prof_fluct_stored,stored_dprof=dchit_prof_fluct_stored)
        else
          chit_prof_fluct=chi_t1; gradchit_prof_fluct=0.
        endif
      endif
!
    endsubroutine get_chit_prof_fluct
!***********************************************************************
    subroutine calc_heatcond_chit(f,df,p)
!
!  Subgrid-scale ("turbulent") diffusion of entropy.
!
!  Three variants: 1) chi_t acts on total ss
!                  2)  -----||----- suitably averaged ss
!                  3)  -----||----- fluctuations of ss
!  All variants are standalone but 2) and 3) can also occur simultaneously
!  with different profiles and/or magnitudes for chi_t[0,1].
!
!   21-apr-17/pete: adapted from calc_heatcond_sfluct
!
      use Sub, only: dot, grad, del2
      use Deriv, only: der6
      use Diagnostics
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real, dimension (nx) :: thdiff, thdiff1, g2, del2ss0, del2ss1
      real, dimension (nx,3) :: gradchit_prof, gradchit_prof_fluct
      integer :: j
!
      intent(in) :: f,p
      intent(inout) :: df
!
!  General turbulent entropy diffusion
!
      if (headtt) then
        print*,'calc_heatcond_chit: chi_t0=',chi_t0
        print*,'calc_heatcond_chit: chi_t1=',chi_t1
      endif

      thdiff=0.

      if (chi_t0/=0.) then
!
!  Compute profiles. Diffusion of total and mean use the same profile
!
        if (lchit_total .or. lchit_mean) &
          call get_prof_pencil(chit_prof,gradchit_prof,lsphere_in_a_box,1.,chit_prof1,chit_prof2,xbot,xtop,p,f, &
                               stored_prof=chit_prof_stored,stored_dprof=dchit_prof_stored)
!
!  chi_t acts on the total entropy
!
        if (lchit_total) then
          if (lchit_noT) then
            call dot(p%glnrho,p%gss,g2)
          else
            call dot(p%glnrho+p%glnTT,p%gss,g2)
          endif
          thdiff=thdiff+chi_t0*chit_prof*(p%del2ss+g2)
          call dot(gradchit_prof,p%gss,g2)
          thdiff=thdiff+chi_t0*g2
        endif
!
!  chi_t acts on averaged entropy, need to have either lcalc_ssmean=T
!  or lcalc_ssmeanxy=T
!
        if (lchit_mean .and. (lcalc_ssmean .or. lcalc_ssmeanxy)) then
          if (lcalc_ssmean) then
            do j=1,3; gss0(:,j)=gssmz(n,j); enddo
            del2ss0=del2ssmz(n)
          else if (lcalc_ssmeanxy) then
            do j=1,3; gss0(:,j)=gssmx(:,j); enddo
            del2ss0=del2ssmx
          endif
          if (lchit_noT) then
            call dot(p%glnrho,gss0,g2)
          else
            call dot(p%glnrho+p%glnTT,gss0,g2)
          endif
          thdiff=thdiff+chi_t0*chit_prof*(del2ss0+g2)
          call dot(gradchit_prof,gss0,g2)
          thdiff=thdiff+chi_t0*g2
        endif
      endif
!
!  chi_t acts on fluctuations of entropy, again need to have either
!  lcalc_ssmean=T or lcalc_ssmeanxy=T
!
      if (lchit_fluct.and.chi_t1/=0.) then
        call get_chit_prof_fluct(gradchit_prof_fluct)
        if (lcalc_ssmean .or. lcalc_ssmeanxy) then

          if (lcalc_ssmean) then
            do j=1,3; gss1(:,j)=p%gss(:,j)-gssmz(n,j); enddo
            del2ss1=p%del2ss-del2ssmz(n)
          else if (lcalc_ssmeanxy) then
            do j=1,3; gss1(:,j)=p%gss(:,j)-gssmx(:,j); enddo
            del2ss1=p%del2ss-del2ssmx
          endif
          if (lchit_noT) then
            call dot(p%glnrho,gss1,g2)
          else
            call dot(p%glnrho+p%glnTT,gss1,g2)
          endif

          if ((lgravr.or.lgravx.or.lgravz).and..not.lsphere_in_a_box) then
            thdiff=thdiff+chit_prof_fluct*(del2ss1+g2)
            call dot(gradchit_prof_fluct,gss1,g2)
            thdiff=thdiff+g2
          endif
!
        endif
!
!  chi_t1 acting on deviations from a running 3D mean of entropy
!
        if (lss_running_aver) then
!
!  Apply hyperdiffusion every it_rmv to the running average of ss to avoid
!  accumulating wiggles (experimental!)
!
          if (lrmv) then
            do j=1,3
              call der6(f,iss_run_aver,g2,j,IGNOREDX=.true.)
              thdiff1 = chi_hyper3_mesh*pi5_1/60.*g2*dline_1(:,j)
            enddo
            df(l1:l2,m,n,iss_run_aver) = df(l1:l2,m,n,iss_run_aver) + thdiff1
          endif
!
!  Get profile of chit_fluct
!
          call get_prof_pencil(chit_prof_fluct,gradchit_prof_fluct,lsphere_in_a_box,chi_t1, &
                               chit_fluct_prof1,chit_fluct_prof2,xbot,xtop,p,f, &
                               stored_prof=chit_prof_fluct_stored,stored_dprof=dchit_prof_fluct_stored)
!
          call grad(f(:,:,:,iss_run_aver),gss1)
          do j=1,3
            gss0(:,j)=p%gss(:,j)-gss1(:,j)
          enddo
          call del2(f(:,:,:,iss_run_aver),del2ss1)
          del2ss0=p%del2ss-del2ss1
          if (lchit_noT) then
            call dot(p%glnrho,gss0,g2)
          else
            call dot(p%glnrho+p%glnTT,gss0,g2)
          endif
          thdiff=thdiff+chit_prof_fluct*(del2ss0+g2)
          call dot(gradchit_prof_fluct,gss0,g2)
          thdiff=thdiff+g2
        endif
!
      endif
!
!  At the end of this routine, add all contribution to
!  thermal diffusion on the rhs of the entropy equation,
!  so Ds/Dt = ... + thdiff = ... + (...)/(rho*T)
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + thdiff
!
      if (headtt) print*,'calc_heatcond_chit: added thdiff'
!
!  Check maximum diffusion from thermal diffusion.
!
      if (lupdate_courant_dt) then
        if (chi_t0/=0..and.(lchit_total .or. lchit_mean)) diffus_chi=diffus_chi+chi_t0*chit_prof*dxyz_2
        if (lcalc_ssmean .or. lcalc_ssmeanxy .or. lss_running_aver) then
          if (chi_t1/=0..and.lchit_fluct) diffus_chi=diffus_chi+chit_prof_fluct*dxyz_2
        endif
      endif
!
    endsubroutine calc_heatcond_chit
!***********************************************************************
    subroutine calc_heat_cool(df,p,Hmax)
!
!  Add combined heating and cooling to entropy equation.
!
!  02-jul-02/wolf: coded
!
      use Diagnostics, only: sum_mn_name, xysum_mn_name_z
      use EquationOfState, only: get_gamma_etc
!
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real, dimension (nx) :: Hmax, tmp
!
      real, dimension (nx) :: heat, TT_drive, prof
      real :: profile_buffer
      real :: xi,Rgas
      real :: gamma,gamma_m1,gamma1,cp,cp1
!
      intent(in) :: p
      intent(inout) :: Hmax,df
!
!  Vertical gravity determines some heat/cool models.
!
      if (headtt) print*, 'calc_heat_cool: lgravz, lgravr, lgravx, lspherical_coords=', &
                          lgravz, lgravr, lgravx, lspherical_coords
!
!  Initialize heating/cooling term.
!
      heat=0.0
!
!  General spatially distributed cooling profiles (independent of gravity).
!
      if (lcooling_general) call get_cool_general(heat,p)
!
!  Vertical gravity case: Heat at bottom, cool top layers
!
      if (lgravz .and. (.not.lcooling_general) .and. &
          ( (luminosity/=0.) .or. (cool/=0.) .or. lheat_cool_gravz ) ) &
          call get_heat_cool_gravz(heat,p)
!
!  Spherical gravity case: heat at centre, cool outer layers.
!
      if (lgravr .and. (.not.lspherical_coords) .and. &
           !several possible heating/cooling sources used
           (luminosity/=0. .or. cool/=0. .or. cool_int/=0. .or. cool_ext/=0. &
                           .or. heat_int/=0.) ) &
           call get_heat_cool_gravr(heat,p)
!
!  (also see the comments inside the above subroutine to apply it to
!  spherical coordinates.)
!
!  Spherical gravity in spherical coordinate case:
!  heat at centre, cool outer layers.
!
      if (lgravx .and. lspherical_coords .and. (.not.lcooling_general) .and. &
          (luminosity/=0. .or. cool/=0.)) &
        call get_heat_cool_gravx_spherical(heat,p)
!
!  In Cartesian coordinates, but with the gravity in the
!  x-direction the same module may be used.
!
      if (lconvection_gravx) call get_heat_cool_gravx_cartesian(heat,p)
!
!  Add heating with Gaussian (in z) profile.
!
      if (heat_gaussianz/=0.0) &
        heat=heat+heat_gaussianz*exp(-.5*z(n)**2/heat_gaussianz_sigma**2)/(sqrt(2*pi)*heat_gaussianz_sigma)
!
!  Add heating in a Gaussian (spherical) blob.
!
      if (heat_gaussianblob/=0.0) then
        tmp =  (x(l1:l2)-heat_gaussianblob_r0(1))**2 + (y(m)-heat_gaussianblob_r0(2))**2 &
             + (z(n)-heat_gaussianblob_r0(3))**2
        heat=heat+heat_gaussianblob*exp(-.5*tmp/heat_gaussianblob_sigma**2)/ &
             (sqrt(2*pi)*heat_gaussianblob_sigma)**3
      endif
!
!  Add spatially uniform heating.
!
      if (heat_uniform/=0.0) then
        if (zheat_uniform_range/=0.) then
          if (abs(z(n)) <= zheat_uniform_range) heat=heat+heat_uniform
        else
          heat=heat+heat_uniform
        endif
      endif
!
!  Add spatially uniform cooling in Ds/Dt equation.
!
      if (cool_uniform/=0.0) heat=heat-cool_uniform*p%rho*p%cp*p%TT
      if (cool_newton/=0.0) then
        if (lchromospheric_cooling) then
!
          call get_gamma_etc(gamma,cp=cp); gamma1=1./gamma; gamma_m1=gamma-1.; cp1=1./cp
!
          Rgas=(1.0-gamma1)/cp1
          xi=(z(n)-z_cor)/(xyz1(3)-z_cor)
          profile_buffer=xi**2*(3-2*xi)
          TT_drive=(cs0**2*(exp(p%cv1*p%initss + gamma_m1*(p%initlnrho-lnrho0))))/(gamma*Rgas)
          if (z(n).gt.-1.0) heat=heat-cool_newton*p%cp*p%rho*profile_buffer*(p%TT-TT_drive)
             !MR: condition too specific!
        else
          heat=heat-cool_newton*p%TT**4
        endif
      endif
!
!  Add cooling with constant time-scale to TTref_cool.
!
      if (tau_cool/=0.0) then
        if (.not.ltau_cool_variable) then
          if (lphotoelectric_heating) then
            TT_drive=TTref_cool*p%rhop
          else
            TT_drive=TTref_cool
          endif
          if (TT_floor /= impossible) call apply_floor(TT_drive)
          heat=heat-p%rho*p%cv*(p%TT-TT_drive)/tau_cool
        else
          call calc_heat_cool_variable(heat,p)
        endif
      endif
!
      if (lphotoelectric_heating_radius) then
        if (lcylindrical_coords .and. nzgrid==1) heat=heat+peh_factor*p%peh*dx_1(l1:l2)*dy_1(m)/p%r_mn
      endif
!
!  Cooling/heating with respect to cs2mz(n)-cs2cool.
!  There is also the possibility to do cooling with respect to
!  the horizontal mean of cs2, cs2mz(n), but that has led to
!  secular instabilities for reasons that are not yet well understood.
!  A test directory is in axel/forced/BruntVaisala/tst.
!
      if (tau_cool2/=0.0) then
        if (lcalc_cs2mz_mean) then
          heat=heat-p%rho*(cs2mz(n)-cs2cool)/tau_cool2
          if (ip<12) then
            if (m==m1.and.n==50) print*,n,cs2mz(n),p%cs2(1),cs2cool
          endif
        else
          heat=heat-p%rho*(p%cs2-cs2cool)/tau_cool2
        endif
      endif
!
!  Cooling/heating with respect to pp-pp_cool
!
      if (tau_cool_pp/=0.0) &
           heat=heat-(p%pp-pp_cool)/(gamma_m1*tau_cool_pp)
!
!  Add "coronal" heating (to simulate a hot corona).
!  AB: I guess this should be disabled soon, in favor of using
!      lcooling_general=T, cooling_profile='cubic_step', cooltype='corona'
!
      if (tau_cor>0) call get_heat_cool_corona(heat,p)
!
!  Add heating and cooling to a reference temperature in a buffer
!  zone at the z boundaries. Only regions in |z| > zheat_buffer are affected.
!  Inverse width of the transition is given by dheat_buffer1.
!
      if (tauheat_buffer/=0.) then
        profile_buffer=0.5*(1.+tanh(dheat_buffer1*(z(n)-zheat_buffer)))
        heat=heat+profile_buffer*p%ss*(TTheat_buffer-1/p%TT1)/(p%rho1*tauheat_buffer)
      endif
!
      if (limpose_heat_ceiling) where(heat>heat_ceiling) heat=heat_ceiling
!
!  Add heating/cooling to entropy equation.
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + p%TT1*p%rho1*heat
      if (ldt) then
        if (lfirst) Hmax=Hmax+heat*p%rho1
      else
        if (ldiagnos) Hmax=Hmax+heat*p%rho1
      endif
!
!  Volume heating/cooling term on the mean entropy with respect to ss_const.
!  Allow for local heating/cooling w.r.t. ss when lcalc_ss_volaverage=F
!
      if (tau_cool_ss/=0.) then
        if (lcalc_ss_volaverage) then
          df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)-(ss_volaverage(1)-ss_const)/tau_cool_ss
        elseif (lcooling_ss_mz) then
          df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)-(p%ss-ss_mz(n))/tau_cool_ss
        else
          df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)-(p%ss-ss_const)/tau_cool_ss
        endif
      endif
!
!  Relax horizontally averaged entropy toward a cos(kz) profile
!
      if (tau_relax_ss/=0.) then
        prof=cos(kz_ss*z(n))
!
!AB: the following was checked in by myself on 2023-02-21 in r35030,
!    but I don't remember the purpose. Outcommented conflicting change now.
!
!       prof=exp(-.5*(x(l1:l2)/radius_ss_x(1))**2)
        if (lcalc_ssmean) then
          df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)-(ssmz(n)-ss_const-ampl_imp_ss*prof)/tau_relax_ss
        else
          df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)-(p%ss-ss_const-ampl_imp_ss*prof)/tau_relax_ss
        endif
      endif
!
!  Heating/cooling related diagnostics.
!
      if (ldiagnos) call sum_mn_name(heat,idiag_heatm)
!
!  Write divergence of cooling flux.
!
      if (l1davgfirst) call xysum_mn_name_z(heat,idiag_heatmz)
!
    endsubroutine calc_heat_cool
!***********************************************************************
    subroutine apply_floor(a)
!
      real, dimension(nx), intent(inout) :: a
!
      where(a < TT_floor) a=TT_floor
!
    endsubroutine apply_floor
!***********************************************************************
    subroutine calc_heat_cool_variable(heat,p)
!
! Thermal relaxation for radially stratified global Keplerian disks
!
      use Sub, only: quintic_step
!
      real, dimension(nx), intent(inout) :: heat
      real, dimension (nx) :: rr1,TT_drive, OO, pborder
      type (pencil_case), intent(in) :: p
!
      rr1=p%rcyl_mn1
      !period=2*pi/omega
      !period_inv=.5*pi_1*rr1**1.5
      OO=rr1**1.5
!
      if (lphotoelectric_heating) then
        TT_drive=TTref_cool*rr1**TT_powerlaw*p%rhop*rho01
      else
        TT_drive=TTref_cool*rr1**TT_powerlaw
      endif
!
      if (TT_floor /= impossible) call apply_floor(TT_drive)
!
!  Apply tapering function. The idea is to smooth it to zero near the
!  boundaries. Useful in connection with border profiles when the initial
!  condition is not the same as the power law.
!
      if (lborder_heat_variable) then
        pborder=quintic_step(x(l1:l2),r_int,widthss_int,SHIFT= 1.) - &
                quintic_step(x(l1:l2),r_ext,widthss_ext,SHIFT=-1.)
      else
        pborder=1.
      endif
!
!  tau_cool = tau_cool_0 * Omega0/Omega
!  tau_cool1 = 1/tau_cool_0 * Omega/Omega0
!
      heat=heat-p%rho*p%cv*(p%TT-TT_drive)*tau1_cool*OO*pborder
!
    endsubroutine calc_heat_cool_variable
!***********************************************************************
    subroutine get_cool_general(heat,p)
!
!  Subroutine to do volume heating and cooling in a layer independent of
!  gravity.
!
!  17-may-10/dhruba: coded
!  16-nov-13/nishant: two-layer (jumps) at arb heights and arb temperatures
!  31-dec-14/axel: added cubic_step (as in corona of temperature_ionization)
!  23-mar-23/nishant: added square-well to model hot corona above accretion
!
      use Sub, only: erfunc, cubic_step
!
      real, dimension (nx), intent(inout) :: heat
      type (pencil_case),   intent(in) :: p
!
      real, dimension (nx) :: prof,prof2
      real :: ztop, zbot
!
!  Calculate profile.
!
      select case (cooling_profile)
      case ('gaussian-z')
        prof=exp(-0.5*((zcool-z(n))/wcool)**2)
!
!  Cooling with a profile linear in z (unstable).
!
      case ('lin-z')
        prof=z(n)/wcool
!
!  Sinusoidal cooling profile (periodic).
!
      case ('sin-z')
        prof=sin(z(n)/wcool)
!
!  Error function cooling profile.
!
      case ('surface_z')
        prof=.5*(1.+erfunc((z(n)-zcool)/wcool))
!
!  Error function cooling profile in x direction
!
      case ('surface_x')
        prof=.5*(1.+erfunc((x(l1:l2)-rcool)/wcool))
!
!  Error function cooling profile (two-layer).
!
      case ('two-layer')
        prof =.5*(1.+erfunc((z(n)-zcool )/wcool ))
        prof2=.5*(1.+erfunc((z(n)-zcool2)/wcool2))
!
! useful for accretion disc with hot corona; symmetric about z=0
!
      case ('square-well')
        prof=1.+.5*(erfunc((z(n)-zcool)/wcool)- &
                    erfunc((z(n)+zcool)/wcool))
!
!  add "coronal" heating (to simulate a hot corona; see temperature_ionization)
!
      case ('cubic_step')
        ztop=xyz0(3)+Lxyz(3)
        prof = cubic_step(z(n),(ztop+z_cor)/2,(ztop-z_cor)/2)
!
!  Similar to cubic_step, but with the same type of step at negative z.
!  This is useful for accretion discs.
!
      case ('cubic_step_topbot')
        zbot=xyz0(3)
        ztop=xyz0(3)+Lxyz(3)
        prof = cubic_step(z(n),(ztop+z_cor)/2,(ztop-z_cor)/2) &
              +cubic_step(z(n),(zbot-z_cor)/2,(zbot+z_cor)/2)
!
!  Error function cooling profile with respect to pressure.
!
      case ('surface_pp')
        prof=.5*(1.-erfunc((p%pp-ppcool)/wcool))
!
!  Read z-dependent profile from cooling_profile.dat
!
      case ('from_file_z')
        prof = cool_prof_z_from_file(n-nghost)
!
      endselect
!
!  Note: the cooltype 'Temp' used below was introduced by Axel for the
!  aerosol runs. Although this 'Temp' does not match with the cooltype
!  'Temp' used in other parts of this subroutine. I have introduced
!  'Temp2' which is the same as the 'Temp' elsewhere. Later runs
!  will clarify this. - Dhruba
!  AB: not sure; in general we need to multiply with cv, as in 'corona'
!
      select case (cooltype)
      case('constant','plain')
        heat=heat-cool*prof
      case('Lambda-constant')
        heat=heat-Lambda_const*p%rho**2
      case('corona')
        heat=heat-cool*prof*p%cv*p%rho*(p%TT-TT_cor)
      case ('Temp')
        if (headtt) print*, 'get_cool_general: cs20,cs2cool=', cs20, cs2cool
        heat=heat-cool*(p%cs2-(cs20-prof*cs2cool))/cs2cool
      case('Temp2')
        heat=heat-cool*prof*(p%cs2-cs2cool)/cs2cool
      case('rho_cs2', 'square-well')
        heat=heat-cool*prof*p%rho*(p%cs2-cs2cool)
      case ('two-layer')
        heat = heat - cool*prof*p%rho*(p%cs2-cs2cool) - cool2*prof2*p%rho*(p%cs2-cs2cool2)
      case('two-layer-mean')
        if (.not.lcalc_cs2mz_mean) call fatal_error('get_cool_general', &
          'cooltype=two-layer-mean requires lcalc_cs2mz_mean=T')
        heat = heat - cool*prof*p%rho*(cs2mz(n)-cs2cool) - cool2*prof2*p%rho*(cs2mz(n)-cs2cool2)
      case default
        call fatal_error('get_cool_general','no such cooltype: '//trim(cooltype))
      endselect
!
    endsubroutine get_cool_general
!***********************************************************************
    subroutine get_heat_cool_gravz(heat,p)
!
!  Subroutine to calculate the heat/cool term for gravity along the z direction.
!
!  17-jul-07/axel: coded
!
      use Diagnostics, only: sum_mn_name, xysum_mn_name_z
      use Gravity, only: z2
      use Sub, only: step, cubic_step
!
      type (pencil_case) :: p
      real, dimension (nx) :: heat
      real :: ztop
      intent(in) :: p
!
!  Define top and bottom positions of the box.
!
      ztop=xyz1(3)
!
!  Add heat near bottom (we start by default from heat=0.0)
!
      if (luminosity/=0.) then
        heat = profz_heat(n-nghost)
!
!  Smoothly switch on heating if required.
!
        if ((ttransient>0) .and. (t<ttransient)) heat = real(heat * t*(2*ttransient-t)/ttransient**2)
      endif
!
!  Allow for different cooling profile functions.
!  The gaussian default is rather broad and disturbs the entire interior.
!
      if (headtt) print*, 'cooling_profile,z2,wcool,cs2cool=',cooling_profile, z2, wcool, cs2cool
      select case (cooling_profile) !MR: move to initialize
      case ('gaussian')
      case ('step')
      case ('step2')
      case ('cubic_step')
      case ('surfcool')
        heat = heat - profz_cool(n-nghost)
      case ('volheat_surfcool')
        heat = heat + profz_cool(n-nghost) + profz1_cool(n-nghost)
!
!  Cooling with a profile linear in z (unstable).
!
      case ('lin-z')
      endselect
!
      if (lcalc_cs2mz_mean .and..not. lheat_cool_gravz) then
        heat = heat - profz_cool(n-nghost)*(cs2mz(n)-cs2cool)/cs2cool
      else
!
        if (lcooling_patches) then
          heat = heat - cool*amp_patch*p%cool_prof*(p%cs2-cs2cool*(1.0-coolfac))/(cs2cool*(1.0-coolfac))
        endif
!AB: the following seems incompatible with what has now been prepared above.
!    But it breaks the auto-test (samples/conv-slab-noequi), so I enabled it
!    with lcooling_to_cs2cool=.true. by default.
!
        if (lcooling_to_cs2cool) heat = heat - profz_cool(n-nghost)*(p%cs2-cs2cool)/cs2cool
!
      endif
!
!  Write divergence of cooling flux.
!
      if (l1davgfirst) call xysum_mn_name_z(heat,idiag_dcoolz)
!
    endsubroutine get_heat_cool_gravz
!***********************************************************************
    subroutine get_heat_cool_gravr(heat,p)
!
!  Subroutine to calculate the heat/cool term for radial gravity
!  in cartesian and cylindrical coordinate, used in 'star-in-box' type of
!  simulations (including the sample run of geodynamo).
!  Normalised Gaussian central heating profile so volume integral = 1
!
!  13-sep-07/boris: coded
!
      use Debug_IO, only: output_pencil
      use Sub, only: step
      use Diagnostics, only: phisum_mn_name_rz
!
      type (pencil_case) :: p
      real, dimension (nx) :: heat, prof, theta_profile, div_cool, cs2_prof
!      real :: zbot,ztop
      intent(in) :: p
!
      if (luminosity /= 0. .or. heat_int /=0.) then
        select case (heattype)
        case ('gaussian', 'Gaussian') ! heating with a spatially fixed Gaussian profile
          if (nzgrid == 1) then
            prof = exp(-0.5*(p%r_mn/wheat)**2) * (2*pi*wheat**2)**(-1.)  ! 2-D heating profile
          else
            prof = exp(-0.5*(p%r_mn/wheat)**2) * (2*pi*wheat**2)**(-1.5) ! 3-D one
          endif
          heat = luminosity*prof
        case ('global-heat') ! 3D heating profile from auxilliary array
          if (.not. lcool_prof_as_var) call fatal_error('get_heat_cool_gravr', &
            "Need to have lcool_prof_as_var=T or lcool_prof_as_global=T to use heattype='global-heat'")
          prof = p%cool_prof
          heat = luminosity*prof
        case ('cs2-rho') ! heating depending on ambient density and temperature
          prof = (p%rho/rho0)**nheat_rho*(p%cs2/cs20)**nheat_TT
          heat = luminosity*prof
        case ('imposed-cs2-core') ! relax toward a fixed profile in the core below rheat
          cs2_prof = &
              coef_cs2(1)           + coef_cs2(2)*p%r_mn**2 + coef_cs2(3)*p%r_mn**4 + &
              coef_cs2(4)*p%r_mn**6 + coef_cs2(5)*p%r_mn**8 + coef_cs2(6)*p%r_mn**10+ &
              coef_cs2(7)*p%r_mn**12+ coef_cs2(8)*p%r_mn**14+ coef_cs2(9)*p%r_mn**16
          prof = 1. - step(p%r_mn,rheat,wcool) ! inner heating/cooling step
          heat =  heat        - heat_int*prof*(p%cs2-cs2_prof)/cs2_prof/p%rho1
          div_cool = div_cool - heat_int*prof*(p%cs2-cs2_prof)/cs2_prof/p%rho1
        case default
          call fatal_error('get_heat_cool_gravr','no such heattype: '//trim(heattype))
        endselect
      endif
!
      if (headt .and. lfirst .and. ip<=9) call output_pencil('heat.dat',heat,1)
!
!  Surface cooling: entropy or temperature
!  Cooling profile; maximum = 1
!
!       prof = 0.5*(1+tanh((r_mn-1.)/wcool))
!
      if (cooltype /= 'shell') then
        if (lcylindrical_coords) then
          prof = step(p%rcyl_mn,rcool,wcool)
        else
          prof = step(p%r_mn,rcool,wcool)
        endif
      endif
!
!  Pick type of cooling.
!
      select case (cooltype)
      case ('cs2', 'Temp')    ! cooling to reference temperature cs2cool
        div_cool = - cool*prof*(p%cs2-cs2cool)/cs2cool
        heat = heat + div_cool
      case ('cs2-rho', 'Temp-rho') ! cool to reference temperature cs2cool
        ! in a more time-step neutral manner
        div_cool = - cool*prof*(p%cs2-cs2cool)/cs2cool/p%rho1
        heat = heat + div_cool
      case ('entropy')        ! cooling to reference entropy (currently =0)
        div_cool =  - cool*prof*(p%ss-0.)
        heat = heat + div_cool
      case ('pressure')       ! cooling when pressure drops below a reference value
        prof= 0.5*(1.-tanh((p%pp-ppcool)/wpres))
        div_cool = - cool*prof*(p%cs2-cs2cool)/cs2cool/p%rho1
        heat = heat + div_cool
      case ('shell')          !  heating/cooling at shell boundaries
!
!  Possibility of a latitudinal heating profile.
!  T=T0-(2/3)*delT*P2(costheta), for testing Taylor-Proudman theorem
!  Note that P2(x)=(1/2)*(3*x^2-1).
!
        if (deltaT_poleq/=0.) then
          if (headtt) then
            print*,'calc_heat_cool: deltaT_poleq=',deltaT_poleq
            print*,'p%rcyl_mn=',p%rcyl_mn
            print*,'p%z_mn=',p%z_mn
          endif
          theta_profile=(onethird-(p%rcyl_mn/p%z_mn)**2)*deltaT_poleq
          prof = step(p%r_mn,r_ext,wcool)      ! outer heating/cooling step
          div_cool = - cool_ext*prof*(p%cs2-cs2_ext)/cs2_ext*theta_profile
          heat = heat + div_cool
          prof = 1. - step(p%r_mn,r_int,wcool) ! inner heating/cooling step
          heat = heat         - cool_int*prof*(p%cs2-cs2_int)/cs2_int*theta_profile
          div_cool = div_cool - cool_int*prof*(p%cs2-cs2_int)/cs2_int*theta_profile
        else
          prof = step(p%r_mn,r_ext,wcool)      ! outer heating/cooling step
          div_cool = - cool_ext*prof*(p%cs2-cs2_ext)/cs2_ext
          heat = heat + div_cool
          prof = 1. - step(p%r_mn,r_int,wcool) ! inner heating/cooling step
          heat = heat         - cool_int*prof*(p%cs2-cs2_int)/cs2_int
          div_cool = div_cool - cool_int*prof*(p%cs2-cs2_int)/cs2_int
        endif
!
      case default
        call fatal_error('get_heat_cool_gravr','no such cooltype: '//trim(cooltype))
      endselect
!
      if (l2davgfirst) then
        call phisum_mn_name_rz(heat,idiag_dcoolmphi)
        call phisum_mn_name_rz(div_cool,idiag_divcoolmphi)
        call phisum_mn_name_rz(heat,idiag_divheatmphi)
      endif
!
    endsubroutine get_heat_cool_gravr
!***********************************************************************
    subroutine get_heat_cool_gravx_spherical(heat,p)
!
!  Subroutine to calculate the heat/cool term in spherical coordinates
!  with gravity along x direction. At present (May 2010) this is the
!  recommended routine to use heating and cooling in spherical coordinates.
!  This is the one being used in the solar convection runs with a cooling
!  layer.
!
!   1-sep-08/dhruba: coded
!
      use Diagnostics, only: zsum_mn_name_xy, yzsum_mn_name_x
      use Debug_IO, only: output_pencil
      use Sub, only: step
!
      type (pencil_case) :: p
!
      real, dimension (nx) :: heat,cs2_tmp,fac_tmp
!
      intent(in) :: p
!
      heat = profr_heat
      if (headt .and. lfirst .and. ip<=9) call output_pencil('heat.dat',heat,1)
!
!  Surface cooling: entropy or temperature
!  Cooling profile; maximum = 1
!
!  Pick type of cooling.
!
      select case (cooltype)
!
!  Heating/cooling at shell boundaries.
!
      case ('shell')
        heat = heat - profr_cool*(p%cs2-cs2cool)/cs2cool
!
!  Heating/cooling with two cooling layers on top of each other
!
      case ('shell2')
        heat = heat - profr_cool*(p%cs2-cs2cool)/cs2cool-cool2*profr2_cool*(p%cs2-cs2cool2)/cs2cool2
!
!  Similar to shell2, it cools/heats to defined profile
!
      case ('shell3')
        heat = heat - profr_cool*(p%cs2-profr2_cool)/profr2_cool
!
!  Cool the mean temperature toward a specified profile stored in a file
!
      case ('shell_mean_yz')
        if (lcalc_cs2mean) then
          heat = heat - profr_cool*(cs2mx-cs2cool_x)
        else
          heat = heat - profr_cool*(p%cs2-cs2cool_x)
        endif
!
!  Cool (and not heat) toward a specified profile stored in a file
!
      case ('shell_mean_yz2')
        cs2_tmp=p%cs2-cs2cool_x
        where (cs2_tmp < 0.) cs2_tmp=0.
        heat = heat - profr_cool*(p%cs2-cs2cool_x)
!
!  Cool only downflows toward a specified profile stored in a file
!
      case ('shell_mean_downflow')
        cs2_tmp=p%cs2-cs2cool_x
        where (p%uu(:,1) > 0.)
          fac_tmp=0.
        elsewhere
          fac_tmp=1.
        endwhere
        heat = heat - profr_cool*fac_tmp*(p%cs2-downflow_cs2cool_fac*cs2cool_x)
!
!  Latitude dependent heating/cooling: imposes a latitudinal variation
!  of temperature proportional to cos(theta) at each depth. deltaT gives
!  the amplitude of the variation between theta_0 and the equator.
!
      case ('latheat')
        heat = heat - profr_cool*(cs2mxy(:,m)-profr1_cool*cs2mx)
!
!  Latitude dependent heating/cooling (see above) plus additional cooling
!  layer on top.
!
      case ('shell+latheat')
        heat = heat - profr_cool*(cs2mxy(:,m)-profr1_cool*cs2mx)
        heat = heat - cool*profr2_cool*(p%cs2-cs2cool)/cs2cool
!
!  Enforce latitudinal gradient of entropy plus additional cooling
!  layer on top.
!
      case ('shell+latss')
        heat = heat - profr_cool*(ssmxy(:,m)-profr1_cool*ssmx(l1+nghost:l2+nghost))
        heat = heat - cool*profr2_cool*(p%cs2-cs2cool)/cs2cool
      endselect
!
!  Write divergence of cooling flux.
!
      if (l1davgfirst) call yzsum_mn_name_x(heat,idiag_dcoolx)
      if (l2davgfirst) call zsum_mn_name_xy(heat,idiag_dcoolxy)
!
    endsubroutine get_heat_cool_gravx_spherical
!***********************************************************************
    subroutine get_heat_cool_gravx_cartesian(heat,p)
!
!  Subroutine to calculate the heat/cool term in cartesian coordinates
!  with gravity along x direction.
!
!  This is equivalent to the previous routine.
!
!   4-aug-10/gustavo: coded
!
      use Debug_IO, only: output_pencil
      use Sub, only: step
!
      type (pencil_case), intent(in) :: p
      real, dimension (nx) :: heat
!
      real, dimension (nx) :: prof

      heat = profx_heat
      if (headt .and. lfirst .and. ip<=9) call output_pencil('heat.dat',heat,1)
!
!  Surface cooling: entropy or temperature
!  Cooling profile; maximum = 1
!
!  Pick type of cooling.
!
      select case (cooltype)
!
!  Heating/cooling at shell boundaries.
!
      case ('top_layer')
        prof = step(x(l1:l2),rcool,wcool)
        heat = heat - cool*prof*(p%cs2-cs2cool)/cs2cool
      case default
        call fatal_error('calc_heat_cool_gravx_cartesian','no such cooltype: '//trim(cooltype))
      endselect
!
    endsubroutine get_heat_cool_gravx_cartesian
!***********************************************************************
    subroutine get_heat_cool_corona(heat,p)
!
!  Subroutine to calculate the heat/cool term for hot corona
!  Assume a linearly increasing reference profile.
!  This 1/rho1 business is clumsy, but so would be obvious alternatives...
!
!  17-may-10/dhruba: coded
!
      use EquationOfState, only: get_gamma_etc
!
      type (pencil_case) :: p
      real, dimension (nx) :: heat
      real :: ztop,xi,profile_cor
      real :: gamma,gamma_m1
!
      intent(in) :: p
!
      ztop=xyz0(3)+Lxyz(3)
      if (z(n)>=z_cor) then
        xi=(z(n)-z_cor)/(ztop-z_cor)
        profile_cor=xi**2*(3-2*xi)
        if (lcalc_cs2mz_mean) then
          call get_gamma_etc(gamma); gamma_m1=gamma-1.
          heat=heat+profile_cor*(TT_cor-cs2mz(n)/gamma_m1*p%cp1)/(p%rho1*tau_cor*p%cp1)
        else
          heat=heat+profile_cor*(TT_cor-1/p%TT1)/(p%rho1*tau_cor*p%cp1)
        endif
      endif
!
    endsubroutine get_heat_cool_corona
!***********************************************************************
    subroutine calc_heat_cool_RTV(df,p)
!
!  calculate cool term:  C = ne*ni*Q(T)
!  with ne*ni = 1.2*np^2 = 1.2*rho^2/(1.4*mp)^2
!  Q(T) = H*T^B is piecewice poly
!  [Q] = [v]^3 [rho] [l]^5
!
!  15-dec-04/bing: coded
!
      use Debug_IO, only: output_pencil
      use EquationOfState, only: get_gamma_etc
!
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
!
      real, dimension (nx) :: lnQ,rtv_cool,lnTT_SI,lnneni,delta_lnTT,tmp
      integer :: i,imax
      real :: unit_lnQ
      real :: gamma,gamma1
!
!  Parameters for subroutine cool_RTV in SI units (from Cook et al. 1989).
!
      real(KIND=rkind8), parameter, dimension (10) :: &
          intlnT_1 =(/4.605, 8.959, 9.906, 10.534, 11.283, 12.434, 13.286, 14.541, 17.51, 20.723 /)
      real(KIND=rkind8), parameter, dimension (9) :: &
          lnH_1 = (/ -542.398,  -228.833, -80.245, -101.314, -78.748, -53.88, -80.452, -70.758, -91.182/), &
       B_1   = (/     50.,      15.,      0.,      2.0,      0.,    -2.,      0., -twothird,    0.5 /)
!
!  A second set of parameters for cool_RTV (from interstellar.f90).
!
      real(KIND=rkind8), parameter, dimension(7) :: &
          intlnT_2 = (/ 5.704,7.601 , 8.987 , 11.513 , 17.504 , 20.723, 24.0 /)
      real(KIND=rkind8), parameter, dimension(6) :: &
          lnH_2 = (/-102.811, -99.01, -111.296, -70.804, -90.934, -80.572 /)
      real(KIND=rkind8), parameter, dimension(6) :: &
          B_2   = (/    2.0,     1.5,   2.867,  -0.65,   0.5, 0.0 /)
!
      intent(in) :: p
      intent(inout) :: df
!
      call get_gamma_etc(gamma); gamma1=1./gamma
!
      if (pretend_lnTT) call not_implemented('calc_heat_cool_RTV','for pretend_lnTT = T')
!
!     All is in SI units and has to be rescaled to PENCIL units.
!
      unit_lnQ=3*log(real(unit_velocity))+5*log(real(unit_length))+log(real(unit_density))
      if (unit_system == 'cgs') unit_lnQ = unit_lnQ+log(1.e13)
!
      lnTT_SI = p%lnTT + log(real(unit_temperature))
!
!  Calculate ln(ne*ni) : ln(ne*ni) = ln( 1.2*rho^2/(1.4*mp)^2)
!
      lnneni = 2*p%lnrho + log(1.2) - 2*log(1.4*real(m_p))
!
!  First set of parameters.
!
      rtv_cool=0.
    select case (cool_type)
      case (1)
        imax = size(intlnT_1,1)
        lnQ(:)=0.0
        do i=1,imax-1
          where (( intlnT_1(i) <= lnTT_SI .or. i==1 ) .and. lnTT_SI < intlnT_1(i+1) )
            lnQ=real(lnQ + lnH_1(i) + B_1(i)*lnTT_SI)
          endwhere
        enddo
        where (lnTT_SI >= intlnT_1(imax) )
          lnQ = real(lnQ + lnH_1(imax-1) + B_1(imax-1)*intlnT_1(imax))
        endwhere
        if (Pres_cutoff/=impossible) then
          rtv_cool=exp(lnneni+lnQ-unit_lnQ-p%lnTT-p%lnrho)*exp(-p%rho*p%cs2*gamma1/Pres_cutoff)
        else
          rtv_cool=exp(lnneni+lnQ-unit_lnQ-p%lnTT-p%lnrho)
        endif
        tmp=maxval(rtv_cool*gamma)/(cdts)
      case (2)
!
!  Second set of parameters
!
        imax = size(intlnT_2,1)
        lnQ(:)=0.0
        do i=1,imax-1
          where (( intlnT_2(i) <= lnTT_SI .or. i==1 ) .and. lnTT_SI < intlnT_2(i+1) )
            lnQ=real(lnQ + lnH_2(i) + B_2(i)*lnTT_SI)
          endwhere
        enddo
        where (lnTT_SI >= intlnT_2(imax) )
          lnQ = real(lnQ + lnH_2(imax-1) + B_2(imax-1)*intlnT_2(imax))
        endwhere
        if (Pres_cutoff/=impossible) then
          rtv_cool=exp(lnneni+lnQ-unit_lnQ-p%lnTT-p%lnrho)*exp(-p%rho*p%cs2*gamma1/Pres_cutoff)
        else
          rtv_cool=exp(lnneni+lnQ-unit_lnQ-p%lnTT-p%lnrho)
        endif
        tmp=maxval(rtv_cool*gamma)/(cdts)
      case (3)
        rtv_cool=0.0
        if (z(n) > z_cor) then
          call get_lnQ(lnTT_SI, lnQ, delta_lnTT)
          rtv_cool = exp(lnQ-unit_lnQ+lnneni-p%lnTT-p%lnrho)
        endif
        tmp = max (rtv_cool/cdts, abs (rtv_cool/max (tini, delta_lnTT)))
      case default
        rtv_cool(:)=0.
        tmp=maxval(rtv_cool*gamma)/(cdts)
    end select
!
      rtv_cool=rtv_cool * cool_RTV  ! for adjusting by setting cool_RTV in run.in
!
!  Add to entropy equation.
!
      if (lfirst .and. ip == 13) call output_pencil('rtv.dat',rtv_cool*exp(p%lnrho+p%lnTT),1)
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss)-rtv_cool
!
      if (lupdate_courant_dt) dt1_max=max(dt1_max,tmp)
!
    endsubroutine calc_heat_cool_RTV
!***********************************************************************
    subroutine calc_tau_ss_exterior(df,p)
!
!  Entropy relaxation to zero on time scale tau_ss_exterior within
!  exterior region. For the time being this means z > zgrav.
!
!  29-jul-02/axel: coded
!
      use Gravity, only: zgrav
!
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real :: scl
!
      intent(in) :: p
      intent(inout) :: df
!
      if (headtt) print*,'calc_tau_ss_exterior: tau=',tau_ss_exterior
      if (z(n)>zgrav) then
        scl=1./tau_ss_exterior
        df(l1:l2,m,n,iss)=df(l1:l2,m,n,iss)-scl*p%ss
      endif
!
    endsubroutine calc_tau_ss_exterior
!***********************************************************************
    subroutine calc_heat_cool_prestellar(f,df,p)
!
!  Removes the heating caused by the work done to the system. Use for the
!  pre-stellar cloud simulations.
!
!  12-nov-10/mvaisala: adapted from calc_heat_cool
!  12-feb-15/MR: adapted for reference state.
!
      use EquationOfState, only: eoscalc
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case) :: p
!
      intent(in) :: p
      intent(inout) :: df
!
      real, dimension (nx) :: pp
!
!  Add heating/cooling to entropy equation.
!
      if (ldensity_nolog) then
        if (lreference_state) then
          call eoscalc(irho_ss,f(l1:l2,m,n,irho)+reference_state(:,iref_rho), &
                               f(l1:l2,m,n,iss)+reference_state(:,iref_s),pp=pp)
        else
          call eoscalc(irho_ss,f(l1:l2,m,n,irho),f(l1:l2,m,n,iss),pp=pp)
        endif
      else
        call eoscalc(ilnrho_ss,f(l1:l2,m,n,ilnrho),f(l1:l2,m,n,iss),pp=pp)
      endif
!
      df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + 0.5*pp*p%divu
!
!  0.5 Because according to the virial theorem a collapsing cloud loses approximately
!  half of its internal energy to radiation.
!
      !df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + p%pp*p%divu
!
    endsubroutine calc_heat_cool_prestellar
!***********************************************************************
    subroutine rprint_energy(lreset,lwrite)
!
!  Reads and registers print parameters relevant to entropy.
!
!   1-jun-02/axel: adapted from magnetic fields
!
      use Diagnostics, only: parse_name,set_type
      use FArrayManager, only: farray_index_append
!
      logical :: lreset,lwr
      logical, optional :: lwrite
!
      integer :: iname,inamez,inamey,inamex,inamexy,inamexz,irz,inamer
!
      lwr = .false.
      if (present(lwrite)) lwr=lwrite
!
!  Reset everything in case of reset.
!  (this needs to be consistent with what is defined above!)
!
      if (lreset) then
        idiag_dtc=0; idiag_ethm=0; idiag_ethdivum=0; idiag_pdivumz=0
        idiag_ssruzm=0; idiag_ssuzm=0; idiag_ssm=0; idiag_ss2m=0
        idiag_ssbycpm=0
        idiag_eem=0; idiag_ppm=0; idiag_ppmax=0; idiag_ppmin=0
        idiag_csm=0; idiag_cgam=0; idiag_pdivum=0; idiag_heatm=0
        idiag_ugradpm=0; idiag_ethtot=0; idiag_dtchi=0; idiag_ssmphi=0; idiag_ss2mphi=0
        idiag_fradbot=0; idiag_fradtop=0; idiag_TTtop=0
        idiag_yHmax=0; idiag_yHm=0; idiag_TTmax=0; idiag_TTmin=0; idiag_TTm=0
        idiag_ssmax=0; idiag_ssmin=0; idiag_gTmax=0; idiag_csmax=0
        idiag_gTrms=0; idiag_gsrms=0; idiag_gTxgsrms=0; idiag_gTxgsom=0
        idiag_fconvm=0; idiag_fconvz=0; idiag_dcoolz=0; idiag_heatmz=0; idiag_fradz=0
        idiag_Fenthz=0; idiag_Fenthupz=0; idiag_Fenthdownz=0
        idiag_fturbz=0; idiag_ppmx=0; idiag_ppmy=0; idiag_ppmz=0
        idiag_fturbtz=0; idiag_fturbmz=0; idiag_fturbfz=0
        idiag_ssmx=0; idiag_ss2mx=0; idiag_ssmy=0; idiag_ssmz=0; idiag_ss2mz=0
        idiag_ssupmz=0; idiag_ssdownmz=0; idiag_ss2upmz=0; idiag_ss2downmz=0
        idiag_ssf2mz=0; idiag_ssf2upmz=0; idiag_ssf2downmz=0
        idiag_ssmr=0; idiag_TTmr=0; idiag_TTmphi=0; idiag_ppmphi=0
        idiag_TTmx=0; idiag_TTmy=0; idiag_TTmz=0; idiag_TTmxy=0; idiag_TTmxz=0
        idiag_TTupmz=0; idiag_TTdownmz=0; idiag_uzTTupmz=0; idiag_uzTTdownmz=0
        idiag_uxTTmz=0; idiag_uyTTmz=0; idiag_uzTTmz=0; idiag_cs2mphi=0
        idiag_ugradpmz=0; idiag_gradpxmz=0; idiag_gradpymz=0; idiag_gradpzmz=0
        idiag_ssmxy=0; idiag_ssmxz=0; idiag_fradz_Kprof=0; idiag_uxTTmxy=0
        idiag_uyTTmxy=0; idiag_uzTTmxy=0; idiag_TT2mx=0; idiag_TT2mz=0
        idiag_TT2upmz=0; idiag_TT2downmz=0
        idiag_TTf2mz=0; idiag_TTf2upmz=0; idiag_TTf2downmz=0
        idiag_uxTTmx=0; idiag_uyTTmx=0; idiag_uzTTmx=0;
        idiag_fturbxy=0; idiag_fturbrxy=0; idiag_fturbthxy=0; idiag_fturbmx=0
        idiag_fradxy_Kprof=0; idiag_fconvxy=0; idiag_fradmx=0
        idiag_fradx_kramers=0; idiag_fradx_constchi=0
        idiag_fradz_kramers=0; idiag_fradxy_kramers=0
        idiag_fconvyxy=0; idiag_fconvzxy=0; idiag_dcoolx=0; idiag_dcoolxy=0
        idiag_dcoolmphi=0; idiag_divcoolmphi=0; idiag_divheatmphi=0
        idiag_fradrsphmphi_kramers=0; idiag_fradrsphmphi_Kconst=0
        idiag_fradrsphmphi_Kprof=0
        idiag_fconvrsphmphi=0; idiag_fconvthsphmphi=0; idiag_fconvpsphmphi=0
        idiag_ufpresm=0; idiag_fradz_constchi=0; idiag_ursphTTmphi=0
        idiag_gTxmxy=0; idiag_gTymxy=0; idiag_gTzmxy=0
        idiag_gsxmxy=0; idiag_gsymxy=0; idiag_gszmxy=0
        idiag_gTxgsxmxy=0;idiag_gTxgsymxy=0;idiag_gTxgszmxy=0
        idiag_fradymxy_Kprof=0; idiag_fturbymxy=0; idiag_fconvxmx=0
        idiag_Kkramersm=0; idiag_Kkramersmx=0; idiag_Kkramersmz=0
        idiag_chikrammin=0; idiag_chikrammax=0; idiag_fradr_constchixy=0
        idiag_Hmax=0; idiag_dtH=0; idiag_tauhmin=0; idiag_ethmz=0
        idiag_fpreszmz=0; idiag_gTT2mz=0; idiag_gss2mz=0; idiag_TT2m=0
        idiag_fturbrsphmphi=0; idiag_fracvph1mz=0; idiag_fracvph2mz=0; idiag_fracvph3mz=0;
        idiag_slopelimrsphmphi=0; idiag_fracvph1m=0; idiag_fracvph2m=0; idiag_fracvph3m=0
     endif
!
!  iname runs through all possible names that may be listed in print.in.
!
      do iname=1,nname
        call parse_name(iname,cname(iname),cform(iname),'dtc',idiag_dtc)
        call parse_name(iname,cname(iname),cform(iname),'dtchi',idiag_dtchi)
        call parse_name(iname,cname(iname),cform(iname),'dtH',idiag_dtH)
        call parse_name(iname,cname(iname),cform(iname),'Hmax',idiag_Hmax)
        call parse_name(iname,cname(iname),cform(iname),'tauhmin',idiag_tauhmin)
        call parse_name(iname,cname(iname),cform(iname),'ethtot',idiag_ethtot)
        call parse_name(iname,cname(iname),cform(iname),'ethdivum',idiag_ethdivum)
        call parse_name(iname,cname(iname),cform(iname),'ethm',idiag_ethm)
        call parse_name(iname,cname(iname),cform(iname),'ssruzm',idiag_ssruzm)
        call parse_name(iname,cname(iname),cform(iname),'ssuzm',idiag_ssuzm)
        call parse_name(iname,cname(iname),cform(iname),'ssm',idiag_ssm)
        call parse_name(iname,cname(iname),cform(iname),'ss_run_averm',idiag_ss_run_averm)
        call parse_name(iname,cname(iname),cform(iname),'ssbycpm',idiag_ssbycpm)
        call parse_name(iname,cname(iname),cform(iname),'ss2m',idiag_ss2m)
        call parse_name(iname,cname(iname),cform(iname),'eem',idiag_eem)
        call parse_name(iname,cname(iname),cform(iname),'ppm',idiag_ppm)
        call parse_name(iname,cname(iname),cform(iname),'ppmax',idiag_ppmax)
        call parse_name(iname,cname(iname),cform(iname),'ppmin',idiag_ppmin)
        call parse_name(iname,cname(iname),cform(iname),'pdivum',idiag_pdivum)
        call parse_name(iname,cname(iname),cform(iname),'heatm',idiag_heatm)
        call parse_name(iname,cname(iname),cform(iname),'csm',idiag_csm)
        call parse_name(iname,cname(iname),cform(iname),'csmax',idiag_csmax)
        call parse_name(iname,cname(iname),cform(iname),'cgam',idiag_cgam)
        call parse_name(iname,cname(iname),cform(iname),'ugradpm',idiag_ugradpm)
        call parse_name(iname,cname(iname),cform(iname),'fradbot',idiag_fradbot)
        call parse_name(iname,cname(iname),cform(iname),'fradtop',idiag_fradtop)
        call parse_name(iname,cname(iname),cform(iname),'TTtop',idiag_TTtop)
        call parse_name(iname,cname(iname),cform(iname),'yHm',idiag_yHm)
        call parse_name(iname,cname(iname),cform(iname),'yHmax',idiag_yHmax)
        call parse_name(iname,cname(iname),cform(iname),'TTm',idiag_TTm)
        call parse_name(iname,cname(iname),cform(iname),'TTmax',idiag_TTmax)
        call parse_name(iname,cname(iname),cform(iname),'TTmin',idiag_TTmin)
        call parse_name(iname,cname(iname),cform(iname),'gTmax',idiag_gTmax)
        call parse_name(iname,cname(iname),cform(iname),'ssmin',idiag_ssmin)
        call parse_name(iname,cname(iname),cform(iname),'ssmax',idiag_ssmax)
        call parse_name(iname,cname(iname),cform(iname),'gTrms',idiag_gTrms)
        call parse_name(iname,cname(iname),cform(iname),'gsrms',idiag_gsrms)
        call parse_name(iname,cname(iname),cform(iname),'gTxgsrms',idiag_gTxgsrms)
        call parse_name(iname,cname(iname),cform(iname),'gTxgsom',idiag_gTxgsom)
        call parse_name(iname,cname(iname),cform(iname),'TTp',idiag_TTp)
        call parse_name(iname,cname(iname),cform(iname),'fconvm',idiag_fconvm)
        call parse_name(iname,cname(iname),cform(iname),'ufpresm',idiag_ufpresm)
        call parse_name(iname,cname(iname),cform(iname),'Kkramersm',idiag_Kkramersm)
        call parse_name(iname,cname(iname),cform(iname),'chikrammin',idiag_chikrammin)
        call parse_name(iname,cname(iname),cform(iname),'chikrammax',idiag_chikrammax)
        call parse_name(iname,cname(iname),cform(iname),'TT2m',idiag_TT2m)
        call parse_name(iname,cname(iname),cform(iname),'fracvph1m',idiag_fracvph1m)
        call parse_name(iname,cname(iname),cform(iname),'fracvph2m',idiag_fracvph2m)
        call parse_name(iname,cname(iname),cform(iname),'fracvph3m',idiag_fracvph3m)
      enddo
!
!  Enable extrema value output if *only location is requested*.
!  Necessary to obtain even the location in this case.
!
!
!  Check for those quantities for which we want yz-averages.
!
      do inamex=1,nnamex
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'ssmx',idiag_ssmx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'ss2mx',idiag_ss2mx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'ppmx',idiag_ppmx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'TTmx',idiag_TTmx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'TT2mx',idiag_TT2mx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'fconvxmx',idiag_fconvxmx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'uxTTmx',idiag_uxTTmx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'uyTTmx',idiag_uyTTmx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'uzTTmx',idiag_uzTTmx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'fradmx',idiag_fradmx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'fturbmx',idiag_fturbmx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'Kkramersmx',idiag_Kkramersmx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'dcoolx',idiag_dcoolx)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'fradx_kramers',idiag_fradx_kramers)
        call parse_name(inamex,cnamex(inamex),cformx(inamex),'fradx_constchi',idiag_fradx_constchi)
      enddo
!
!  Check for those quantities for which we want xz-averages.
!
      do inamey=1,nnamey
        call parse_name(inamey,cnamey(inamey),cformy(inamey),'ssmy',idiag_ssmy)
        call parse_name(inamey,cnamey(inamey),cformy(inamey),'ppmy',idiag_TTmy)
        call parse_name(inamey,cnamey(inamey),cformy(inamey),'TTmy',idiag_TTmy)
      enddo
!
!  Check for those quantities for which we want xy-averages.
!
      do inamez=1,nnamez
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fturbz',idiag_fturbz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fturbtz',idiag_fturbtz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fturbmz',idiag_fturbmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fturbfz',idiag_fturbfz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fconvz',idiag_fconvz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'Fenthz',idiag_Fenthz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'Fenthupz',idiag_Fenthupz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'Fenthdownz',idiag_Fenthdownz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'dcoolz',idiag_dcoolz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'heatmz',idiag_heatmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fradz',idiag_fradz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fradz_Kprof',idiag_fradz_Kprof)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fradz_constchi',idiag_fradz_constchi)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fradz_kramers',idiag_fradz_kramers)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'Kkramersmz',idiag_Kkramersmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ssmz',idiag_ssmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ssupmz',idiag_ssupmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ssdownmz',idiag_ssdownmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ss2mz',idiag_ss2mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ss2upmz',idiag_ss2upmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ss2downmz',idiag_ss2downmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ssf2mz',idiag_ssf2mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ssf2upmz',idiag_ssf2upmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ssf2downmz',idiag_ssf2downmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'TTmz',idiag_TTmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'TTupmz',idiag_TTupmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'TTdownmz',idiag_TTdownmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'TT2mz',idiag_TT2mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'TT2upmz',idiag_TT2upmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'TT2downmz',idiag_TT2downmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'TTf2mz',idiag_TTf2mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'TTf2upmz',idiag_TTf2upmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'TTf2downmz',idiag_TTf2downmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ppmz',idiag_ppmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ugradpmz',idiag_ugradpmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gradpxmz',idiag_gradpxmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gradpymz',idiag_gradpymz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gradpzmz',idiag_gradpzmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'pdivumz',idiag_pdivumz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'uxTTmz',idiag_uxTTmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'uyTTmz',idiag_uyTTmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'uzTTmz',idiag_uzTTmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'uzTTupmz',idiag_uzTTupmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'uzTTdownmz',idiag_uzTTdownmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gTxgsxmz',idiag_gTxgsxmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gTxgsymz',idiag_gTxgsymz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gTxgszmz',idiag_gTxgszmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gTxgsx2mz',idiag_gTxgsx2mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gTxgsy2mz',idiag_gTxgsy2mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gTxgsz2mz',idiag_gTxgsz2mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'ethmz',idiag_ethmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fpreszmz',idiag_fpreszmz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gTT2mz',idiag_gTT2mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'gss2mz',idiag_gss2mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fracvph1mz',idiag_fracvph1mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fracvph2mz',idiag_fracvph2mz)
        call parse_name(inamez,cnamez(inamez),cformz(inamez),'fracvph3mz',idiag_fracvph3mz)
      enddo
!
      do inamer=1,nnamer
         call parse_name(inamer,cnamer(inamer),cformr(inamer),'ssmr',idiag_ssmr)
         call parse_name(inamer,cnamer(inamer),cformr(inamer),'TTmr',idiag_TTmr)
      enddo
!
!  Check for those quantities for which we want z-averages.
!
      do inamexy=1,nnamexy
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'TTmxy',idiag_TTmxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'ssmxy',idiag_ssmxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'uxTTmxy',idiag_uxTTmxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'uyTTmxy',idiag_uyTTmxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'uzTTmxy',idiag_uzTTmxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fturbxy',idiag_fturbxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fturbymxy',idiag_fturbymxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fturbrxy',idiag_fturbrxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fturbthxy',idiag_fturbthxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fradr_constchixy',idiag_fradr_constchixy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fradxy_Kprof',idiag_fradxy_Kprof)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fradymxy_Kprof',idiag_fradymxy_Kprof)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fradxy_kramers',idiag_fradxy_kramers)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fconvxy',idiag_fconvxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fconvyxy',idiag_fconvyxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'fconvzxy',idiag_fconvzxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'dcoolxy',idiag_dcoolxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'gTxmxy',idiag_gTxmxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'gTymxy',idiag_gTymxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'gTzmxy',idiag_gTzmxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'gsxmxy',idiag_gsxmxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'gsymxy',idiag_gsymxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'gszmxy',idiag_gszmxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'gTxgsxmxy',idiag_gTxgsxmxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'gTxgsymxy',idiag_gTxgsymxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'gTxgszmxy',idiag_gTxgszmxy)
      enddo
!
!  Check for those quantities for which we want y-averages.
!
      do inamexz=1,nnamexz
        call parse_name(inamexz,cnamexz(inamexz),cformxz(inamexz),'TTmxz',idiag_TTmxz)
        call parse_name(inamexz,cnamexz(inamexz),cformxz(inamexz),'ssmxz',idiag_ssmxz)
      enddo
!
!  Check for those quantities for which we want phi-averages.
!
      do irz=1,nnamerz
        call parse_name(irz,cnamerz(irz),cformrz(irz),'ssmphi',idiag_ssmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'ss2mphi',idiag_ss2mphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'cs2mphi',idiag_cs2mphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'TTmphi',idiag_TTmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'ppmphi',idiag_ppmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'dcoolmphi',idiag_dcoolmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'divcoolmphi',idiag_divcoolmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'divheatmphi',idiag_divheatmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'fradrsphmphi_kramers',idiag_fradrsphmphi_kramers)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'fradrsphmphi_Kconst',idiag_fradrsphmphi_Kconst)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'fradrsphmphi_Kprof',idiag_fradrsphmphi_Kprof)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'fconvrsphmphi',idiag_fconvrsphmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'fconvthsphmphi',idiag_fconvthsphmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'fconvpsphmphi',idiag_fconvpsphmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'ursphTTmphi',idiag_ursphTTmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'fturbrsphmphi',idiag_fturbrsphmphi)
        call parse_name(irz,cnamerz(irz),cformrz(irz),'slopelimrsphmphi',idiag_slopelimrsphmphi)!COR
      enddo
!
!  check for those quantities for which we want video slices
!
      if (lwrite_slices) then
        where(cnamev=='pp'.or.cnamev=='ss'.or.cnamev=='TT'.or.cnamev=='lnTT') cformv='DEFINED'
      endif
!
!  Write column where which entropy variable is stored.
!
      if (lwr) then
        call farray_index_append('iyH',iyH)
        call farray_index_append('ilnTT',ilnTT)
        call farray_index_append('iTT',iTT)
      endif
!
    endsubroutine rprint_energy
!***********************************************************************
    subroutine get_fslices_energy(f,slices)
!
!  Write slices for animation of Entropy variables.
!
!  26-jul-06/tony: coded
!  12-feb-15/MR  : changes for use of reference state.
!  09-Oct-2026/Kishore: do this before time_step as we only use f-array primary variables
!
      use EquationOfState, only: eoscalc
      use Slices_methods, only: assign_slices_before_ts, addto_slices, process_slices, exp2d
!
      real, contiguous, dimension(:,:,:,:) :: f
      type (slice_data) :: slices
!
      character(LEN=labellen) :: sname
      real :: ssadd
      integer :: l,n,m
!
      ssadd=0.
      sname=trim(slices%name)
!
!  Loop over slices
!
      select case (sname)
!
!  Entropy.
!
        case ('ss')
          call assign_slices_before_ts(slices,f,iss)
          if (lfullvar_in_slices) call addto_slices(slices,reference_state(:,iref_s))
!
!  Pressure.
!
        case ('pp')
!
          if (lwrite_slice_yz) then
            if (lreference_state) ssadd=reference_state(ix_loc-l1+1,iref_s)
            do m=m1,m2; do n=n1,n2
              call eoscalc(irho_ss,getrho_s(f(ix_loc,m,n,ilnrho),ix_loc), &
                           f(ix_loc,m,n,iss)+ssadd,pp=slices%yz(m-m1+1,n-n1+1))
            enddo; enddo
          endif

          do l=l1,l2
!
            if (lreference_state) ssadd=reference_state(l-l1+1,iref_s)

            do n=n1,n2
              if (lwrite_slice_xz)  call eoscalc(irho_ss,getrho_s(f(l,iy_loc,n,ilnrho),l), &
                                    f(l,iy_loc,n,iss)+ssadd,pp=slices%xz(l-l1+1,n-n1+1))
              if (lwrite_slice_xz2) call eoscalc(irho_ss,getrho_s(f(l,iy2_loc,n,ilnrho),l), &
                                    f(l,iy2_loc,n,iss)+ssadd,pp=slices%xz2(l-l1+1,n-n1+1))
            enddo

            do m=m1,m2
              if (lwrite_slice_xy)  call eoscalc(irho_ss,getrho_s(f(l,m,iz_loc,ilnrho),l), &
                                    f(l,m,iz_loc, iss)+ssadd,pp=slices%xy(l-l1+1,m-m1+1))
              if (lwrite_slice_xy2) call eoscalc(irho_ss,getrho_s(f(l,m,iz2_loc,ilnrho),l), &
                                    f(l,m,iz2_loc,iss)+ssadd,pp=slices%xy2(l-l1+1,m-m1+1))
              if (lwrite_slice_xy3) call eoscalc(irho_ss,getrho_s(f(l,m,iz3_loc,ilnrho),l), &
                                    f(l,m,iz3_loc,iss)+ssadd,pp=slices%xy3(l-l1+1,m-m1+1))
              if (lwrite_slice_xy4) call eoscalc(irho_ss,getrho_s(f(l,m,iz4_loc,ilnrho),l), &
                                    f(l,m,iz4_loc,iss)+ssadd,pp=slices%xy4(l-l1+1,m-m1+1))
            enddo
          enddo
          slices%ready=.true.
!
! Temperature
!
        case ('TT','lnTT')
!
          if (lwrite_slice_yz) then
            if (lreference_state) ssadd=reference_state(ix_loc-l1+1,iref_s)
            do m=m1,m2; do n=n1,n2
              call eoscalc(irho_ss,getrho_s(f(ix_loc,m,n,ilnrho),ix_loc), &
                           f(ix_loc,m,n,iss)+ssadd,lnTT=slices%yz(m-m1+1,n-n1+1))
            enddo; enddo
          endif

          do l=l1,l2

            if (lreference_state) ssadd=reference_state(l-l1+1,iref_s)

            do n=n1,n2
              if (lwrite_slice_xz)  call eoscalc(irho_ss,getrho_s(f(l,iy_loc,n,ilnrho),l), &
                                    f(l,iy_loc,n,iss)+ssadd,lnTT=slices%xz(l-l1+1,n-n1+1))
              if (lwrite_slice_xz2) call eoscalc(irho_ss,getrho_s(f(l,iy2_loc,n,ilnrho),l), &
                                    f(l,iy2_loc,n,iss)+ssadd,lnTT=slices%xz2(l-l1+1,n-n1+1))
            enddo

            do m=m1,m2
              if (lwrite_slice_xy)  call eoscalc(irho_ss,getrho_s(f(l,m,iz_loc,ilnrho),l), &
                                    f(l,m,iz_loc,iss)+ssadd,lnTT=slices%xy(l-l1+1,m-m1+1))
              if (lwrite_slice_xy2) call eoscalc(irho_ss,getrho_s(f(l,m,iz2_loc,ilnrho),l), &
                                    f(l,m,iz2_loc,iss)+ssadd,lnTT=slices%xy2(l-l1+1,m-m1+1))
              if (lwrite_slice_xy3) call eoscalc(irho_ss,getrho_s(f(l,m,iz3_loc,ilnrho),l), &
                                    f(l,m,iz3_loc,iss)+ssadd,lnTT=slices%xy3(l-l1+1,m-m1+1))
              if (lwrite_slice_xy4) call eoscalc(irho_ss,getrho_s(f(l,m,iz4_loc,ilnrho),l), &
                                    f(l,m,iz4_loc,iss)+ssadd,lnTT=slices%xy4(l-l1+1,m-m1+1))
            enddo
          enddo
!
          if (sname=='TT') call process_slices(slices,exp2d)
          slices%ready=.true.
!
      endselect
!
    endsubroutine get_fslices_energy
!***********************************************************************
!   On comment since not used (to suppress compiler warnings)
!    subroutine calc_heatcond_zprof(zprof_hcond,zprof_glhc)
!!
!!  Calculate z-profile of heat conduction for multilayer setup.
!!
!!  12-jul-05/axel: coded
!!
!      use Gravity, only: z1, z2
!      use Sub, only: cubic_step, cubic_der_step
!!
!      real, dimension (nz,3) :: zprof_glhc
!      real, dimension (nz) :: zprof_hcond
!      real :: zpt
!!
!      intent(out) :: zprof_hcond,zprof_glhc
!!
!      do n=1,nz
!        zpt=z(n+nghost)
!        zprof_hcond(n) = 1. + (hcond1-1.)*cubic_step(zpt,z1,-widthss) &
!                            + (hcond2-1.)*cubic_step(zpt,z2,+widthss)
!        zprof_hcond(n) = hcond0*zprof_hcond(n)
!        zprof_glhc(n,1:2) = 0.
!        zprof_glhc(n,3) = (hcond1-1.)*cubic_der_step(zpt,z1,-widthss) &
!                        + (hcond2-1.)*cubic_der_step(zpt,z2,+widthss)
!        zprof_glhc(n,3) = hcond0*zprof_glhc(n,3)
!      enddo
!!
!    endsubroutine calc_heatcond_zprof
!***********************************************************************
    subroutine get_gravz_heatcond
!
! Calculates z dependent heat conductivity and its logarithmic gradient.
! Scaled with hcond0=Kbot.
!
!  25-feb-2011/gustavo+dhruba: stolen from heatcond below
!
      use Gravity, only: z1, z2
      use Sub, only: step,der_step
!
      if (.not.lmultilayer) call fatal_error('get_gravz_heatcond', &
           "don't call if you have only one layer")
!
      if (.not.allocated(hcond_prof)) then
              !allocate(hcond_prof(nz),dlnhcond_prof(nz))
              allocate(hcond_prof(max_n),dlnhcond_prof(max_n))
              hcond_prof_size = nz
      endif
!
      hcond_prof = 1. + (hcond1-1.)*step(z(n1:n2),z1,-widthss) &
                      + (hcond2-1.)*step(z(n1:n2),z2, widthss)
!
      dlnhcond_prof = (  (hcond1-1.)*der_step(z(n1:n2),z1,-widthss)  &
                       + (hcond2-1.)*der_step(z(n1:n2),z2, widthss)) &
                      /hcond_prof

      hcond_prof = hcond0*hcond_prof
!
    endsubroutine get_gravz_heatcond
!***********************************************************************
    subroutine get_gravx_heatcond
!
! Calculates x dependent heat conductivity and its logarithmic gradient.
! No scaling with hcond0!
!
!  10-march-2011/gustavo: Adapted from idl script strat_poly.pro
!
      use EquationOfState, only: get_gamma_etc
      use SharedVariables, only: get_shared_variable
      use Sub, only: step, der_step

      real, pointer :: gravx        ! ,xc,xb   ! are not put shared!
      real :: xb=.6, xc=.8              ! to set anything unproblematic
      real, dimension (:), pointer :: gravx_xpencil
      real, dimension (nx) :: dTTdxc,mpoly_xprof,dmpoly_dx
      real :: Lum
      real :: gamma,gamma_m1,cv,cv1
!
      if (.not.lmultilayer) call fatal_error('get_gravx_heatcond', &
           "don't call if you have only one layer")

      !!call get_shared_variable('xb',xb, caller='get_gravx_heatcond')
      !!call get_shared_variable('xc',xc)

      call get_shared_variable('gravx_xpencil', gravx_xpencil)
      call get_shared_variable('gravx', gravx)
!
      call get_gamma_etc(gamma,cv=cv); gamma_m1=gamma-1.; cv1=1./cv
!
! Radial profile of the polytropic index
      mpoly_xprof = mpoly0 - (mpoly0-mpoly1)*step(x(l1:l2),xb,widthss) &
                           - (mpoly1-mpoly2)*step(x(l1:l2),xc,widthss)
      dmpoly_dx = -(mpoly0-mpoly1)*der_step(x(l1:l2),xb,widthss) &
                  -(mpoly1-mpoly2)*der_step(x(l1:l2),xc,widthss)
!
! Hydrostatic equilibrium relations
      dTTdxc = gravx_xpencil*cv1 / (gamma_m1*(mpoly_xprof+1.))
      Lum = Fbot * (4.*pi*xyz0(1)**2)
!
! Kappa and its gradient are computed here
!
      if (.not.allocated(hcond_prof))  then
        !allocate(hcond_prof(nx),dlnhcond_prof(nx))
        allocate(hcond_prof(max_n),dlnhcond_prof(max_n))
        hcond_prof_size = nx
      endif
      hcond_prof = -Lum/(4.*pi*x(l1:l2)**2*dTTdxc)
      dlnhcond_prof = Lum*cv*gamma_m1/(4.*pi*gravx) * dmpoly_dx/hcond_prof
!                     MR: how can this be the derivative of hcond_prof?
      if (lroot) print*, 'get_gravx_heatcond: hcond computed from gravity dependent'// &
                         ' hydrostatic equilibrium relations'
!
    endsubroutine get_gravx_heatcond
!***********************************************************************
    subroutine chit_profile
!
!  Calculate chit and its derivative where chit is the turbulent heat diffusivity.
!  Scaling with chi_t or chhi_t0 is not performed!
!
!  23-jan-2002/wolf: coded
!
      use Gravity, only: z1, z2
      use Sub, only: step,der_step
!
      real :: zbot, ztop
!
      if (lgravz) then
!
!  If zz1 and/or zz2 are not set, use z1 and z2 instead.
!
        if (.not.lmultilayer) call fatal_error('chit_profile', &
             "don't call for lgravz=T if you have only one layer")

        if (zz1 == impossible) then
          zbot=z1
        else
          zbot=zz1
        endif
!
        if (zz2 == impossible) then
          ztop=z2
        else
          ztop=zz2
        endif

        if (.not.allocated(chit_prof_stored)) then
                !allocate(chit_prof_stored(nz),dchit_prof_stored(nz))
                allocate(chit_prof_stored(max_n),dchit_prof_stored(max_n))
                chit_prof_size = nz
        endif

        chit_prof_stored = 1. + (chit_prof1-1.)*step(z(n1:n2),zbot,-widthss) &
                              + (chit_prof2-1.)*step(z(n1:n2),ztop, widthss)
        dchit_prof_stored =  (chit_prof1-1.)*der_step(z(n1:n2),zbot,-widthss) &
                           + (chit_prof2-1.)*der_step(z(n1:n2),ztop, widthss)
!
      elseif (lspherical_coords.or.lconvection_gravx) then

        if (.not.allocated(chit_prof_stored)) then
                chit_prof_size = nx
                !allocate(chit_prof_stored(nx),dchit_prof_stored(nx))
                allocate(chit_prof_stored(max_n),dchit_prof_stored(max_n))
        endif

        select case (ichit)
          case ('nothing')
            chit_prof_stored = 1. + (chit_prof1-1.)*step(x(l1:l2),xbot,-widthss) &
                                  + (chit_prof2-1.)*step(x(l1:l2),xtop, widthss)
            dchit_prof_stored =  (chit_prof1-1.)*der_step(x(l1:l2),xbot,-widthss) &
                               + (chit_prof2-1.)*der_step(x(l1:l2),xtop, widthss)
          case ('powerlaw','power-law')
            chit_prof_stored = (x(l1:l2)/xchit)**(-pclaw)
            !dchit_prof_stored = -chi_t*pclaw*(x(l1:l2)/xchit)**(-pclaw-1.)/xchit
            dchit_prof_stored = -chit_prof_stored*pclaw/x(l1:l2)

          case default
            call warning('chit_profile','no profiles calculated')
        endselect

      elseif (.not.lsphere_in_a_box) then
        call warning('chit_profile','no profiles calculated')
      endif
!
    endsubroutine chit_profile
!***********************************************************************
    subroutine get_prof_pencil(prof,dprof,l2D3D,amp,amp1,amp2,pos1,pos2,p,f,stored_prof,stored_dprof,llog)
!
!  Provides pencils for an either x or z dependent profile and its (optionally logarithmic) gradient:
!  prof and dprof. If
!  lmultilayer=T there are real profiles, otherwise prof=amp is constant and dprof=0.
!  If the pencil case is provided (present(p)) and lhcond_global=T, these data are fetched from
!  the f-array, otherwise, for l2D3D=F fetched from stored_prof and stored_dprof.
!  For l2D3D=T they are calculated from amp,amp1,amp2,pos1,pos2.
!  In the latter case, the radial coordinate is calculated from x,y,z or taken from the pencil case,
!  if present.
!  If llog=T the logarithmic gradient is provided, otherwise the normal one.
!
!  20-jan-20/MR: coded
!
      use Sub, only: step, der_step
      use General, only: loptest
!
      real, dimension(nx)  , intent(out) :: prof
      real, dimension(nx,3), intent(out) :: dprof
      logical,               intent(in ) :: l2D3D
      real, optional,        intent(in ) :: amp,amp1,amp2,pos1,pos2
      logical, optional,     intent(in ) :: llog
      type(pencil_case),                 optional, intent(in) :: p
      real, contiguous, dimension(:,:,:,:), optional, intent(in) :: f
      real, dimension(:),                optional, intent(in) :: stored_prof, stored_dprof
!
      real, dimension(nx) :: r_mn, r_mn1
      integer :: j
!
      if (.not.lmultilayer) then
        prof=amp; dprof=0.
      else

        if (lgravz) then
          prof=stored_prof(n-nghost)
          dprof(:,3)=stored_dprof(n-nghost); dprof(:,1:2)=0.
        elseif (l2D3D) then

          if (present(p).and.lhcond_global) then
            prof = f(l1:l2,m,n,iglobal_hcond)
            dprof= f(l1:l2,m,n,iglobal_glhc:iglobal_glhc+2)
          else

            if (present(p)) then
              r_mn=p%r_mn
              r_mn1=p%r_mn1
            else
              r_mn=sqrt(x(l1:l2)**2+y(m)**2+z(n)**2)
              r_mn1=1./r_mn
            endif

            prof =  (amp1-1.)*der_step(r_mn,pos1,-widthss) &
                   +(amp2-1.)*der_step(r_mn,pos2, widthss)
            dprof(:,1) = prof*x(l1:l2)*r_mn1
            dprof(:,2) = prof*y(  m  )*r_mn1

            if (lcylinder_in_a_box) then
              dprof(:,3) = 0.0
            else
              dprof(:,3) = prof*z(n)*r_mn1
            endif

            prof = 1.+(amp1-1.)*step(r_mn,pos1,-widthss) &
                     +(amp2-1.)*step(r_mn,pos2, widthss)

            if (loptest(llog)) then
              do j=1,3; dprof(:,j)=dprof(:,j)/prof; enddo
            else
              dprof = amp*dprof
            endif

            prof = amp*prof

          endif

        else  ! covers also lgravr=T
          if (.not. present(stored_prof)) then
            call fatal_error('get_prof_pencil','tried to access stored prof but was not give as a parameter!')
          endif
          prof=stored_prof
          dprof(:,1)=stored_dprof; dprof(:,2:3)=0.
        endif
      endif !.not. lmultilayer

    endsubroutine get_prof_pencil
!***********************************************************************
    subroutine chit_profile_fluct
!
!  21-apr-2017/pete: aped from chit_profile
!
!  Calculates the chit_fluct profile and its derivative.
!  Scaled with chi_t1.
!
      use Gravity, only: z1, z2
      use Sub, only: step,der_step
      use Messages, only: warning
!
      real :: zbot, ztop
!
      if (lgravz) then
!
!  If zz1_fluct and/or zz2_fluct are not set, use z1 and z2 instead.
!
        if (zz1_fluct == impossible) then
          zbot=z1
        else
          zbot=zz1_fluct
        endif
!
        if (zz2_fluct == impossible) then
          ztop=z2
        else
          ztop=zz2_fluct
        endif
!
        if (.not.allocated(chit_prof_fluct_stored)) then
          chit_prof_fluct_stored_size = nz
          !allocate(chit_prof_fluct_stored(nz),dchit_prof_fluct_stored(nz))
          allocate(chit_prof_fluct_stored(max_n),dchit_prof_fluct_stored(max_n))
        endif
        chit_prof_fluct_stored = chi_t1*(1. + (chit_fluct_prof1-1.)*step(z(n1:n2),zbot,-widthss) &
                                            + (chit_fluct_prof2-1.)*step(z(n1:n2),ztop, widthss))
        dchit_prof_fluct_stored = chi_t1*(  (chit_fluct_prof1-1.)*der_step(z(n1:n2),zbot,-widthss) &
                                          + (chit_fluct_prof2-1.)*der_step(z(n1:n2),ztop, widthss))
      elseif (lgravx) then
        if (.not.allocated(chit_prof_fluct_stored)) then
          chit_prof_fluct_stored_size = nx
          !allocate(chit_prof_fluct_stored(nx),dchit_prof_fluct_stored(nx))
          allocate(chit_prof_fluct_stored(max_n),dchit_prof_fluct_stored(max_n))
        endif
        chit_prof_fluct_stored = chi_t1*(1. + (chit_fluct_prof1-1.)*step(x(l1:l2),xbot_chit1,-widthss) &
                                            + (chit_fluct_prof2-1.)*step(x(l1:l2),xtop_chit1, widthss))
        dchit_prof_fluct_stored = chi_t1*(  (chit_fluct_prof1-1.)*der_step(x(l1:l2),xbot_chit1,-widthss) &
                                          + (chit_fluct_prof2-1.)*der_step(x(l1:l2),xtop_chit1, widthss))
      elseif (lgravr) then
        if (.not.allocated(chit_prof_fluct_stored)) then
          chit_prof_fluct_stored_size = nx
          !allocate(chit_prof_fluct_stored(nx),dchit_prof_fluct_stored(nx))
          allocate(chit_prof_fluct_stored(max_n),dchit_prof_fluct_stored(max_n))
        endif
        chit_prof_fluct_stored = chi_t1
        dchit_prof_fluct_stored = 0.
      else
        call warning('chit_profile_fluct','no profile calculated')
      endif
!
    endsubroutine chit_profile_fluct
!***********************************************************************
    subroutine chit_aniso_profile
!
!  Calculates the chit_aniso profile and its derivative.
!  Scaled with chi_t*chit_aniso.
!
!  27-apr-2011/pete: adapted from gradlogchit_profile
!
      use Sub, only: step, der_step
      use Messages, only: warning
!
      if (lspherical_coords) then

        chit_aniso_prof = chi_t*chit_aniso* &
            (1. + (chit_aniso_prof1-1.)*step(x(l1:l2),xbot_aniso,-widthss) &
                + (chit_aniso_prof2-1.)*step(x(l1:l2),xtop_aniso, widthss))

        dchit_aniso_prof = chi_t*chit_aniso* &
              (  (chit_aniso_prof1-1.)*der_step(x(l1:l2),xbot_aniso,-widthss) &
               + (chit_aniso_prof2-1.)*der_step(x(l1:l2),xtop_aniso, widthss))
      else
        call warning('chit_aniso_profile','no profile calculated')
      endif
!
    endsubroutine chit_aniso_profile
!***********************************************************************
    subroutine newton_cool(df,p)
!
!  Keeps the temperature in the lower chromosphere
!  at a constant level using newton cooling.
!
!  15-dec-2004/bing: coded
!  25-sep-2006/bing: updated, using external data
!
      use Debug_IO, only: output_pencil
      use EquationOfState, only: get_gamma_etc
!
      real, contiguous, dimension(:,:,:,:) :: df
      real, dimension (nx) :: newton
      real :: lnTTor
      integer :: i
      type (pencil_case) :: p
      real :: gamma
!
      intent(inout) :: df
      intent(in) :: p
!
      call get_gamma_etc(gamma)
!
!  Get reference temperature.
!
      if (z(n) < prof_z(1) ) then
        lnTTor = prof_lnT(1)
      elseif (z(n) >= prof_z(prof_nz)) then
        lnTTor = prof_lnT(prof_nz)
      else
        do i=1,prof_nz-1
          if (z(n) >= prof_z(i) .and. z(n) < prof_z(i+1)) then
!
!  Linear interpolation.
!
            lnTTor = (prof_lnT(i)*(prof_z(i+1) - z(n)) + &
                      prof_lnT(i+1)*(z(n) - prof_z(i)) ) / (prof_z(i+1)-prof_z(i))
            exit
          endif
        enddo
      endif
!
      if (dt/=0.0)  then
        newton = tdown/gamma/dt*((lnTTor - p%lnTT) )
        newton = newton * exp(allp*(-abs(p%lnrho-lnrho0)))
!
!  Add newton cooling term to entropy.
!
        if (lfirst .and. ip == 13) call output_pencil('newton.dat',newton*exp(p%lnrho+p%lnTT),1)
!
        df(l1:l2,m,n,iss) = df(l1:l2,m,n,iss) + newton
!
        if (lupdate_courant_dt) dt1_max=max(dt1_max,maxval(abs(newton)*gamma)/(cdts))
      endif
!
    endsubroutine newton_cool
!***********************************************************************
    subroutine read_cooling_profile_x(cs2cool_x)
!
!  Read sound speed profile from an ascii-file
!
!  11-dec-2014/pete: aped from read_hcond
!
      use Mpicomm, only: mpibcast_real_arr, MPI_COMM_PENCIL
!
      real, dimension(nx), intent(out) :: cs2cool_x
      real, dimension(nxgrid) :: tmp1
      real :: var1
      logical :: exist
      integer :: stat, nn
!
!  Read cs2_cool_x and write into an array.
!  If file is not found in run directory, search under directory.
!
      if (lroot) then
        inquire(file='cooling_profile.dat',exist=exist)
        if (exist) then
          open(36,file='cooling_profile.dat')
        else
          inquire(file=trim(directory)//'/cooling_profile.ascii',exist=exist)
          if (exist) then
            open(36,file=trim(directory)//'/cooling_profile.ascii')
          else
            call fatal_error('read_cooling_profile_x','no input file "cooling_profile.*"')
          endif
        endif
!
!  Read profiles.
!
        do nn=1,nxgrid
          read(36,*,iostat=stat) var1
          if (stat<0) exit
          if (ip<5) print*,'cs2cool_x: ',var1
          tmp1(nn)=var1
        enddo
        close(36)
!
      endif
!
      call mpibcast_real_arr(tmp1, nxgrid, comm=MPI_COMM_PENCIL)  !MR: better scatter
!
!  Assuming no ghost zones in cooling_profile.dat
!
      cs2cool_x=tmp1(ipx*nx+1:(ipx+1)*nx)
!
    endsubroutine read_cooling_profile_x
!***********************************************************************
    subroutine read_cooling_profile_z(prof)
!
!     Read cooling profile from an ascii-file (cooling_profile.dat), assuming it
!     has no ghost zones. The number of lines in the file should be nzgrid,
!     with each line containing the value of the cooling function at that grid
!     point. Note that the actual cooling applied is cool*profile (with cool=0
!     by default).
!
!     03-Dec-2026/Kishore: modified read_cooling_profile_x
!
      use Mpicomm, only: mpibcast
      use General, only: itoa
!
      real, dimension(nz), intent(out) :: prof
!
      real, dimension(nzgrid) :: full_prof
      logical :: exist
      integer :: stat, i
      integer :: un=36
!
      if (lroot) then
        inquire(file='cooling_profile.dat',exist=exist)
        if (.not.exist) then
!         without force=.true., fatal error here with nproc>1 seems to cause
!         other processes to just hang without terminating
          call fatal_error('read_cooling_profile_z', &
            'no input file "cooling_profile.dat"',force=.true.)
        endif
!
        open(un,file='cooling_profile.dat')
!
        do i=1,nzgrid
          read(un,*,iostat=stat) full_prof(i)
          if (stat<0) call fatal_error('read_cooling_profile_z', &
            'error reading cooling_profile.dat at line '//trim(itoa(i)),force=.true.)
        enddo
!
        close(un)
      endif
!
      call mpibcast(full_prof, nzgrid)
!
!  Assuming no ghost zones
!
      prof=full_prof(ipz*nz+1:(ipz+1)*nz)
!
    endsubroutine read_cooling_profile_z
!***********************************************************************
    subroutine initialize_cooling_patches(xpatch,ypatch)
!
!  Initialize locations of cooling patches. Alternatively read
!  positions from a file.
!
!  03-apr-2024/pjk: coded
!
      use Mpicomm, only: mpibcast_real_arr
      Use General, only: random_number_wrapper
!
      real, dimension(ncool_patch_max), intent(out) :: xpatch, ypatch
      real :: var1, var2
      logical :: exist
      logical :: lnewpatches = .false.
      integer :: stat, nn
!
!  Try reading cooling_patches.dat from datadir
!
      if (lroot) then
        inquire(file=trim(datadir)//'/cooling_patches.dat',exist=exist)
        if (exist) then
          open(36,file=trim(datadir)//'/cooling_patches.dat')
        else
          inquire(file=trim(directory)//'/cooling_patches.ascii',exist=exist)
          if (exist) then
            open(36,file=trim(directory)//'/cooling_patches.ascii')
          else
            print*,'initialize_cooling_patches: no input file cooling_patches.[dat,ascii],', &
              'generating new xpatch, ypatch using random positions'
            lnewpatches = .true.
          endif
        endif
!
!  Read profiles.
!
        do nn=1,ncool_patch_max
          read(36,*,iostat=stat) var1, var2
          if (stat<0) exit
          if (ip<5) print*,'xpatch, ypatch: ',var1, var2
          xpatch(nn)=var1
          ypatch(nn)=var2
        enddo
        close(36)
!
      endif
!
      if (lroot .and. lnewpatches) then
        call random_number_wrapper(xpatch)
        call random_number_wrapper(ypatch)
        xpatch = (xpatch - 0.5)*Lx
        ypatch = (ypatch - 0.5)*Ly
!
!  Write positions to file
!
        open(11,file=trim(datadir)//'/cooling_patches.dat',status='unknown')
        do nn=1,ncool_patch_max
           write(11,*) xpatch(nn), ypatch(nn)
        enddo
        close(11)
!
      endif
!
      call mpibcast_real_arr(xpatch, ncool_patch_max)
      call mpibcast_real_arr(ypatch, ncool_patch_max)
!
    endsubroutine initialize_cooling_patches
!***********************************************************************
    subroutine strat_MLT(rhotop,mixinglength_flux,lnrhom,tempm,rhobot)
!
!  04-mai-06/dintrans: called by 'mixinglength' to iterate the MLT
!  equations until rho=1 at the bottom of convection zone (z=z1)
!  see Eqs. (20-21-22) in Brandenburg et al., AN, 326 (2005)
!
      use EquationOfState, only: get_gamma_etc
      use Gravity, only: z1, z2, gravz
      use Sub, only: interp1
!
      real, dimension (nzgrid) :: zz, lnrhom, tempm
      real :: rhotop, zm, ztop, dlnrho, dtemp, mixinglength_flux, lnrhobot, rhobot
      real :: del, delad, fr_frac, fc_frac, fc, polyad
      integer :: iz
      real :: gamma,gamma_m1
!
      call get_gamma_etc(gamma); gamma_m1=gamma-1.
!
!  Initial values at the top.
!
      lnrhom(1)=log(rhotop)
      tempm(1)=cs2top/gamma_m1
      ztop=xyz0(3)+Lxyz(3)
      zz(1)=ztop
!
      polyad=1./gamma_m1
      delad=1.-1./gamma
      fr_frac=delad*(mpoly0+1.)
      fc_frac=1.-fr_frac
      fc=fc_frac*mixinglength_flux
!
      do iz=2,nzgrid
        zm=ztop-(iz-1)*dz
        zz(iz)=zm
!        if (zm<=z1) then
        if (zm<z1) then
!
!  radiative zone=polytropic stratification
!
          del=1./(mpoly1+1.)
        else
          if (zm<=z2) then
!
!  convective zone=mixing-length stratification
!
            del=delad+alpha_MLT*(fc/(exp(lnrhom(iz-1))*(gamma_m1*tempm(iz-1))**1.5))**twothird
          else
!
!  upper zone=isothermal stratification
!
            del=0.
          endif
        endif
        dtemp=gamma*polyad*gravz*del
        dlnrho=gamma*polyad*gravz*(1.-del)/tempm(iz-1)
        tempm(iz)=tempm(iz-1)-dtemp*dz
        lnrhom(iz)=lnrhom(iz-1)-dlnrho*dz
      enddo
!
!  Interpolate.
!
      lnrhobot=interp1(zz,lnrhom,nzgrid,z1,ldescending=.true.)
      rhobot=exp(lnrhobot)
!
    endsubroutine strat_MLT
!***********************************************************************
    subroutine shell_ss_layers(f)
!
!  Initialize entropy in a spherical shell using two polytropic layers.
!
!  09-aug-06/dintrans: coded
!
      use EquationOfState, only: eoscalc, get_gamma_etc
      use Gravity, only: g0
!
      real, contiguous, dimension(:,:,:,:), intent(inout) :: f
      real, dimension (nx) :: TT,r_mn
      real :: beta0,beta1,TT_bcz
      real :: lnrho_int,lnrho_ext,lnrho_bcz
      real :: gamma,gamma_m1,cp,cp1
      integer :: m,n
!
      if (lroot) print*,'r_bcz in entropy.f90=',r_bcz
!
      call get_gamma_etc(gamma,cp=cp); gamma_m1=gamma-1.; cp1=1./cp
!
!  The temperature gradient is dT/dr=beta/r with
!  beta = (g/cp) /[(1-1/gamma)*(m+1)]
!
      beta0=cp1*g0/(mpoly0+1)*gamma/gamma_m1
      beta1=cp1*g0/(mpoly1+1)*gamma/gamma_m1
      TT_bcz=TT_ext+beta0*(1./r_bcz-1./r_ext)
      lnrho_ext=lnrho0
      lnrho_bcz=lnrho0 + mpoly0*log(TT_ext+beta0*(1./r_bcz-1./r_ext))-mpoly0*log(TT_ext)
      lnrho_int=lnrho_bcz + mpoly1*log(TT_bcz+beta1*(1./r_int-1./r_bcz))-mpoly1*log(TT_bcz)
!
!  Set initial condition.
!
      do imn=1,nyz
        n=nn(imn)
        m=mm(imn)
!
        r_mn=sqrt(x(l1:l2)**2+y(m)**2+z(n)**2)
!
!  Convective layer.
!
        where (r_mn < r_ext .AND. r_mn > r_bcz)
          TT = TT_ext+beta0*(1./r_mn-1./r_ext)
          f(l1:l2,m,n,ilnrho)=lnrho0+mpoly0*log(TT/TT_ext)
        endwhere
!
!  Radiative layer.
!
        where (r_mn <= r_bcz .AND. r_mn > r_int)
          TT = TT_bcz+beta1*(1./r_mn-1./r_bcz)
          f(l1:l2,m,n,ilnrho)=lnrho_bcz+mpoly1*log(TT/TT_bcz)
        endwhere
        where (r_mn >= r_ext)
          TT = TT_ext
          f(l1:l2,m,n,ilnrho)=lnrho_ext
        endwhere
        where (r_mn <= r_int)
          TT = TT_int
          f(l1:l2,m,n,ilnrho)=lnrho_int
        endwhere
!
        call eoscalc(ilnrho_lnTT,f(l1:l2,m,n,ilnrho),log(TT),ss=f(l1:l2,m,n,iss))
!
      enddo
!
      if (ldensity_nolog) then
        f(:,:,:,irho) = exp(f(:,:,:,irho))
        if (lreference_state) then
          do m = 1,size(f,2); do n=1,size(f,3)
            f(l1:l2,m,n,irho) = f(l1:l2,m,n,irho)-reference_state(:,iref_rho)
          enddo; enddo
        endif
      endif
!
    endsubroutine shell_ss_layers
!***********************************************************************
    subroutine piecew_poly_cylind(f)
!
!  Initialise ss in a cylindrical ring using 2 superposed polytropic layers.
!
!  17-mar-07/dintrans: coded
!
      use EquationOfState, only: eoscalc, get_gamma_etc
      use SharedVariables, only: get_shared_variable
!
      real, contiguous, dimension(:,:,:,:), intent(inout) :: f
      real, dimension (nx) :: lnrho, TT
      real :: beta0, beta1, TT_bcz, TT_ext, TT_int
      real :: lnrho_bcz
      real, pointer :: gravx
      real :: gamma,gamma_m1,cp,cp1
!
      if (headtt) print*,'r_bcz in piecew_poly_cylind=', r_bcz
!
      call get_gamma_etc(gamma,cp=cp); gamma_m1=gamma-1.; cp1=1./cp
!
!  beta is the (negative) temperature gradient
!  beta = (g/cp) 1./[(1-1/gamma)*(m+1)]
!
      call get_shared_variable('gravx', gravx, caller='piecew_poly_cylind')
      beta0=cp1*gravx/(mpoly0+1.)*gamma/gamma_m1
      beta1=cp1*gravx/(mpoly1+1.)*gamma/gamma_m1
      TT_ext=cs20/gamma_m1
      TT_bcz=TT_ext+beta0*(r_bcz-r_ext)
      TT_int=TT_bcz+beta1*(r_int-r_bcz)
      cs2top=cs20
      cs2bot=gamma_m1*TT_int
      lnrho_bcz=lnrho0+mpoly0*log(TT_bcz/TT_ext)
!
      do m=m1,m2
      do n=n1,n2
!
!  Convective layer.
!
        where (rcyl_mn <= r_ext .AND. rcyl_mn > r_bcz)
          TT=TT_ext+beta0*(rcyl_mn-r_ext)
          lnrho=lnrho0+mpoly0*log(TT/TT_ext)
        endwhere
!
!  Radiative layer.
!
        where (rcyl_mn <= r_bcz)
          TT=TT_bcz+beta1*(rcyl_mn-r_bcz)
          lnrho=lnrho_bcz+mpoly1*log(TT/TT_bcz)
        endwhere
!
        call putlnrho(f(:,m,n,ilnrho),lnrho)
        call eoscalc(ilnrho_TT,lnrho,TT,ss=f(l1:l2,m,n,iss))
      enddo
      enddo
!
    endsubroutine piecew_poly_cylind
!***********************************************************************
    subroutine single_polytrope(f)
!
!  06-sep-07/dintrans: coded a single polytrope of index mpoly0
!
!  Note: both entropy and density are initialized there (compared to layer_ss)
!
      use EquationOfState, only: eoscalc, get_gamma_etc
      use Gravity, only: gravz
      use SharedVariables, only: get_shared_variable
!
      real, contiguous, dimension(:,:,:,:), intent(inout) :: f
      real, dimension (nx) :: lnrho, TT
      real :: beta, zbot, ztop, TT0
      real, pointer :: gravx
      real :: gamma,gamma_m1,cp,cp1
!
      call get_gamma_etc(gamma,cp=cp); gamma_m1=gamma-1.; cp1=1./cp
!
!  beta is the (negative) temperature gradient
!  beta = (g/cp) 1./[(1-1/gamma)*(m+1)]
!
      if (lcylindrical_coords) then
        call get_shared_variable('gravx', gravx, caller='single_polytrope')
        beta=cp1*gamma/gamma_m1*gravx/(mpoly0+1)
      else
        beta=cp1*gamma/gamma_m1*gravz/(mpoly0+1)
        ztop=xyz1(3)
        zbot=xyz0(3)
      endif
      TT0=cs20/gamma_m1
!
!  Set initial condition (first in terms of TT, and then in terms of ss).
!
      do m=m1,m2
      do n=n1,n2
        if (lcylindrical_coords) then
          TT = TT0+beta*(rcyl_mn-r_ext)
        else
          TT = TT0+beta*(z(n)-ztop)
        endif
        lnrho=lnrho0+mpoly0*log(TT/TT0)

        call putlnrho(f(:,m,n,ilnrho),lnrho)
        call eoscalc(ilnrho_TT,lnrho,TT,ss=f(l1:l2,m,n,iss))
      enddo
      enddo
      cs2top=cs20
      if (lcylindrical_coords) then
        cs2bot=gamma_m1*(TT0+beta*(r_int-r_ext))
      else
        cs2bot=gamma_m1*(TT0+beta*(zbot-ztop))
      endif
!
    endsubroutine single_polytrope
!***********************************************************************
    subroutine read_hcond(nloc,ngrid,ipc,hcondtop,hcondbot)
!
!  Read radial profiles of hcond and glhc from an ascii-file.
!
!  11-jun-09/pjk: coded
!  19-mar-14/pjk: added reading z-dependent profiles
!  14-jan-20/MR: simplified
!
      integer,            intent(in) :: nloc,ngrid,ipc
      real,               intent(out):: hcondbot, hcondtop
!
      real, dimension(ngrid) :: tmp1,tmp2
      logical :: exist
      integer :: stat,offset

      if (.not.allocated(hcond_prof)) then
              hcond_prof_size = nloc
              !allocate(hcond_prof(nloc),dlnhcond_prof(nloc))
              allocate(hcond_prof(max_n),dlnhcond_prof(max_n))
      endif
!
!  Read hcond and glhc and write into an array.
!  If file is not found in run directory, search under trim(directory).
!
      inquire(file='hcond_glhc.dat',exist=exist)
      if (exist) then
        open(31,file='hcond_glhc.dat')
      else
        inquire(file=trim(directory)//'/hcond_glhc.ascii',exist=exist)
        if (exist) then
          open(31,file=trim(directory)//'/hcond_glhc.ascii')
        else
          call fatal_error('read_hcond','no input file "hcond_glhc.*"')
        endif
      endif
!
!  Read profiles.
!
      do n=1,ngrid
        read(31,*,iostat=stat) tmp1(n),tmp2(n)
        if (stat<0) exit
        if (ip<5) print*,'hcond, glhc: ',tmp1(n),tmp2(n)
      enddo
!
      close(31)
      if (rescale_hcond>0.) then
        tmp1=tmp1*rescale_hcond
        tmp2=tmp2*rescale_hcond
      endif
!
!  Assuming no ghost zones in hcond_glhc.dat.
!
      offset=nloc*ipc
      hcond_prof=tmp1(offset+1:offset+nloc)
      dlnhcond_prof=tmp2(offset+1:offset+nloc)/hcond_prof
!
      hcondbot=tmp1(1)
      hcondtop=tmp1(ngrid)

      FbotKbot=Fbot/hcondbot
      FtopKtop=Ftop/hcondtop
!
    endsubroutine read_hcond
!***********************************************************************
    subroutine fill_farray_pressure(f)
!
!  Fill f array with the pressure, to be able to calculate pressure gradient
!  directly from the pressure.
!
!  You need to open an auxiliary slot in f for this to work. Add the line
!
!  !  MAUX CONTRIBUTION 1
!
!  to the header of cparam.local.
!
!  18-feb-10/anders: coded
!
      use EquationOfState, only: eoscalc
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      if (lfpres_from_pressure) then
        do n=1,mz; do m=1,my
          call eoscalc(f,mx,pp=f(:,m,n,ippaux))
        enddo; enddo
      endif
!
    endsubroutine fill_farray_pressure
!***********************************************************************
    subroutine impose_energy_floor(f)
!
!  Impose a floor in minimum entropy.  Note that entropy_floor is
!  interpreted as minimum lnTT when pretend_lnTT is set true.
!
!  07-aug-11/ccyang: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      if (.not.lreference_state .and. entropy_floor /= impossible) &
        where(f(:,:,:,iss) < entropy_floor) f(:,:,:,iss) = entropy_floor
!
    endsubroutine impose_energy_floor
!***********************************************************************
    subroutine dynamical_thermal_diffusion(uc)
!
!  Dynamically set thermal diffusion coefficient given fixed mesh Reynolds number.
!
!  02-aug-11/ccyang: coded
!
!  Input Argument
!      uc - Characteristic velocity of the system.
!
      real, intent(in) :: uc
!
      if (chi_hyper3 /= 0.0) chi_hyper3 = pi5_1 * uc * dxmax**5/re_mesh
      if (dimensionality>0 .and. chi_hyper3_mesh /= 0.0) &
        chi_hyper3_mesh = pi5_1 * uc/re_mesh/sqrt(real(dimensionality))
!
    endsubroutine dynamical_thermal_diffusion
!***********************************************************************
    subroutine get_lnQ(lnTT,lnQ,delta_lnTT)
!
!  17-may-2015/piyali.chatterjee : copied from special/solar_corona.f90
!  input: lnTT in SI units
!  output: lnP  [p]=W/s * m^3
!
      use General, only: interpol_tabulated

      real, dimension (nx), intent(in) :: lnTT
      real, dimension (nx), intent(out) :: lnQ, delta_lnTT
!
      real, parameter, dimension (37) :: intlnT = (/ &
          8.74982, 8.86495, 8.98008, 9.09521, 9.21034, 9.44060, 9.67086, &
          9.90112, 10.1314, 10.2465, 10.3616, 10.5919, 10.8221, 11.0524, &
          11.2827, 11.5129, 11.7432, 11.9734, 12.2037, 12.4340, 12.6642, &
          12.8945, 13.1247, 13.3550, 13.5853, 13.8155, 14.0458, 14.2760, &
          14.5063, 14.6214, 14.7365, 14.8517, 14.9668, 15.1971, 15.4273, &
          15.6576,  69.0776 /)
      real, parameter, dimension (37) :: intlnQ = (/ &
          -93.9455, -91.1824, -88.5728, -86.1167, -83.8141, -81.6650, &
          -80.5905, -80.0532, -80.1837, -80.2067, -80.1837, -79.9765, &
          -79.6694, -79.2857, -79.0938, -79.1322, -79.4776, -79.4776, &
          -79.3471, -79.2934, -79.5159, -79.6618, -79.4776, -79.3778, &
          -79.4008, -79.5159, -79.7462, -80.1990, -80.9052, -81.3196, &
          -81.9874, -82.2023, -82.5093, -82.5477, -82.4172, -82.2637, &
          -0.66650 /)
      real, parameter, dimension(9) :: pars = (/ &
          2.12040e+00, 3.88284e-01, 2.02889e+00, 3.35665e-01, 6.34343e-01, &
          1.94052e-01, 2.54536e+00, 7.28306e-01, -2.40088e+01 /)
!
      integer ::  px, z_ref
      real :: pos, frac
!
        do px = 1, nx
          pos = interpol_tabulated (lnTT(px), intlnT)
          if (pos== impossible) call fatal_error('get_lnQ',"tabulated values in lnTT are invalid",.true.)
          if (pos==-impossible) call fatal_error('get_lnQ',"too few tabulated values in lnTT",.true.)
          z_ref = floor (pos)
          if (z_ref < 1) then
            lnQ(px) = -max_real
            delta_lnTT(px) = intlnT(2) - intlnT(1)
          else
            z_ref = min(z_ref,36)
            frac = pos - z_ref
            lnQ(px) = intlnQ(z_ref) * (1.0-frac) + intlnQ(z_ref+1) * frac
            delta_lnTT(px) = intlnT(z_ref+1) - intlnT(z_ref)
          endif
        enddo
!
    endsubroutine get_lnQ
!***********************************************************************
    subroutine pushpars2c(p_par)

    use Syscalls, only: copy_addr
    use General,  only: string_to_enum

    integer, parameter :: n_pars=500
    integer(KIND=ikind8), dimension(n_pars) :: p_par

    call copy_addr(chi,p_par(1))
    call copy_addr(nkramers,p_par(2))
    call copy_addr(hcond0_kramers,p_par(3))
    call copy_addr(hcond_Kconst,p_par(4))
    call copy_addr(chi_hyper3,p_par(5))
    call copy_addr(chi_t0,p_par(6))

    call copy_addr(lheatc_hyper3ss,p_par(11)) ! bool
    call copy_addr(lheatc_shock,p_par(12)) ! bool
    call copy_addr(chi_shock,p_par(13))

    call copy_addr(FbotKbot,p_par(14))
    call copy_addr(FtopKtop,p_par(15))

    call copy_addr(Fbot,p_par(16))
    call copy_addr(Ftop,p_par(17))
    call copy_addr(lheatc_chiconst,p_par(18)) ! bool
    call copy_addr(lheatc_kramers,p_par(19))  ! bool
    call copy_addr(pretend_lnTT,p_par(20))    ! bool

    call copy_addr(profz_cool,p_par(21))    ! (nz)
    call copy_addr(profz1_cool,p_par(22))   ! (nz)
    call copy_addr(profr_cool,p_par(23))    ! (nx)
    call copy_addr(profr1_cool,p_par(24))   ! (nx)
    call copy_addr(profr2_cool,p_par(25))   ! (nx)
    call copy_addr(profr_heat,p_par(26))    ! (nx)

    call copy_addr(lchit_total,p_par(27))   ! bool
    call copy_addr(chi_t,p_par(28))
    call copy_addr(lupw_ss,p_par(29))       ! bool

    call copy_addr(tt_floor,p_par(30))
    call copy_addr(widthss,p_par(31))
    call copy_addr(widthss_int,p_par(32))
    call copy_addr(widthss_ext,p_par(33))
    call copy_addr(luminosity,p_par(34))
    call copy_addr(wheat,p_par(35))
    call copy_addr(cool,p_par(36))
    call copy_addr(cool2,p_par(37))
    call copy_addr(wpres,p_par(38))
    call copy_addr(zcool,p_par(39))
    call copy_addr(zcool2,p_par(40))
    call copy_addr(rcool,p_par(41))
    call copy_addr(ppcool,p_par(42))
    call copy_addr(wcool,p_par(43))
    call copy_addr(wcool2,p_par(44))
    call copy_addr(cs2cool2,p_par(45))
    call copy_addr(cs2_int,p_par(46))
    call copy_addr(cs2_ext,p_par(47))
    call copy_addr(cool_int,p_par(48))
    call copy_addr(cool_ext,p_par(49))
    call copy_addr(chi_jump_shock,p_par(50))
    call copy_addr(xchi_shock,p_par(51))
    call copy_addr(widthchi_shock,p_par(52))
    call copy_addr(cs2cool,p_par(53))
    call copy_addr(chi_cspeed,p_par(54))
    call copy_addr(chi_shock2,p_par(55))
    call copy_addr(chi_t1,p_par(56))
    call copy_addr(chi_hyper3_mesh,p_par(57))
    call copy_addr(chi_rho,p_par(58))
    call copy_addr(kgperp,p_par(59))
    call copy_addr(kgpara,p_par(60))
    call copy_addr(tdown,p_par(61))
    call copy_addr(allp,p_par(62))
    call copy_addr(tt_powerlaw,p_par(63))
    call copy_addr(ss_const,p_par(64))
    call copy_addr(tau_ss_exterior,p_par(65))
    call copy_addr(t0,p_par(66))
    call copy_addr(ampl_imp_ss,p_par(67))
    call copy_addr(kz_ss,p_par(68))
    call copy_addr(cool_fac,p_par(69))
    call copy_addr(chib,p_par(70))
    call copy_addr(downflow_cs2cool_fac,p_par(71))
    call copy_addr(hcond0,p_par(72))
    call copy_addr(hcond1,p_par(73))
    call copy_addr(chit_prof1,p_par(74))
    call copy_addr(chit_prof2,p_par(75))
    call copy_addr(hcond2,p_par(76))
    call copy_addr(chit_aniso,p_par(77))
    call copy_addr(chit_fluct_prof1,p_par(78))
    call copy_addr(chit_fluct_prof2,p_par(79))
    call copy_addr(tau_cor,p_par(80))
    call copy_addr(tt_cor,p_par(81))
    call copy_addr(z_cor,p_par(82))
    call copy_addr(tauheat_buffer,p_par(83))
    call copy_addr(ttheat_buffer,p_par(84))
    call copy_addr(heat_gaussianz,p_par(85))
    call copy_addr(heat_gaussianz_sigma,p_par(86))
    call copy_addr(heat_gaussianblob,p_par(87))
    call copy_addr(heat_gaussianblob_sigma,p_par(88))
    call copy_addr(zheat_buffer,p_par(89))
    call copy_addr(dheat_buffer1,p_par(90))
    call copy_addr(heat_uniform,p_par(91))
    call copy_addr(cool_uniform,p_par(92))
    call copy_addr(cool_newton,p_par(93))
    call copy_addr(cool_rtv,p_par(94))
    call copy_addr(deltat_poleq,p_par(95))
    call copy_addr(r_bcz,p_par(96))
    call copy_addr(tau_cool,p_par(97))
    call copy_addr(ttref_cool,p_par(98))
    call copy_addr(tau_cool2,p_par(99))
    call copy_addr(tau_cool_ss,p_par(100))
    call copy_addr(tau_relax_ss,p_par(101))
    call copy_addr(xbot,p_par(102))
    call copy_addr(xtop,p_par(103))
    call copy_addr(pres_cutoff,p_par(104))
    call copy_addr(chimax_kramers,p_par(105))
    call copy_addr(chimin_kramers,p_par(106))
    call copy_addr(zheat_uniform_range,p_par(107))
    call copy_addr(peh_factor,p_par(108))
    call copy_addr(heat_ceiling,p_par(109))
    call copy_addr(pr_smag1,p_par(110))
    call copy_addr(nheat_rho,p_par(111))
    call copy_addr(nheat_tt,p_par(112))
    call copy_addr(ippaux,p_par(114)) ! int
    call copy_addr(cool_type,p_par(115)) ! int
    call copy_addr(lheatc_kprof,p_par(116)) ! bool
    call copy_addr(lheatc_kconst,p_par(117)) ! bool
    call copy_addr(lheatc_sfluct,p_par(118)) ! bool
    call copy_addr(lheatc_tensordiffusion,p_par(119)) ! bool
    call copy_addr(lheatc_spitzer,p_par(120)) ! bool
    call copy_addr(lheatc_hubeny,p_par(121)) ! bool
    call copy_addr(lheatc_sqrtrhochiconst,p_par(122)) ! bool
    call copy_addr(lheatc_smagorinsky,p_par(123)) ! bool
    call copy_addr(lheatc_chit,p_par(124)) ! bool
    call copy_addr(lheatc_corona,p_par(125)) ! bool
    call copy_addr(lheatc_chi_cspeed,p_par(126)) ! bool
    call copy_addr(lheatc_shock2,p_par(127)) ! bool
    call copy_addr(lheatc_hyper3ss_polar,p_par(128)) ! bool
    call copy_addr(lheatc_hyper3ss_aniso,p_par(129)) ! bool
    call copy_addr(lheatc_hyper3ss_mesh,p_par(130)) ! bool
    call copy_addr(lheatc_shock_profr,p_par(131)) ! bool
    call copy_addr(lcooling_general,p_par(132)) ! bool
    call copy_addr(lcooling_to_cs2cool,p_par(133)) ! bool
    call copy_addr(lcalc_ssmean,p_par(134)) ! bool
    call copy_addr(lcalc_ss_volaverage,p_par(135)) ! bool
    call copy_addr(lcalc_cs2mean,p_par(136)) ! bool
    call copy_addr(lcalc_cs2mz_mean,p_par(137)) ! bool
    call copy_addr(lcalc_ssmeanxy,p_par(138)) ! bool
    call copy_addr(lmultilayer,p_par(139)) ! bool
    call copy_addr(ladvection_entropy,p_par(140)) ! bool
    call copy_addr(lviscosity_heat,p_par(141)) ! bool
    call copy_addr(lhcond_global,p_par(142)) ! bool
    call copy_addr(lchit_aniso_simplified,p_par(143)) ! bool
    call copy_addr(lchit_mean,p_par(144)) ! bool
    call copy_addr(lchit_fluct,p_par(145)) ! bool
    call copy_addr(lfpres_from_pressure,p_par(146)) ! bool
    call copy_addr(lconvection_gravx,p_par(147)) ! bool
    call copy_addr(lread_hcond,p_par(148)) ! bool
    call copy_addr(ltau_cool_variable,p_par(149)) ! bool
    call copy_addr(lprestellar_cool_iso,p_par(150)) ! bool
    call copy_addr(lphotoelectric_heating,p_par(151)) ! bool
    call copy_addr(lphotoelectric_heating_radius,p_par(152)) ! bool
    call copy_addr(lborder_heat_variable,p_par(153)) ! bool
    call copy_addr(lchromospheric_cooling,p_par(154)) ! bool
    call copy_addr(lchi_shock_density_dep,p_par(155)) ! bool
    call copy_addr(lhcond0_density_dep,p_par(156)) ! bool
    call copy_addr(lenergy_slope_limited,p_par(157)) ! bool
    call copy_addr(limpose_heat_ceiling,p_par(158)) ! bool
    call copy_addr(lthdiff_hmax,p_par(159)) ! bool
    call copy_addr(lrhs_max,p_par(160)) ! bool
    call copy_addr(lchit_not,p_par(161)) ! bool
    call copy_addr(lss_running_aver,p_par(162)) ! bool
    call copy_addr(lchi_t1_noprof,p_par(163)) ! bool
    call copy_addr(lheat_cool_gravz,p_par(164)) ! bool
    call copy_addr(idiag_tauhmin,p_par(165)) ! int
    call copy_addr(idiag_dth,p_par(166)) ! int
    call copy_addr(lcalc_heat_cool,p_par(167)) ! bool
    call copy_addr(tau1_cool,p_par(168))
    call copy_addr(rho01,p_par(169))
    call copy_addr(chi_hyper3_aniso,p_par(170)) ! real3
    call copy_addr(grads0_imposed,p_par(171)) ! real3
    call copy_addr(heat_gaussianblob_r0,p_par(172)) ! real3
    call copy_addr(ss_volaverage,p_par(173)) ! (1)
    call copy_addr(ss_mz,p_par(174)) ! (mz)
    call copy_addr(chit_aniso_prof,p_par(175)) ! (nx)
    call copy_addr(dchit_aniso_prof,p_par(176)) ! (nx)
    call copy_addr(cs2mz,p_par(178)) ! (mz)
    call copy_addr(gssmz,p_par(179)) ! (mz) (3)
    call copy_addr(gssmx,p_par(182)) ! (nx) (3)
    call copy_addr(cs2mx,p_par(183)) ! (nx)
    call copy_addr(cs2mxy,p_par(185)) ! (nx) (my)
    call copy_addr(ssmxy,p_par(186)) ! (nx) (my)
    call copy_addr(cs2cool_x,p_par(187)) ! (nx)
    call copy_addr(profz_heat,p_par(188)) ! (nz)
    call copy_addr(profx_heat,p_par(189)) ! (nx)
    call copy_addr(prof_lnt,p_par(190)) ! (prof_nz)
    call copy_addr(prof_z,p_par(191)) ! (prof_nz)
    call string_to_enum(enum_cooling_profile,cooling_profile)
    call copy_addr(enum_cooling_profile,p_par(192)) ! int
    call string_to_enum(enum_cooltype,cooltype)
    call copy_addr(enum_cooltype,p_par(193)) ! int
    call string_to_enum(enum_heattype,heattype)
    call copy_addr(enum_heattype,p_par(194)) ! int
    call string_to_enum(enum_borderss,borderss)
    call copy_addr(enum_borderss,p_par(195)) ! int

    call copy_addr(hcond_prof_size,p_par(414)) ! int
    call copy_addr(chit_prof_size,p_par(415)) ! int
    call copy_addr(chit_prof_fluct_stored_size,p_par(416)) ! int

    call copy_addr(lambda_const,p_par(417))
    call copy_addr(amp_patch,p_par(418))
    call copy_addr(coolfac,p_par(419))
    call copy_addr(lcooling_patches,p_par(420)) ! bool

    if (allocated(hcond_prof)) call copy_addr(hcond_prof,p_par(456)) ! (max_n)
    if (allocated(dlnhcond_prof)) call copy_addr(dlnhcond_prof,p_par(457)) ! (max_n)
    if (allocated(chit_prof_stored)) call copy_addr(chit_prof_stored,p_par(458)) ! (max_n)
    if (allocated(dchit_prof_stored)) call copy_addr(dchit_prof_stored,p_par(460)) ! (max_n)
    if (allocated(chit_prof_fluct_stored)) call copy_addr(chit_prof_fluct_stored,p_par(459)) ! (max_n)
    if (allocated(dchit_prof_fluct_stored)) call copy_addr(dchit_prof_fluct_stored,p_par(461)) ! (max_n)
    call copy_addr(w_sldchar_ene,p_par(462))
    call copy_addr(h_sld_ene,p_par(463)) ! real dconst
    call copy_addr(nlf_sld_ene,p_par(464)) ! real dconst
    call copy_addr(hcondxbot,p_par(465))
    call copy_addr(hcondxtop,p_par(466))
    call copy_addr(pp_cool,p_par(467))
    call copy_addr(tau_cool_pp,p_par(468))
    call copy_addr(lsld_char_cslimit,p_par(469)) ! bool
    call copy_addr(w_sldchar_ene2,p_par(470))
    call copy_addr(lsld_char_wprofr,p_par(471)) ! bool
    call copy_addr(w_sldchar_ene_r0,p_par(472))
    call copy_addr(w_sldchar_ene_p,p_par(473))
    call copy_addr(lsld_char_rholimit,p_par(474)) ! bool
    call string_to_enum(enum_div_sld_ene,div_sld_ene)
    call copy_addr(enum_div_sld_ene,p_par(475)) ! int
    call copy_addr(rheat,p_par(476))
    call copy_addr(heat_int,p_par(477))
    call copy_addr(coef_cs2,p_par(478)) ! (9)
    call copy_addr(lsmooth_ss_run_aver,p_par(479)) ! bool
    call copy_addr(lcool_prof_as_var,p_par(480)) ! bool
    call copy_addr(fact_wsld,p_par(481)) ! (mx)
    call copy_addr(w_sldrat2,p_par(482))
    call copy_addr(hcondzbot,p_par(483))
    call copy_addr(hcondztop,p_par(484))
    call copy_addr(cool_prof_z_from_file,p_par(485)) ! (nz)
    call copy_addr(dhcond0_kramers,p_par(486))
    call copy_addr(tstart_kramers,p_par(487))
    call copy_addr(tau_kramers,p_par(488))

    call keep_compiler_quiet(nsmooth_kramers)
    call keep_compiler_quiet(patch_fac)
    call keep_compiler_quiet(thermal_background)
    call keep_compiler_quiet(thermal_scaling)

    endsubroutine pushpars2c
!***********************************************************************
!********************************************************************
!********************************************************************
!************        DO NOT DELETE THE FOLLOWING        *************
!********************************************************************
!**  This is an automatically generated include file that creates  **
!**  copies dummy routines from nospecial.f90 for any Special      **
!**  routines not implemented in this file                         **
!**                                                                **
    include 'energy_dummies.inc'
!***********************************************************************
endmodule Energy
