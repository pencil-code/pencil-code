! $Id$
!
!  This module takes care of everything related to dust density.
!
!** AUTOMATIC CPARAM.INC GENERATION ****************************
! Declare (for generation of cparam.inc) the number of f array
! variables and auxiliary variables added by this module
!
! CPARAM logical, parameter :: ldustdensity = .true.
!
! MVAR CONTRIBUTION 1
! MAUX CONTRIBUTION 0
!
! PENCILS PROVIDED glnnd(3,ndustspec); gmi(3,ndustspec); gmd(3,ndustspec)
! PENCILS PROVIDED gnd(3,ndustspec); grhod(3,ndustspec)
! PENCILS PROVIDED ad(ndustspec); md(ndustspec); mi(ndustspec); nd(ndustspec)
! PENCILS PROVIDED rhod(ndustspec); rhod1(ndustspec); epsd(ndustspec)
! PENCILS PROVIDED udgmi(ndustspec); udgmd(ndustspec); udglnnd(ndustspec)
! PENCILS PROVIDED udgnd(ndustspec); glnnd2(ndustspec)
! PENCILS PROVIDED sdglnnd(3,ndustspec); del2nd(ndustspec); del2rhod(ndustspec)
! PENCILS PROVIDED del6nd(ndustspec); del2md(ndustspec)
! PENCILS PROVIDED del2mi(ndustspec); del6lnnd(ndustspec)
! PENCILS PROVIDED gndglnrho(ndustspec); glnndglnrho(ndustspec)
! PENCILS PROVIDED udrop(3,ndustspec); udropgnd(ndustspec)
! PENCILS PROVIDED fcloud; ccondens; ppwater; ppsat
! PENCILS PROVIDED ppsf(ndustspec); mu1; udropav(3)
! PENCILS PROVIDED glnrhod(3,ndustspec);
! PENCILS PROVIDED rhodsum; rhodsum1; grhodsum(3); glnrhodsum(3)
!
!***************************************************************
module Dustdensity
!
  use Cdata
  use Dustvelocity, only: nd0,rhod0,ldustcoagulation,ldustcondensation,dust_binning,&
                          rhods, surfd, mdplus, mdminus,&
                          ad, adminus,adplus, scolld, ustcst, tausd,&
                          unit_md, dust_chemistry, mumon, mmon, md

  use Quiet
  use Messages
  use EquationOfState, only: getmu
!
  implicit none
!
  include 'dustdensity.h'
  include 'eos_params.h'
!
  integer, parameter :: ndiffd_max=4, mmom=24  !(largest possible moment)
!  integer, parameter :: ndustspec0=10 !8
!  real, dimension(mx,my,mz,ndustspec,ndustspec0), SAVE :: nd_full
  real, dimension(nx,ndustspec,ndustspec0) :: ppsf_full
  !real, dimension(nx,ndustspec,ndustspec0) :: dndr_full
!  real, dimension(ndustspec0)  :: Ntot_i
  real, dimension(nx,ndustspec,ndustspec) :: dkern
  !$omp threadprivate(dkern)
  real, dimension(ndustspec,ndustspec0) :: init_distr_ki
  !real, dimension(ndustspec0) :: BB=0.
  real, dimension(ndustspec) :: dsize,init_distr2,amplnd_rel=0.
  real, dimension(ndustspec) :: diffnd_ndustspec,mi
  real, dimension(mx,ndustspec) :: init_distr
  real, dimension(0:5) :: coeff_smooth=0.0
  real, dimension (3) :: diffnd_anisotropic=0.0
  real :: diffnd_exponent=0.0, adref_diffnd=0.0
  real :: diffnd=0.0, diffnd_hyper3=0.0, diffnd_hyper3_mesh=5.0, diffnd_shock=0.0
  real :: diffmd=0.0, diffmi=0.0, ndmin_for_mdvar=0.0
  real :: nd_const=1.0, dkern_cst=0.0, eps_dtog=0.0, Sigmad=1.0
  real :: mdave0=1.0, adpeak=5.0e-4, supsatfac=1.0
  real :: amplnd=1.0, kx_nd=1.0, ky_nd=1.0, kz_nd=1.0, widthnd=1.0
  real :: radius_nd=1.0, xblob_nd=0.0, yblob_nd=0.0, zblob_nd=0.0
  real :: Hnd=1.0, Hepsd=1.0, phase_nd=0.0, Ri0=1.0, eps1=0.5
  real :: z0_smooth=0.0, z1_smooth=0.0, epsz1_smooth=0.0
  real :: deltavd_imposed=0.0
  !TP: Made these parameter variable since they are always zero.
  !    is deltavd_turbu deprecated?
      
  real, parameter :: ueta=0.0,teta=0.0,ul0=0.0, tl0=0.0
  real, parameter :: tl01=tl0/(tl0+tini),teta1=teta/(teta+tini)
  real :: rho_w=1.0, Dwater=22.0784e-2
  real :: deltavd_const=1.
! real :: delta=1.2, delta0=1.2
  real :: Rgas=8.31e7
  real :: Rgas_unit_sys, m_w=18.
  real :: AA=0.66e-4,  Ntot=1., dt_substep=2e-7
  real :: nd_reuni=0.,init_x1=0., init_x2=0., a0=0., a1=0.
  real :: dndfac_sum, dndfac_sum2, momcons_sum_x, momcons_sum_y, momcons_sum_z
  real :: momcons_term_frac=1.
  integer :: iglobal_nd=0
  integer :: spot_number=1
  character (len=labellen), dimension (ninit) :: initnd='nothing'
  character (len=labellen), dimension (ndiffd_max) :: idiffd=''
  character (len=labellen) :: bordernd='nothing'
  character (len=labellen) :: advec_ddensity='normal'
  character (len=labellen) :: diffnd_law='const'
  character (len=labellen) :: self_collisions='nothing'
  logical :: ludstickmax=.false., lno_deltavd=.false., ldustnucleation=.false.
  logical :: lcalcdkern=.true., lkeepinitnd=.false., ldustcontinuity=.true.
  logical :: ldustnulling=.false., lupw_ndmdmi=.false.
  logical :: ldeltavd_thermal=.false., ldeltavd_turbulent=.false.,ldeltavd_turbulent_ormel=.false.
  logical :: ldust_cdtc=.false.
  logical :: ldiffd_simplified=.false., ldiffd_dusttogasratio=.false.
  logical :: ldiffd_hyper3=.false., ldiffd_hyper3lnnd=.false.
  logical :: ldiffd_hyper3_polar=.false.,ldiffd_shock=.false.
  logical :: ldiffd_hyper3_mesh=.false.
  logical :: ldiffd_simpl_anisotropic=.false.
  logical :: latm_chemistry=.false., lsubstep=.false.
  logical :: lresetuniform_dustdensity=.false.
  logical :: lnoaerosol=.false., lnocondens_term=.false.
  logical :: reinitialize_nd=.false., ldustcondensation_simplified=.false.
  logical :: lsemi_chemistry=.false., lradius_binning=.false.
  logical :: lzero_upper_kern=.false., ldustcoagulation_simplified=.false.
  logical :: lself_collisions=.false.,lmice=.false.
  logical :: llog10_for_admom_above10=.true., lmomcons=.false., lmomconsb=.false.
  logical :: lmomcons2=.false., lmomcons3=.false., lmomcons3b=.false.
  logical :: lkernel_mean=.false., lpiecewise_constant_kernel=.false.
  logical :: lfree_molecule=.false., lcondensing_species=.false.
  integer :: iadvec_ddensity=0
  logical, pointer :: llin_radiusbins, llog_massbins
  real, pointer :: deltamd, dustbin_width
  real    :: dustdensity_floor=-1, Kern_min=0., Kern_max=0.
  real    :: G_condensparam=0., supsatratio_given=0., supsatratio_given0=0.
  real    :: supsatratio_omega=0., self_collision_factor=1.
  real    :: dlnmd, dlnad, GS_condensparam, GS_condensparam0, rotat_position=0.
  real    :: r_lucky=0., r_collected=0., f_lucky=0.
  real :: tstart_droplet_coagulation=impossible
  real :: nd0_luck=0.
  character(len=30) :: coala_kernel="k_cross_section"
  integer :: coala_order=0
  integer :: coala_Q=15
  real :: alpha_turb=impossible
  real :: coeff_pl=impossible
  real :: dtg0=impossible
  real :: scut=impossible
  namelist /dustdensity_init_pars/ &
      rhod0, initnd, eps_dtog, nd_const, dkern_cst, nd0,  mdave0, Hnd, &
      adpeak, amplnd, amplnd_rel, phase_nd, kx_nd, ky_nd, kz_nd, &
      widthnd, Hepsd, Sigmad, &
      radius_nd, xblob_nd, yblob_nd, zblob_nd, &
      lcalcdkern, supsatfac, lkeepinitnd, ldustcontinuity, lupw_ndmdmi, &
      ldeltavd_thermal, ldeltavd_turbulent, ldustdensity_log, Ri0, &
      ldeltavd_turbulent_ormel,&
      coeff_smooth, z0_smooth, z1_smooth, epsz1_smooth, deltavd_imposed, &
      latm_chemistry, spot_number, lnoaerosol, &
      lmdvar, lmice, ldcore, ndmin_for_mdvar, &
      lnocondens_term, Kern_min, &
      advec_ddensity, dustdensity_floor, init_x1, init_x2, lsubstep, a0, a1, &
      ldustcondensation_simplified, ldustcoagulation_simplified,lradius_binning, &
      lzero_upper_kern, rotat_position, dt_substep, &
      r_lucky, r_collected, f_lucky, nd0_luck, ldustnucleation,coeff_pl,dtg0,scut
!
  namelist /dustdensity_run_pars/ &
      rhod0, diffnd, diffnd_hyper3, diffnd_hyper3_mesh, diffmd, diffmi, lno_deltavd, initnd, &
      lcalcdkern, supsatfac, ldustcontinuity, ldustnulling, ludstickmax, &
      ldust_cdtc, idiffd, lupw_ndmdmi, deltavd_imposed, deltavd_const, &
      diffnd_shock,lresetuniform_dustdensity,nd_reuni, lnoaerosol, &
      lnocondens_term,advec_ddensity, bordernd, dustdensity_floor, &
      diffnd_anisotropic,reinitialize_nd, &
      diffnd_law, diffnd_exponent, adref_diffnd, &
      G_condensparam, supsatratio_given, supsatratio_given0, &
      supsatratio_omega, ndmin_for_mdvar, &
      self_collisions, self_collision_factor, &
      lsemi_chemistry, lradius_binning, dkern_cst, lzero_upper_kern, &
      llog10_for_admom_above10,lmomcons, lmomconsb, lmomcons2, lmomcons3, lmomcons3b, &
      lkernel_mean, lpiecewise_constant_kernel, momcons_term_frac, &
      tstart_droplet_coagulation, lfree_molecule, ldustnucleation, &
      alpha_turb
!
  integer :: idiag_KKm=0     ! DIAG_DOC: $\sum {\cal T}_k^{\rm coag}$
  integer :: idiag_KK2m=0    ! DIAG_DOC: $\sum {\cal T}_k^{\rm coag}$
  integer :: idiag_MMxm=0    ! DIAG_DOC: $\sum {\cal M}^x_{k,{\rm coag}}$
  integer :: idiag_MMym=0    ! DIAG_DOC: $\sum {\cal M}^y_{k,{\rm coag}}$
  integer :: idiag_MMzm=0    ! DIAG_DOC: $\sum {\cal M}^z_{k,{\rm coag}}$
  integer :: idiag_ndmt=0,idiag_rhodmt=0,idiag_rhoimt=0
  integer :: idiag_ssrm=0,idiag_ssrmax=0,idiag_adm=0,idiag_mdmtot=0
  integer :: idiag_rhodmxy=0, idiag_ndmxy=0
  integer, dimension(ndustspec) :: idiag_mdm=0
  integer, dimension(ndustspec) :: idiag_ndm=0,idiag_ndmin=0,idiag_ndmax=0
  integer, dimension(ndustspec) :: idiag_nd2m=0,idiag_rhodm=0,idiag_epsdrms=0
  integer, dimension(ndustspec) :: idiag_epsdm=0,idiag_epsdmax=0,idiag_epsdmin=0
  integer, dimension(ndustspec) :: idiag_ndmx=0,idiag_rhodmz=0,idiag_ndmz=0
  integer, dimension(ndustspec) :: idiag_rhodmin=0,idiag_rhodmax=0
  integer, dimension(ndustspec) :: idiag_divud2m=0
  integer, dimension(0:mmom)    :: idiag_rmom=0, idiag_admom=0
!
! Data for read-in kernel.
!
  real, dimension(ndustspec,ndustspec) :: kernel_mean
  real, dimension(ndustspec) :: radius 
!
  real, dimension(:), pointer :: beta_glnrho_scaled
  real :: gamma
!
  real :: dustdensity_floor_log
  real, pointer :: rhograin
!
! For strings to enums
!
  integer :: enum_self_collisions = 0
  integer :: enum_bordernd = 0
  real :: rhodust_floor = 1e-30
  
  contains
!***********************************************************************
    subroutine register_dustdensity
!
!  Initialise variables which should know that we solve the
!  compressible hydro equations: ind; increase nvar accordingly.
!
!   4-jun-02/axel: adapted from hydro
!
      use FArrayManager, only: farray_register_pde, farray_index_append, farray_register_auxiliary
      use General, only: itoa
      use SharedVariables, only: put_shared_variable
!
      integer :: k, i, ind_tmp
!
!  Set ind to consecutive numbers nvar+1, nvar+2, ..., nvar+ndustspec.
!
      call farray_register_pde('nd',ind_tmp,array=ndustspec)
      do k=1,ndustspec
        ind(k) = ind_tmp + k-1
      enddo
      call farray_index_append('nnd',ndustspec)
!
!  Register dust mass.
!
      if (lmdvar) then
        call farray_register_pde('md',ind_tmp,array=ndustspec)
        do k=1,ndustspec
          imd(k) = ind_tmp + k-1
        enddo
        call farray_index_append('nmd',ndustspec)
      endif
!
!  Register ice mass.
!
      if (lmice) then
        call farray_register_pde('mi',ind_tmp,array=ndustspec)
        do k=1,ndustspec
          imi(k) = ind_tmp + k-1  
        enddo
        call farray_index_append('nmi',ndustspec)
      endif
!
!  Register dust core distribution.
!
      if (ldcore) then
!
!  Is this executed in all cases? Why ndustspec0 here?
!
        call farray_register_pde('dc',ind_tmp,array=ndustspec*ndustspec0)
        do k=1,ndustspec
          idc(k) = ind_tmp + (k-1)*ndustspec0
          do i=1,ndustspec0
            idcj(k,i) = idc(k) + i-1
          enddo
        enddo
        call farray_index_append('ndc',ndustspec)
!
      endif
!
      if (ldustnucleation) then
        call farray_register_auxiliary('nucl_rmin',inucl,communicated=.false.)
        call farray_register_auxiliary('nucl_rate',inucrate,communicated=.false.)
        call farray_register_auxiliary('supersat',isupsat,communicated=.false.)
      endif     
      !
      !  Shared variables
      !
      if (lchemistry) then
        call put_shared_variable('ldustnucleation',ldustnucleation)
!
        if (dust_chemistry == "condensing_species") lcondensing_species=.true.
        call put_shared_variable('lcondensing_species',lcondensing_species,caller='register_particles_radius')
      endif

!
!  Identify version number (generated automatically by CVS).
!
      call svn_id( &
          "$Id$")
!
    endsubroutine register_dustdensity
!***********************************************************************
    subroutine initialize_dustdensity(f)
!
!  Perform any post-parameter-read initialization i.e. calculate derived
!  parameters.
!
!  24-nov-02/tony: coded
!
      use EquationOfState, only: get_gamma_etc
      use SharedVariables, only: get_shared_variable
      use BorderProfiles, only: request_border_driving
      use FArrayManager, only: farray_register_global
      use General, only: spline_integral, itoa
      use Mpicomm, only: mpibcast
      use Special, only: set_init_parameters
      use Coala, only: initialize_coala
!
      real, contiguous,dimension(:,:,:,:) :: f

!      real, dimension (ndustspec) :: Ntot_tmp!, lnds
      integer :: i,j,k,row,col
!      real :: ddsize, ddsize0
      logical :: lnothing
!
      call get_shared_variable('beta_glnrho_scaled',beta_glnrho_scaled, caller='initialize_dustdensity')
      call get_shared_variable('rhograin',rhograin,default_val=impossible)
      call get_gamma_etc(gamma)
!
!  Need deltamd for computing the radius differential in dustdensity.
!
      call get_shared_variable('deltamd',deltamd)
      if (ldustvelocity) then
        call get_shared_variable('dustbin_width',dustbin_width)
        call get_shared_variable('llin_radiusbins',llin_radiusbins)
        call get_shared_variable('llog_massbins',llog_massbins)
        if (llin_radiusbins.and..not.lradius_binning) call fatal_error('initialize_dustdensity', &
                'must not use llin_radiusbins=T with lradius_binning=F')
      endif

      if ((latm_chemistry .or. lsemi_chemistry).and. ndustspec<3) &
        call fatal_error('initialize_dustdensity', 'Number of dust species < 3')
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!NB:  this part destroys latm_chemistry case
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      if (.not. latm_chemistry) then
!
!  Differential for integration is ad*dln(ad). Prepare here dln(ad) factor.
!  This assumes constant logarithmic binning.
!
        dlnmd=alog(deltamd)
        dlnad=alog(deltamd)/3.
!
!  Compute A=G*S and A0=G*S0 (for constant offset in oscillatory experiments)
!
        GS_condensparam=G_condensparam*supsatratio_given
        GS_condensparam0=G_condensparam*supsatratio_given0

      endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!  Other preparations.
!
      if (lroot) print*, 'initialize_dustdensity: ldustcoagulation,ldustcondensation =', &
                         ldustcoagulation,ldustcondensation
!          
      if (lroot) print*, 'initialize_dustdensity: '// &
          'ldustcoagulation_simplified,ldustcondensation_simplified =', &
          ldustcoagulation_simplified,ldustcondensation_simplified
!
      if (.not. ldustvelocity) call copy_bcs_dust_short
!
!  Set ilnnd equal to ind if we are considering non-logarithmic density.
!
      if (ldustdensity_log) ilnnd=ind
      if (ldustdensity_log .and. ldcore) then
          ilndc=idc; ilndcj= idcj
      endif
!
      if (ldustcondensation) then
        if (.not. lchemistry .and. .not. lpscalar .and. .not. ldustcondensation_simplified) &
            call fatal_error('initialize_dustdensity','Dust growth only works with pscalar')
      endif
!
!  Reinitialize dustdensity
!  'all_to_first' = reninitialize heavier particles to lightest one.
!
      if (reinitialize_nd) then
        do j=1,ninit
          select case (initnd(j))
          case ('old'); f(:,:,:,ind)=0.; call init_nd(f)
          case ('zero8'); f(:,:,:,ind(1):ind(min(ndustspec,8)))=0.
          case ('lognormal'); call initnd_lognormal(f,.true.)
          case ('firsttwo'); f(:,:,:,ind) = 0.; f(:,:,:,ind(1:min(ndustspec,2))) = nd0/2.
          case ('all_to_first'); do k=2,ndustspec; f(:,:,:,ind(k))=f(:,:,:,ind(1)); enddo
          endselect
        enddo
      endif
!
!  Reinitializing dustdensity 
!  NILS: This could probably be removed since one now can use the
!  NILS: reinitialization instead.
!
      if (lresetuniform_dustdensity) then
        if (lroot) print*, 'resetting dust density to uniform value=',nd_reuni
        f(:,:,:,ind) = f(:,:,:,ind) + nd_reuni
      endif
!
! choosing the advection scheme
!
      if (lupw_ndmdmi) advec_ddensity='upwind'
!
      select case(advec_ddensity)
      case('normal')
        if (lroot) print*, 'advec_ddensity: plain vanilla scheme'
        iadvec_ddensity=0
      case('upwind')
        if (lroot) print*, 'advec_ddensity: using upwinding'
        iadvec_ddensity=1
      case('kurganov-tadmore')
        if (lroot) print*, 'advec_ddensity: using Kurganov-Tadmore scheme'
        iadvec_ddensity=2
      case default
        call fatal_error('initialize_dustdensity','no such advection: '//trim(advec_ddensity))
      endselect
!
!  Special coagulation equation test cases require initialization of kernel.
!  These are all special cases and not relevant to production runs.
!
      do j=1,ninit
        select case (initnd(j))
!
        case ('kernel_cst')
          dkern(:,:,:) = dkern_cst
          lcalcdkern = .false.
!
        case ('kernel_lin')
          do i=1,ndustspec; do k=1,ndustspec
            dkern(:,i,k) = dkern_cst*(md(i)+md(k))
          enddo; enddo
          lcalcdkern = .false.
!
        case ('kernel_mult')
          do i=1,ndustspec; do k=1,ndustspec
            dkern(:,i,k) = dkern_cst*(md(i)*md(k))
          enddo; enddo
          lcalcdkern = .false.
!
        case ('kernel_size_diff')
          do i=1,ndustspec; do k=1,ndustspec
            dkern(:,i,k) = dkern_cst*abs(md(i)**.333333-md(k)*.333333)
          enddo; enddo
          lcalcdkern = .false.
!
        case ('kernel_piecewise_lin')
          do i=1,ndustspec; do k=1,ndustspec
            dkern(:,i,k) = dkern_cst*max((md(i)+md(k))*abs(md(i)-md(k)),Kern_min)
          enddo; enddo
          lcalcdkern = .false.
!
        endselect
      enddo
!
!  If nothing special is done, we will start to loose mass when the
!  larger particles reach the upper boundary. Set lzero_upper_kern=T
!  to make sure that no particles leave the upper boundary, and hence
!  that no mass is lost.
!
      if (lzero_upper_kern) then
        dkern(:,ndustspec,:)=0.
        dkern(:,:,ndustspec)=0.
      endif
!
!  compute maximum value of the kernel
!
      if (ldust_cdtc) then
        Kern_max=maxval(dkern)
        if (lroot) print*,'Kern_max=',Kern_max
      endif
!
!  Choice of different diffusion laws
!
      select case (diffnd_law)
      case ('const')
        diffnd_ndustspec=diffnd
      case ('ad_exponential')
        diffnd_ndustspec=diffnd*(ad/adref_diffnd)**diffnd_exponent
      case default
        call fatal_error('initialize_dustdensity','no such diffnd_law: '//trim(diffnd_law))
      endselect
      if (lroot .and. ip<14) print*, 'initialize_dustdensity: diffnd_ndustspec=',diffnd_ndustspec
!
!  check for self-collisions
!
      if (self_collisions=='nothing') then
        lself_collisions=.false.
      else
        lself_collisions=.true.
      endif
!
!  Initialize dust diffusion.
!
      ldiffd_simplified=.false.
      ldiffd_dusttogasratio=.false.
      ldiffd_hyper3=.false.
      ldiffd_hyper3_polar=.false.
      ldiffd_hyper3_mesh=.false.
      ldiffd_shock=.false.
      ldiffd_simpl_anisotropic=.false.
!
      lnothing=.false.
!
      do i=1,ndiffd_max
        select case (idiffd(i))
        case ('simplified')
          if (lroot) print*,'dust diffusion: div(D*grad(nd))'
          ldiffd_simplified=.true.
        case ('simplified-anisotropic')
          if (lroot) print*,'dust diffusion: [div(DT*grad(nd))]'
          ldiffd_simpl_anisotropic=.true.
        case ('dust-to-gas-ratio')
          if (lroot) print*,'dust diffusion: div(D*rho*grad(nd/rho))'
          ldiffd_dusttogasratio=.true.
        case ('hyper3')
          if (lroot) print*,'dust diffusion: (d^6/dx^6+d^6/dy^6+d^6/dz^6)nd'
          ldiffd_hyper3=.true.
        case ('hyper3_cyl','hyper3-cyl','hyper3_sph','hyper3-sph')
          if (lroot) print*,'diffusion: Dhyper/pi^4 *(Delta(nd))^6/Deltaq^2'
          ldiffd_hyper3_polar=.true.
       case ('hyper3_mesh','hyper3-mesh')
          if (lroot) print*,'diffusion: mesh hyperdiffusion'
          ldiffd_hyper3_mesh=.true.
        case ('hyper3lnnd')
          if (.not.ldustdensity_log) then
            call warning('initialize_dustdensity', &
                         'idiffd="hyper3lnnd" not available for non-logarithmic dust density')
          else
            if (lroot) print*,'dust diffusion: (d^6/dx^6+d^6/dy^6+d^6/dz^6)lnnd'
          endif
          ldiffd_hyper3lnnd=.true.
        case ('shock')
          if (lroot) print*,'dust diffusion: div(Dshock*grad(nd))'
          ldiffd_shock=.true.
        case ('')
          if (lroot .and. (.not. lnothing)) print*,'dust diffusion: nothing'
        case default
          call fatal_error('initialize_dustdensity','no such idiffd('// &
                           trim(itoa(i))//'): '//trim(idiffd(i)))
        endselect
        lnothing=.true.
      enddo
!
      if ((ldiffd_simplified .or. ldiffd_dusttogasratio) .and. diffnd==0.0) then
        call warning('initialize_dustdensity','dust diffusion coefficient diffnd is zero')
        ldiffd_simplified=.false.
        ldiffd_dusttogasratio=.false.
      endif
      if ( (ldiffd_hyper3.or.ldiffd_hyper3lnnd) .and. diffnd_hyper3==0.0) then
        call warning('initialize_dustdensity','dust diffusion coefficient diffnd_hyper3 is zero')
        ldiffd_hyper3=.false.
        ldiffd_hyper3lnnd=.false.
      endif
      if ( ldiffd_shock .and. diffnd_shock==0.0) then
        call warning('initialize_dustdensity','dust diffusion coefficient diffnd_shock is zero')
        ldiffd_shock=.false.
      endif
!
!  Hyperdiffusion only works with (not log) density.
!
      if (ldiffd_hyper3 .and. ldustdensity_log) then
        if (lroot) print*,"initialize_dustdensity: Creating global array for nd to use hyperdiffusion"
        call farray_register_global('nd',iglobal_nd)
      endif
!
!  Filling the array containing the dust size
!  if the maximum size (dsize_max) of the dust grain is nonzero.
!  The default is ad and special modules can override this
!
!      if (latm_chemistry) then
        dsize=ad
        if (lspecial) then
          call set_init_parameters(Ntot,dsize,init_distr,init_distr2)
        endif

        init_distr_ki=0.
!          if (ndustspec>4) then
!            Ntot_tmp=spline_integral(dsize,init_distr)
!           Ntot=Ntot_tmp(ndustspec)
!          endif
!
!        if (ldcore) then
!            print*,'delta0',delta0, delta
!          do i=1,ndustspec0; do k=1,ndustspec
!            init_distr_ki(k,i)=maxval(init_distr(:,k))/ndustspec0
!          enddo
!!            Ntot_i(i)=Ntot/ndustspec0
!            print*,'Ntot_i', Ntot_i(i),i
!          enddo
!            print*,'N total= ', Ntot
!        endif
!      endif
!  calculate universal gas constant based on Boltzmann constant
!  and the proton mass
!
      if (unit_system == 'cgs') then
        Rgas_unit_sys = real(k_B_cgs/m_u_cgs)
!        Rgas=Rgas_unit_sys/unit_energy
      else
        call fatal_error('initialize_dustdensity','module works only with cgs units')
      endif

      if (ldustcoagulation.and.lradius_binning.and..not.lmdvar.and..not. lcoala) &
        call fatal_error('initialize_dustdensity', &
                         'coagulation with lradius_binning=T is not working well') 
!
!24-Oct-16: Xiangyu added reading of mean kernel for Smoluchowski equation
!
      if (ldustcoagulation.and.lkernel_mean) then
!
        if (lroot) then
          open(unit=12, file="radius.txt")
!
!  read corresponding radius
!
          do row = 1,ndustspec
            read(12,*) radius(row)
          enddo
          close(12)
!
!  read kernel 
!
          open(unit=13, file="kernel_mean.txt")
          do row = 1,ndustspec
            read(13,*) (kernel_mean(row,col),col=1,ndustspec)
          enddo
          close(13)
        endif

        call mpibcast(radius,ndustspec)
        call mpibcast(kernel_mean,(/ndustspec,ndustspec/))

      endif

      if (dust_chemistry=='pscalar'.and..not.(lpscalar_nolog.or.lpscalar)) &
          call fatal_error("dustdensity","pscalar module needed for dust_chemistry='pscalar'")
!
!  Tell the BorderProfiles module if we intend to use border driving, so
!  that the module can request the right pencils.
!
      call request_border_driving((/bordernd/),'initialize_dustdensity',ind(1),ind(ndustspec))
!
!MR: ad-hoc correction to fix the auto-test; needs to be checked!
      ppsf_full = 0.
!
!  No derivatives in 0D case.
!
      if (dimensionality==0) ldustcontinuity=.false.
!
      if (dustdensity_floor>0.) dustdensity_floor_log=alog(dustdensity_floor)

      if (lcoala) call initialize_coala(coala_kernel,rhograin,coala_Q,coala_order)
!
    endsubroutine initialize_dustdensity
!***********************************************************************
    subroutine init_nd(f)
!
!  Initialise dust density; called from start.f90.
!
!   7-nov-01/wolf: coded
!  28-jun-02/axel: added isothermal
!
      use EquationOfState, only: cs20
      use Initcond, only: hat3d, sinwave_phase, posnoise
      use InitialCondition, only: initial_condition_nd
      use SharedVariables, only: get_shared_variable
      use General, only: notanumber
      use Sub, only: blob
!
      real, contiguous,dimension(:,:,:,:) :: f
!
      real, dimension (nx) :: eps
      real :: lnrho_z, Hrho, rho00, rhod00, mdpeak, rhodmt, del, fac
      real, pointer :: rhs_poisson_const
      integer :: j, k, l, i, i2,bin_scut
      logical :: lnothing
      real :: coeff_norm,rhodust,hj,mean_mass
!
!  Different initializations of nd.
!
      rhodmt=0.
      lnothing=.false.
      do j=1,ninit
        select case (initnd(j))
!
        case ('nothing')
          if (lroot .and. .not. lnothing) print*, 'init_nd: nothing'
          lnothing=.true.
        case ('zero')
          f(:,:,:,ind)=0.0
          if (lroot) print*,'init_nd: zero nd'
        case ('const_nd')
          f(:,:,:,ind) = f(:,:,:,ind) + nd_const
          if (lroot) print*, 'init_nd: Constant dust number density'
        case ('exp_decay')
          do k=1,ndustspec
            f(:,:,:,ind(k)) = -exp(-mdplus(k))+exp(-mdminus(k))
          enddo
          if (lroot) print*, 'init_nd: Exp(-m) dust number density'
        !Initial flooring for number density
        case ('floor')
          do k=1,ndustspec
            f(:,:,:,ind(k)) = rhodust_floor/md(k)
          enddo
        !Power-law distribution up to a cut-off
        case ('power-law')
          do k=1,ndustspec
             if ((adminus(k) < scut) .and. (scut <= adplus(k))) then
                bin_scut = k
             endif
          enddo
          do k=1,bin_scut
            mean_mass = 0.5*(mdplus(k)+mdminus(k))
            hj = mdplus(k) - mdminus(k)
            do l=l1,l2; do m=m1,m2; do n=n1,n2
              if (ldensity_nolog) then
                coeff_norm = dtg0*f(l,m,n,irho)
              else
                coeff_norm = dtg0*exp(f(l,m,n,ilnrho))
              endif
              coeff_norm = coeff_norm*((4.+coeff_pl)/3.)/(mdplus(bin_scut)**((4.+coeff_pl)/3.) - mdminus(1)**((4.+coeff_pl)/3.))

              rhodust = coeff_norm * hj * mean_mass**((1.+ coeff_pl)/3.)
              f(l,m,n,ind(k)) =  rhodust/md(k)
            enddo; enddo; enddo
          enddo
        case ('sinwave-phase')
          do k=1,ndustspec
            call sinwave_phase(f,ind(k),amplnd,kx_nd,ky_nd,kz_nd,phase_nd)
          enddo
        case ('1+sinx')
          do l=l1,l2
            f(l,:,:,ind(1)) = f(l,:,:,ind(1)) + amplnd*(1.+sin(kx_nd*x(l)))
          enddo
        case ('sinxsinz')
          do l=l1,l2; do n=n1,n2
            f(l,:,n,ind(1)) = f(l,:,n,ind(1)) + amplnd*sin(kx_nd*x(l))*sin(kz_nd*z(n))
          enddo; enddo
        case ('sinxsinysinz')
          do l=l1,l2; do m=m1,m2; do n=n1,n2
            f(l,m,n,ind(1)) = f(l,m,n,ind(1)) + amplnd*sin(kx_nd*x(l))*sin(ky_nd*y(m))*sin(kz_nd*z(n))
          enddo; enddo; enddo
        case ('positive_noise')
          call posnoise(amplnd,f,ind(1),ind(ndustspec))
        case ('gaussian_nd')
          if (lroot) print*, 'init_nd: Gaussian distribution in z'
          Hrho   = 1/sqrt(gamma)
          rho00  = 1.0
          rhod00 = eps_dtog*Hrho/Hnd*rho00
          do n=n1,n2
            f(:,:,n,ind) = rhod00*exp(-z(n)**2/(2*Hnd**2))
          enddo
        case ('gas_stratif_dustdrag')
          if (lroot) print*,'init_nd: extra gas stratification due to dust drag'
!          Hrho=cs0/nu_epicycle
          Hrho   = 1/sqrt(gamma)
          rho00  = 1.0
          rhod00 = eps_dtog*Hrho/Hnd*rho00
          do n=n1,n2
            lnrho_z = alog( rhod00*Hnd**2/(Hrho**2-Hnd**2)*exp(-z(n)**2/(2*Hnd**2)) + &
                            (rho00-rhod00*Hnd**2/(Hrho**2-Hnd**2))*exp(-z(n)**2/(2*Hrho**2)) )
            if (ldensity_nolog) then
              f(:,:,n,irho)   = exp(lnrho_z)
            else
              f(:,:,n,ilnrho) = lnrho_z
            endif
            if (lentropy) f(:,:,n,iss) = (1/gamma-1.0)*lnrho_z
          enddo
        case ('blob')
          do k=1,ndustspec
            call blob(amplnd,f,ind(k),radius_nd,xblob_nd,yblob_nd,zblob_nd,lexp=.true.)
          enddo
        case ('hat3d')
          call hat3d(amplnd,f,ind(1),widthnd,kx_nd,ky_nd,kz_nd)
          f(:,:,:,ind(1)) = f(:,:,:,ind(1)) + nd_const
!
!  By default, spot_number=1, so first means first index.
!  By setting spot_number to another index, we can initialize any other point.
!
        case ('first')
          print*, 'init_nd: All dust particles in first bin.'
          f(:,:,:,ind) = 0.
          f(:,:,:,ind(spot_number)) = nd0
          if (eps_dtog/=0.) f(:,:,:,ind(1))= eps_dtog*exp(f(:,:,:,ilnrho))/md(1)
        case ('firsttwo')
          if (lroot) print*, 'init_nd: All dust particles in first and second bin.'
          f(:,:,:,ind) = 0.
          f(:,:,:,ind(1:min(ndustspec,2))) = nd0/2.
        case ('lucky')
          if (lroot) print*, 'init_nd: only 1 particle with radius 12.6'
          f(:,:,:,ind) = 0.
          f(:,:,:,ind(1)) = nd0
          f(:,:,:,ind(min(ndustspec,2))) = nd0_luck
        case ('replicate_bins')
          if (lroot) then
            print*, 'init_nd: replicate particles from first to other bins.'
            print*, 'init_nd: amplnd_rel=',amplnd_rel
          endif
          do k=2,ndustspec
            f(:,:,:,ind(k))=f(:,:,:,ind(k))+amplnd_rel(k)*f(:,:,:,ind(1))
          enddo
        case ('gaussian')
          if (lroot) then
            print*, 'init_nd: Gaussian distribution in particle radius'
            print*, 'init_nd: amplnd   =',amplnd
            print*, 'init_nd: a0, a1, sigmad=',a0, a1, sigmad
          endif
          do k=1,ndustspec
            if (a1 == 0) then
              f(:,:,:,ind(k))=f(:,:,:,ind(k))+amplnd*exp(-0.5*(ad(k)-a0)**2/sigmad**2) !/md(k)
            else
              if (a1>ad(k)) then
                fac=(ad(k)/a0-1.)**2/(ad(k)/a0-a1/a0)**2
                f(:,:,:,ind(k))=f(:,:,:,ind(k))+amplnd*exp(-0.5*fac/(sigmad/a0)**2)
              else
                f(:,:,:,ind(k))=0.
              endif
            endif
          enddo
!  Initial condition for lucky droplet            
        case ('luckyDrop')
          do k=1,ndustspec
            if (abs(ad(k)-r_lucky) .eq. minval(abs(ad-r_lucky))) then
              f(:,:,:,ind(k)) = f_lucky
            elseif (abs(ad(k)-r_collected) .eq. minval(abs(ad-r_collected))) then
              f(:,:,:,ind(k)) = amplnd
            else
              f(:,:,:,ind(k)) = 0
            endif
          enddo
!
!  lognormal initial condition
!
        case ('lognormal'); call initnd_lognormal(f,.false.)
!
        case ('MRN77')   ! Mathis, Rumpl, & Nordsieck (1977)
          print*,'init_nd: Initial dust distribution of MRN77'
          do k=1,ndustspec
            mdpeak = 4/3.*pi*adpeak**3*rhods/unit_md
            if (md(k) <= mdpeak) then
              f(:,:,:,ind(k)) = ad(k)**(-3.5)*3/(4*pi*rhods)**(1/3.)* &
                                (mdplus(k)**(1/3.)-mdminus(k)**(1/3.))*unit_md**(1/3.)
            else
              f(:,:,:,ind(k)) = ad(k)**(-7)*3/(4*pi*rhods)**(1/3.)* &
                                (mdplus(k)**(1/3.)-mdminus(k)**(1/3.))*adpeak**(3.5)*unit_md**(1/3.)
            endif
            rhodmt = rhodmt + f(l1,m1,n1,ind(k))*md(k)
          enddo
!
          do k=1,ndustspec
            f(:,:,:,ind(k)) = f(:,:,:,ind(k))*eps_dtog*exp(f(:,:,:,ilnrho))/(rhodmt*unit_md)
          enddo
!
        case ('const_epsd')
          do k=1,ndustspec
            if (ldensity_nolog) then
              f(:,:,:,ind(k)) = eps_dtog*f(:,:,:,irho)/(md(k)*unit_md)
            else
              f(:,:,:,ind(k)) = eps_dtog*exp(f(:,:,:,ilnrho))/(md(k)*unit_md)
            endif
          enddo
        case ('const_epsd_global')
          do l=1,mx
            do m=1,my
              do k=1,ndustspec
                f(l,m,:,ind(k)) = eps_dtog*exp(f(4,4,:,ilnrho))/(md(k)*unit_md)
              enddo
            enddo
          enddo
          if (lroot) print*, 'init_nd: Dust density set by dust-to-gas ratio  epsd =', eps_dtog
        case ('gaussian_epsd')
          do n=n1,n2; do k=1,ndustspec
            if (ldensity_nolog) then
              f(:,:,n,ind(k)) = f(:,:,n,ind(k)) + f(:,:,n,irho)* &
                  eps_dtog*sqrt( (1/Hepsd)**2 + 1 )*exp(-z(n)**2/(2*Hepsd**2))
            else
              f(:,:,n,ind(k)) = f(:,:,n,ind(k)) + exp(f(:,:,n,ilnrho))* &
                  eps_dtog*sqrt( (1/Hepsd)**2 + 1 )*exp(-z(n)**2/(2*Hepsd**2))
            endif
          enddo; enddo
          if (lroot) print*, 'init_nd: Gaussian epsd with epsd =', eps_dtog
!
        case ('dragforce_equilibrium')
!
          do m=m1,m2; do n=n1,n2
            if (ldensity_nolog) then
!              if (ldustdensity_log) then
!                eps=exp(f(l1:l2,m,n,ilnnd(1)))/f(l1:l2,m,n,irho)
!              else
                eps=f(l1:l2,m,n,ind(1))/f(l1:l2,m,n,irho)
!              endif
            else
!              if (ldustdensity_log) then
!                eps=exp(f(l1:l2,m,n,ilnnd(1)))/exp(f(l1:l2,m,n,ilnrho))
!              else
                eps=f(l1:l2,m,n,ind(1))/exp(f(l1:l2,m,n,ilnrho))
!              endif
            endif
!
!  Gas and dust velocity fields.
!
            if (lhydro) then
              f(l1:l2,m,n,iux) = f(l1:l2,m,n,iux) - &
                cs20*beta_glnrho_scaled(1)*eps*tausd(1)/(1.0+2*eps+eps**2+(Omega*tausd(1))**2)
              f(l1:l2,m,n,iuy) = f(l1:l2,m,n,iuy) + &
                cs20*beta_glnrho_scaled(1)*(1+eps+(Omega*tausd(1))**2)/&
                (2*Omega*(1.0+2*eps+eps**2+(Omega*tausd(1))**2))
            endif
            if (ldustvelocity) then
              f(l1:l2,m,n,iudx(1)) = f(l1:l2,m,n,iudx(1)) + &
                cs20*beta_glnrho_scaled(1)*tausd(1)/(1.0+2*eps+eps**2+(Omega*tausd(1))**2)
              f(l1:l2,m,n,iudy(1)) = f(l1:l2,m,n,iudy(1)) + &
                cs20*beta_glnrho_scaled(1)*(1+eps)/(2*Omega*(1.0+2*eps+eps**2+(Omega*tausd(1))**2))
            endif
          enddo; enddo
!
        case ('cosine_lnnd')
          do n=n1,n2
            f(:,:,n,ind) = f(:,:,n,ind) + nd_const*exp(amplnd*cos(kz_nd*z(n)))
          enddo
          if (lroot) print*, 'init_nd: Cosine lnnd with nd_const=', nd_const
        case ('cosine_nd')
          do n=n1,n2
            f(:,:,n,ind) = f(:,:,n,ind) + 1.0 + nd_const*cos(kz_nd*z(n))
          enddo
          if (lroot) print*, 'init_nd: Cosine nd with nd_const=', nd_const
        case ('jeans-wave-dust-x')
          call get_shared_variable('rhs_poisson_const', rhs_poisson_const)
          do n=n1,n2; do m=m1,m2
            f(l1:l2,m,n,ind(1)) = 1.0 + amplnd*cos(kx_nd*x(l1:l2))
            f(l1:l2,m,n,iudx(1)) = f(l1:l2,m,n,iudx(1)) - amplnd* &
                                   (sqrt(1+4*rhs_poisson_const*1.0*tausd(1)**2)-1)/ &
                                   (2*kx_nd*1.0*tausd(1))*sin(kx_nd*(x(l1:l2)))
          enddo; enddo
        case ('minimum_nd')
          where (f(:,:,:,ind)<nd_const) f(:,:,:,ind)=nd_const
          if (lroot) print*, 'init_nd: Minimum dust density nd_const=', nd_const
        case ('constant-Ri'); call constant_richardson(f)
        case ('kernel_cst')
          f(:,:,:,ind) = 0.
          f(:,:,:,ind(1)) = nd0
          if (lroot) print*, 'init_nd: Test of dust coagulation with constant kernel'
        case ('kernel_mult')
          f(:,:,:,ind) = 0.
          f(:,:,:,ind(1)) = nd0
          if (lroot) print*, 'init_nd: Test of dust coagulation with constant kernel'
        case ('kernel_size_diff')
          f(:,:,:,ind) = 0.
          f(:,:,:,ind(1)) = nd0
          if (lroot) print*, 'init_nd: Test of dust coagulation with constant kernel'
        case ('kernel_lin')
          do k=1,ndustspec
            f(:,:,:,ind(k)) = nd0*( exp(-mdminus(k)/mdave0)-exp(-mdplus(k)/mdave0) )
          enddo
          if (lroot) print*, 'init_nd: Test of dust coagulation with linear kernel'
        case ('kernel_piecewise_lin')
          do k=1,ndustspec
            f(:,:,:,ind(k)) = nd0*( exp(-mdminus(k)/mdave0)-exp(-mdplus(k)/mdave0) )
          enddo
          if (lroot) print*, 'init_nd: Test of dust coagulation with piecewiese linear kernel'
        case ('atm_drop_spot')
          call droplet_init(f)
          if (lroot) print*, 'init_nd: Distribution of the water droplets in the atmosphere'
        case ('atm_drop_gauss')
          do i=1,mx
          do k=1,ndustspec
            f(i,:,:,ind(k)) = init_distr(i,k)*exp(-f(i,:,:,ilnrho))
          enddo
          enddo
          if (ldcore) then
            do i=1,ndustspec0; do k=1,ndustspec
              f(:,:,:,idcj(k,i))=init_distr_ki(k,i)
            enddo; enddo
          endif
        case ('atm_drop_gauss2')
          del=(init_x2-init_x1)*0.2
          do k=1,ndustspec
          do i=1,mx
            f(i,:,:,ind(k))=   (init_distr2(k)+init_distr(i,k))*0.5  &
                            + ((init_distr2(k)-init_distr(i,k))*0.5 )  &
                            *(exp(x(i)/del)-exp(-x(i)/del)) &
                            /(exp(x(i)/del)+exp(-x(i)/del))
          enddo
          enddo
!
          if (lroot) print*, 'init_nd: Distribution of the water droplets in the atmosphere'
        case('lLES')
          do k=1,ndustspec
          do i2=1,mz
          do i=1,mx
            if (z(i2)>rotat_position) then
              f(i,:,i2,ind(k))=0.2*init_distr(i,k)
            else
              f(i,:,i2,ind(k))=init_distr(i,k)
            endif
          enddo
          enddo
          enddo
        case default
!
!  Catch unknown values.
!
          call fatal_error('initnd','no such initnd: '//trim(initnd(j)))
!
       endselect
!
!  End loop over initial conditions.
!
      enddo
!
!  Interface for user's own initial condition.
!
      if (linitial_condition) call initial_condition_nd(f)
!
!  Sanity check.
!
      if (notanumber(f(l1:l2,m1:m2,n1:n2,ind))) &
          call fatal_error('init_nd','Imaginary dust number density values')
!
!  Take logarithm if necessary (remember that nd then really means ln(nd)).
!
      if (ldustdensity_log) f(l1:l2,m1:m2,n1:n2,ilnnd) = log(f(l1:l2,m1:m2,n1:n2,ind))
      
      if (.not. latm_chemistry) then
        if (lmdvar) then
!
!  Initialize grain masses.
!
          do k=1,ndustspec
            f(:,:,:,imd(k)) = md(k)
          enddo
          if (notanumber(f(l1:l2,m1:m2,n1:n2,imd))) &
            call fatal_error('init_nd','Imaginary dust density values')
        endif
!
!  Initialize ice density.
!
        if (lmice) f(:,:,:,imi) = 0.0
      endif
!
    endsubroutine init_nd
!***********************************************************************
    subroutine constant_richardson(f)
!
!  Setup dust density with a constant Richardson number (Sekiya, 1998).
!    eps=1/sqrt(z^2/Hd^2+1/(1+eps1)^2)-1
!
!  18-sep-05/anders: coded
!
      use EquationOfState, only: cs20
!
      real, contiguous,dimension(:,:,:,:) :: f
!
      real, dimension (mz) :: rho, eps
      real :: Hg, Hd, Sigmad, Xi, fXi, dfdXi, rho1, lnrho, epsz0
      integer :: i
!
!  Calculate dust "scale height".
!
      rho1=1.0
      Hg=1.0
      Sigmad=eps_dtog*rho1*Hg*sqrt(2*pi)
      Hd = sqrt(Ri0)*abs(beta_glnrho_scaled(1))/2*1.0
!
!  Need to find eps1 that results in given dust column density.
!
      Xi = sqrt(eps1*(2+eps1))/(1+eps1)
      fXi=-2*Xi + alog((1+Xi)/(1-Xi))-Sigmad/(Hd*rho1)
      i=0
!
!  Newton-Raphson on equation Sigmad/(Hd*rho1)=-2*Xi + alog((1+Xi)/(1-Xi)).
!  Here Xi = sqrt(eps1*(2+eps1))/(1+eps1).
!
      do while (abs(fXi)>=0.00001)
!
        dfdXi=2*Xi**2/(1-Xi**2)
        Xi=Xi-0.1*fXi/dfdXi
!
        fXi=-2*Xi + alog((1+Xi)/(1-Xi))-Sigmad/(Hd*rho1)
!
        i=i+1
        if (i>=1000) stop
!
      enddo
!
!  Calculate eps1 from Xi.
!
      eps1=-1+1/sqrt(-(Xi**2)+1)
      if (lroot) print*, 'constant_richardson: Hd, eps1=', Hd, eps1
!
!  Set gas velocity according to dust-to-gas ratio and global pressure gradient.
!
      do imn=1,nyz
!
        n=nn(imn); m=mm(imn)
!
!  Take into account drag force from falling dust on gas stratification.
!
        if (lhydro) f(l1:l2,m,n,iuz) = f(l1:l2,m,n,iuz) + 0.0   !MR: ???
        if (ldustvelocity) f(l1:l2,m,n,iudz(1)) = f(l1:l2,m,n,iudz(1)) - tausd(1)*Omega**2*z(n)

        if (abs(z(n))<=Hd*sqrt(1-1/(1+eps1)**2)) then
          lnrho = -sqrt(z(n)**2/Hd**2+1/(1+eps1)**2)* &
                  gamma*Omega**2*Hd**2/cs20 + gamma*Omega**2*Hd**2/(cs20*(1+eps1))
        else
          lnrho = -0.5*gamma*Omega**2/cs20*z(n)**2 + &
                  gamma*Omega**2*Hd**2/cs20*(1/(1+eps1)-1/(2*(1+eps1)**2) - 0.5)
        endif
!
!  Isothermal stratification.
!
        if (lentropy) f(l1:l2,m,n,iss) = (1/gamma-1.0)*lnrho
!
        rho(n)=exp(lnrho)
!
        if (ldensity_nolog) then
          f(l1:l2,m,n,irho)=rho(n)
        else
          f(l1:l2,m,n,ilnrho)=lnrho
        endif
!
      enddo
!
!  Dust-to-gas ratio
!
      eps=1/sqrt(z**2/Hd**2+1/(1+eps1)**2)-1
!
!  Smooth out eps by gluing 5th order polynomial at |z|>z and a constant
!  function at |z|>z1. Coefficients are supplied by the user.
!
      epsz0 = 1/sqrt(z0_smooth**2/Hd**2+1/(1+eps1)**2)-1
!
      if (headtt) then
        print*, 'constant_richardson: z0, eps(z0) =', z0_smooth, epsz0
        print*, 'constant_richardson: epsz1_smooth=', epsz1_smooth
        print*, 'constant_richardson: coeff_smooth=', coeff_smooth
      endif
!
      do imn=1,nyz
        n=nn(imn); m=mm(imn)
!
        if ( abs(z(n))>=z0_smooth) then
          if (abs(z(n))<z1_smooth) then
            if (z(n)>=0.0) then
              eps(n) = coeff_smooth(0)*z(n)**5 + coeff_smooth(1)*z(n)**4 &
                     + coeff_smooth(2)*z(n)**3 + coeff_smooth(3)*z(n)**2 &
                     + coeff_smooth(4)*z(n)    + coeff_smooth(5)
            else
              eps(n) =-coeff_smooth(0)*z(n)**5 + coeff_smooth(1)*z(n)**4 &
                     - coeff_smooth(2)*z(n)**3 + coeff_smooth(3)*z(n)**2 &
                     - coeff_smooth(4)*z(n)    + coeff_smooth(5)
            endif
          else
            eps(n)=epsz1_smooth
          endif
        endif
!
        f(l1:l2,m,n,ind(1))=rho(n)*eps(n)
!
!  Gas and dust velocity fields.
!
        if (lhydro) f(l1:l2,m,n,iux) = f(l1:l2,m,n,iux)-cs20*beta_glnrho_scaled(1)*eps(n)*tausd(1)/ &
                                       (1.0+2*eps(n)+eps(n)**2+(Omega*tausd(1))**2)
        if (lhydro) f(l1:l2,m,n,iuy) = f(l1:l2,m,n,iuy) + &
            cs20*beta_glnrho_scaled(1)*(1+eps(n)+(Omega*tausd(1))**2)/ &
            (2*Omega*(1.0+2*eps(n)+eps(n)**2+(Omega*tausd(1))**2))

        if (ldustvelocity) f(l1:l2,m,n,iudx(1)) = f(l1:l2,m,n,iudx(1)) + &
            cs20*beta_glnrho_scaled(1)*tausd(1)/(1.0+2*eps(n)+eps(n)**2+(Omega*tausd(1))**2)

        if (ldustvelocity) f(l1:l2,m,n,iudy(1)) = f(l1:l2,m,n,iudy(1)) + &
            cs20*beta_glnrho_scaled(1)*(1+eps(n))/ &
            (2*Omega*(1.0+2*eps(n)+eps(n)**2+(Omega*tausd(1))**2))
!
      enddo
!
    endsubroutine constant_richardson
!***********************************************************************
    subroutine pencil_criteria_dustdensity
!
!  All pencils that the Dustdensity module depends on are specified here.
!
!  20-11-04/anders: coded
!
      lpenc_requested(i_nd)=.true.
      if (ldustcoagulation.or.ldustcoagulation_simplified) lpenc_requested(i_md)=.true.
      if (ldustcondensation) then
        lpenc_requested(i_mi)=.true.
        lpenc_requested(i_rho)=.true.
        lpenc_requested(i_rho1)=.true.
      endif
      if (ldustcontinuity) then
        lpenc_requested(i_divud)=.true.
        if (ldustdensity_log) then
          lpenc_requested(i_uud)=.true.
        else
          lpenc_requested(i_udgnd)=.true.
        endif
      endif
      if (lmdvar) then
        lpenc_requested(i_md)=.true.
        if (ldustcontinuity) then
          lpenc_requested(i_gmd)=.true.
          lpenc_requested(i_udgmd)=.true.
        endif
      endif
      if (lmice) then
        lpenc_requested(i_mi)=.true.
        if (ldustcontinuity) then
          lpenc_requested(i_gmi)=.true.
          lpenc_requested(i_udgmi)=.true.
        endif
      endif
      if (ldustcoagulation .or. ldustcoagulation_simplified) then
        lpenc_requested(i_TT1)=.true.
      endif
      if (ldeltavd_turbulent_ormel) then
        lpenc_requested(i_TT)=.true.
      endif
      if (ldustcondensation) then
        lpenc_requested(i_cc)=.true.
        lpenc_requested(i_cc1)=.true.
        lpenc_requested(i_rho1)=.true.
        lpenc_requested(i_TT1)=.true.
      endif
      if (ldiffd_dusttogasratio) lpenc_requested(i_del2lnrho)=.true.
      if ((ldiffd_simplified .or. ldiffd_dusttogasratio) .and. ldustdensity_log) &
          lpenc_requested(i_glnnd2)=.true.
      if (ldiffd_simplified .or. ldiffd_dusttogasratio) lpenc_requested(i_del2nd)=.true.
      if (ldiffd_hyper3) lpenc_requested(i_del6nd)=.true.
      if (ldiffd_dusttogasratio .and. .not. ldustdensity_log) lpenc_requested(i_gndglnrho)=.true.
      if (ldiffd_dusttogasratio .and. ldustdensity_log) lpenc_requested(i_glnndglnrho)=.true.
      if (ldiffd_shock) then
        lpenc_requested(i_shock)=.true.
        lpenc_requested(i_gshock)=.true.
        lpenc_requested(i_gnd)=.true.
        lpenc_requested(i_del2nd)=.true.
      endif
      if (lmdvar .and. diffmd/=0.) lpenc_requested(i_del2md)=.true.
      if (lmice .and. diffmi/=0.) lpenc_requested(i_del2mi)=.true.
!
      if (latm_chemistry) then
        lpenc_requested(i_Ywater)=.true.
        lpenc_requested(i_pp)=.true.
        lpenc_requested(i_udrop)=.true.
        lpenc_requested(i_udropgnd)=.true.
        lpenc_requested(i_ppsat)=.true.
        lpenc_requested(i_ppsf)=.true.
        lpenc_requested(i_gnd)=.true.
        lpenc_requested(i_rho)=.true.
        lpenc_requested(i_TT)=.true.
!        lpenc_requested(i_dndr)=.true.
        lpenc_requested(i_ccondens)=.true.
        lpenc_requested(i_fcloud)=.true.
      endif
!
!      if (lsemi_chemistry) then
!        lpenc_requested(i_dndr)=.true.
!      endif
!
      lpenc_diagnos(i_nd)=.true.
!
      if (maxval(idiag_epsdrms)/=0.or.&
          maxval(idiag_epsdm)  /=0.or.&
          maxval(idiag_epsdmax)/=0.or.&
          maxval(idiag_epsdmin)/=0)   &
          lpenc_diagnos(i_epsd)=.true.
!
      if (maxval(idiag_rhodm)/=0 .or. maxval(idiag_rhodmin)/=0 .or. &
          maxval(idiag_rhodmax)/=0) lpenc_diagnos(i_rhod)=.true.
!
      if (maxval(idiag_divud2m)/=0) lpenc_diagnos(i_divud)=.true.
!
      if (idiag_ndmxy/=0)   lpenc_diagnos2d(i_nd)=.true.
      if (idiag_rhodmxy/=0) lpenc_diagnos2d(i_rhod)=.true.
!
    endsubroutine pencil_criteria_dustdensity
!***********************************************************************
    subroutine pencil_interdep_dustdensity(lpencil_in)
!
!  Interdependency among pencils provided by the Dustdensity module
!  is specified here.
!
!  20-11-04/anders: coded
!
      logical, dimension(npencils) :: lpencil_in
!
      if (lpencil_in(i_udgnd)) then
        lpencil_in(i_uud)=.true.
        lpencil_in(i_gnd)=.true.
      endif
      if (lpencil_in(i_gnd)) lpencil_in(i_nd)=.true.
!
      if (lpencil_in(i_udglnnd)) then
        lpencil_in(i_uud)=.true.
        lpencil_in(i_glnnd)=.true.
      endif
      if (lpencil_in(i_udgmd)) then
        lpencil_in(i_uud)=.true.
        lpencil_in(i_gmd)=.true.
      endif
      if (lpencil_in(i_udgmi)) then
        lpencil_in(i_uud)=.true.
        lpencil_in(i_gmi)=.true.
      endif
      if (lpencil_in(i_rhod)) then
        lpencil_in(i_nd)=.true.
        lpencil_in(i_md)=.true.
      endif
      !if (lpencil_in(i_rhod1)) lpencil_in(i_rhod)=.true.
      if (lpencil_in(i_epsd)) then
        lpencil_in(i_rho1)=.true.
        lpencil_in(i_rhod)=.true.
      endif
      if (lpencil_in(i_gndglnrho)) then
        lpencil_in(i_gnd)=.true.
        lpencil_in(i_glnrho)=.true.
      endif
      if (lpencil_in(i_glnndglnrho)) then
        lpencil_in(i_glnnd)=.true.
        lpencil_in(i_glnrho)=.true.
      endif
      if (lpencil_in(i_glnnd2)) lpencil_in(i_glnnd)=.true.
      if (lpencil_in(i_sdglnnd)) then
        lpencil_in(i_sdij)=.true.
        lpencil_in(i_glnnd)=.true.
      endif
      if (lpencil_in(i_grhod)) then
        lpencil_in(i_gnd)=.true.
        lpencil_in(i_md)=.true.
      endif
      if (lpencil_in(i_glnrhod)) then
        !lpencil_in(i_grhod)=.true.
        !lpencil_in(i_rhod1)=.true.
        lpencil_in(i_glnnd)=.true.
      endif
      if (lpencil_in(i_del2nd).and.ldustdensity_log) &
           lpencil_in(i_glnnd2)=.true.
      if (lpencil_in(i_rhodsum))  lpencil_in(i_rhod)=.true.
      if (lpencil_in(i_rhodsum1)) lpencil_in(i_rhodsum)=.true.
      if (lpencil_in(i_grhodsum)) then
        lpencil_in(i_nd)=.true.
        lpencil_in(i_md)=.true.
      endif
      if (lpencil_in(i_glnrhodsum)) then
        if (ndustspec==1) then
          lpencil_in(i_glnrhod)=.true.
        else
          lpencil_in(i_grhodsum)=.true.
          lpencil_in(i_rhodsum1)=.true.
        endif
      endif
!
      if (latm_chemistry) then
        if (lpencil_in(i_gnd)) lpencil_in(i_nd)=.true.
        if (lpencil_in(i_udrop)) lpencil_in(i_uu)=.true.
        if (lpencil_in(i_udropgnd)) then
          lpencil_in(i_udrop)=.true.
          lpencil_in(i_gnd)=.true.
        endif
        if (lpencil_in(i_ppsat)) lpencil_in(i_TT1)=.true.
        if (lpencil_in(i_ppsf)) then
          lpencil_in(i_md)=.true.
          lpencil_in(i_nd)=.true.
          lpencil_in(i_rho)=.true.
        endif
!
        if (lpencil_in(i_ccondens)) then
           lpencil_in(i_nd)=.true.
           lpencil_in(i_ppsat)=.true.
           lpencil_in(i_ppsf)=.true.
           lpencil_in(i_Ywater)=.true.
           lpencil_in(i_pp)=.true.
        endif
!
!  this might not be right with lsemi_chemistry
!
!        if (lpencil_in(i_dndr))  then
!         lpencil_in(i_rho)=.true.
!         lpencil_in(i_Ywater)=.true.
!          lpencil_in(i_ppsf)=.true.
!          lpencil_in(i_pp)=.true.
!        endif
      endif
!
    endsubroutine pencil_interdep_dustdensity
!***********************************************************************
    subroutine get_ccondens(p,ttt)
!
!  26-oct-25/TP: carved form calc_pencils_dustdensity
!
      use General, only: spline_integral

      type(pencil_case) :: p
      real, dimension (ndustspec) :: ttt

      real, dimension (ndustspec) :: ff_tmp
      real, dimension (nx) :: Imr
      integer :: i,k
!
!  (Probably) just temporarily for debugging a division-by-zero problem.
!
        !TP: cannot do any across pencil on GPU
        if (any(p%ppsat==0.) .and. any(p%ppsf(:,:)==0.)) then
          if (.not.lpencil_check_at_work) then
            write(0,*) 'p%ppsat = ', minval(p%ppsat)
            write(0,*) 'p%ppsf = ', minval(p%ppsf)
            write(0,*) 'p%TT = ', minval(p%TT)
          endif
          call fatal_error('calc_pencils_dustdensity','p%ppsat or p%ppsf has zero value(s)')
        else
!
          Imr=Dwater*m_w/Rgas*p%ppsat*p%TT1/rho_w
          do i=1,nx
            if (lnoaerosol .or. lnocondens_term) then
              p%ccondens(i)=0.
            else
              if (p%ppsat(i) /= 0.) then
                do k=1,ndustspec
!
!  ldcore means core distribution. (Currently used for fixed core.)
!  The "difference" is "p%ppwater(i)/p%ppsat(i)-p%ppsf(i,k)/p%ppsat(i)"
!  "(p%ppwater(i)-p%ppsf(i,k))/p%ppsat(i)", which is the supersaturation ratio
!
                  if (ldcore) then
                    ff_tmp(k)=p%nd(i,k)*dsize(k)*(p%ppwater(i)/p%ppsat(i)-p%ppsf(i,k)/p%ppsat(i))
                  else
                    if ((k>1) .and. (k<ndustspec)) then
!
!  boundary points
!
                     ff_tmp(k)=0.25*(p%nd(i,k-1)*dsize(k-1)  &
                      *(p%ppwater(i)/p%ppsat(i)-p%ppsf(i,k-1)/p%ppsat(i)))+0.5*(p%nd(i,k)*dsize(k) &
                      *(p%ppwater(i)/p%ppsat(i)-p%ppsf(i,k)/p%ppsat(i)))+0.25*(p%nd(i,k+1)*dsize(k+1) &
                      *(p%ppwater(i)/p%ppsat(i)-p%ppsf(i,k+1)/p%ppsat(i)))
                    else
!
!  interior points (important for energy equation)
!
                      ff_tmp(k)=p%nd(i,k)*dsize(k)*(p%ppwater(i)/p%ppsat(i)-p%ppsf(i,k)/p%ppsat(i))
                    endif
                  endif
!
                enddo   ! do k=1,ndustspec
              endif     ! if (p%ppsat(i) /= 0.)
!
              if (any(dsize==0.0)) then
                ttt=0.0         !fill me in
              else
                ttt= spline_integral(dsize,ff_tmp)
              endif
              p%ccondens(i)=4.*pi*Imr(i)*rho_w*ttt(ndustspec)
!
            endif       ! if (lnoaerosol .or. lnocondens_term)
          enddo         ! do i=1,nx
        endif           ! if (any(p%ppsat==0.) .and. any(p%ppsf(:,:)==0.)
    endsubroutine get_ccondens
!***********************************************************************
    subroutine calc_pencils_dustdensity(f,p)
!
!  Calculate Dustdensity pencils.
!  Most basic pencils should come first, as others may depend on them.
!
!  13-nov-04/anders: coded
!
      use Sub
      use General, only: spline_integral
!
      real, contiguous,dimension(:,:,:,:) :: f
      type (pencil_case) :: p
!
      real, dimension (nx) :: tmp, T_tmp
      real, dimension (nx,3) :: tmp_pencil_3
!  Per-species local instead of the gnd(3,ndustspec) pencil, and rhodsum/grhodsum
!  summed inside the species loop, so grhodsum needs neither the gnd nor the grhod
!  pencil: avoids ndustspec-sized temporaries in the GPU kernel.
      real, dimension (nx,3) :: gnd_k
      real, dimension (ndustspec) :: ttt
      real, dimension (nx,ndustspec) :: Nd_rho, CoagS
      real, parameter :: aa0= 6.107799961, aa1= 4.436518521e-1
      real, parameter :: aa2= 1.428945805e-2, aa3= 2.650648471e-4
      real, parameter :: aa4= 3.031240396e-6, aa5= 2.034080948e-8, aa6= 6.136820929e-11
      !Species local md and nd.
      !Exists so we get rid of p%md and p%nd on the GPU,
      !in cases where they are only needed to compute later pencils.
      real, dimension(nx) :: md_k,nd_k
      integer :: i,k
!
      intent(inout) :: f,p
!
      if (lpencil(i_rhodsum)) p%rhodsum=0.
      if (lpencil(i_grhodsum)) p%grhodsum=0.
!
      do k=1,ndustspec
! nd
        if (lpencil(i_nd)) then
          if (ldustdensity_log) then
            nd_k=exp(f(l1:l2,m,n,ilnnd(k)))
          else
            nd_k=f(l1:l2,m,n,ind(k))
          endif
        endif
! gnd
        if (lpencil(i_gnd) .or. lpencil(i_grhod) .or. lpencil(i_grhodsum)) then
          if (ldustdensity_log) then
            call grad(f,ilnnd(k),tmp_pencil_3)
            do i=1,3
              gnd_k(:,i)=nd_k*tmp_pencil_3(:,i)
            enddo
          else
            call grad(f,ind(k),gnd_k)
          endif
          if (lpencil(i_gnd)) p%gnd(:,:,k)=gnd_k
        endif
! glnnd
        if (lpencil(i_glnnd)) then
          if (ldustdensity_log) then
            call grad(f,ilnnd(k),p%glnnd(:,:,k))
          else
            call grad(f,ind(k),tmp_pencil_3)
            do i=1,3
              where (nd_k/=0.0)
                !NILS: Could the value of 1e-2 be too large here....
                p%glnnd(:,i,k)=tmp_pencil_3(:,i)/(nd_k+1e-2)
              endwhere
            enddo
          endif
        endif
! glnnd2
        if (lpencil(i_glnnd2)) call dot2_mn(p%glnnd(:,:,k),p%glnnd2(:,k))
! udgnd
        if (lpencil(i_udgnd)) then
!          call u_dot_grad(f,ind(k),p%gnd(:,:,k),p%uud(:,:,k),tmp, &
!                           UPWIND=lupw_ndmdmi)
          call u_dot_grad_alt(f,ind(k),p%gnd(:,:,k),p%uud(:,:,k),tmp,iadvec_ddensity)
          p%udgnd(:,k)=tmp
        endif
! udglnnd
        if (lpencil(i_udglnnd)) then
!          call u_dot_grad(f,ind(k),p%glnnd(:,:,k),p%uud(:,:,k),tmp, &
!                           UPWIND=lupw_ndmdmi)
          call u_dot_grad_alt(f,ind(k),p%glnnd(:,:,k),p%uud(:,:,k),tmp,iadvec_ddensity)
          p%udglnnd(:,k)=tmp
        endif
! md
        if (lpencil(i_md)) then
          if (lmdvar)  then
            md_k=f(l1:l2,m,n,imd(k))
            p%ad(:,k)=impossible
          else
            md_k=md(k)
            p%ad(:,k)=ad(k)
          endif
        endif
! rhod
        if (lpencil(i_rhod)) p%rhod(:,k)=nd_k*md_k
! rhodsum
        if (lpencil(i_rhodsum)) p%rhodsum=p%rhodsum+p%rhod(:,k)
! rhod1
        !if (lpencil(i_rhod1)) p%rhod1(:,k)=1/p%rhod(:,k)
! epsd=rhod/rho
        if (lpencil(i_epsd)) p%epsd(:,k)=p%rhod(:,k)*p%rho1
! grhod
        if (lpencil(i_grhod)) then
          do i=1,3
            p%grhod(:,i,k)=gnd_k(:,i)*md_k
          enddo
        endif
! grhodsum
        if (lpencil(i_grhodsum)) then
          do i=1,3
            p%grhodsum(:,i)=p%grhodsum(:,i)+gnd_k(:,i)*md_k
          enddo
        endif
! glnrhod
        if (lpencil(i_glnrhod)) then
          do i=1,3
            ! NILS: Use glnnd to avoid problems when nd (and therefore
            ! NILS: also rhod) is zero.
            !p%glnrhod(:,i,k)=p%grhod(:,i,k)/p%rhod(:,k)
            p%glnrhod(:,i,k)=p%glnnd(:,i,k)
          enddo
        endif
! mi
        if (lpencil(i_mi)) then
          if (lmice) then
            p%mi(:,k)=f(l1:l2,m,n,imi(k))
          else
            p%mi(:,k)=0.
          endif
        endif
! gmd
        if (lpencil(i_gmd)) then
          if (lmdvar) then
            call grad(f,imd(k),p%gmd(:,:,k))
          else
            p%gmd(:,:,k)=0.
          endif
        endif
! gmi
        if (lpencil(i_gmi)) then
          if (lmice) then
            call grad(f,imi(k),p%gmi(:,:,k))
          else
            p%gmi(:,:,k)=0.
          endif
        endif
! udgmd
        if (lpencil(i_udgmd)) then
!          call u_dot_grad(f,ind(k),p%gmd(:,:,k),p%uud(:,:,k),tmp,UPWIND=lupw_ndmdmi)
          call u_dot_grad_alt(f,ind(k),p%gmd(:,:,k),p%uud(:,:,k),tmp,iadvec_ddensity)
          p%udgmd(:,k)=tmp
        endif
! udgmi
        if (lpencil(i_udgmi)) then
!          call u_dot_grad(f,ind(k),p%gmi(:,:,k),p%uud(:,:,k),tmp,UPWIND=lupw_ndmdmi)
          call u_dot_grad_alt(f,ind(k),p%gmi(:,:,k),p%uud(:,:,k),tmp,iadvec_ddensity)
          p%udgmi(:,k)=tmp
        endif
! sdglnnd
        if (lpencil(i_sdglnnd)) call multmv_mn(p%sdij(:,:,:,k),p%glnnd(:,:,k),p%sdglnnd(:,:,k))
! del2nd
        if (lpencil(i_del2nd)) then
          call del2(f,ind(k),p%del2nd(:,k))     ! either del2nd or del2lnnd
          if (ldustdensity_log) p%del2nd(:,k)=p%del2nd(:,k)+p%glnnd2(:,k)  ! now del2nd/rhond
        endif
! del6nd
        if (lpencil(i_del6nd)) then
          if (ldustdensity_log) then
            call del6(f,ilnnd(k),p%del6nd(:,k),lexp=.true.)
          else
            call del6(f,ind(k),p%del6nd(:,k))
          endif
        endif
! del6lnnd
        if (lpencil(i_del6lnnd)) then
          if (ldustdensity_log) then
            call del6(f,ind(k),p%del6lnnd(:,k))
          else
            if (headtt) call warning('calc_pencils_dustdensity', &
                                     'del6lnnd not available for non-logarithmic dust density')
          endif
        endif
! del2rhod
        if (lpencil(i_del2rhod)) then
          p%del2rhod(:,k)=md_k*p%del2nd(:,k)
          if (ldustdensity_log) p%del2rhod(:,k)=p%del2rhod(:,k)*nd_k
        endif
! del2md
        if (lpencil(i_del2md)) then
          if (lmdvar) then
            call del2(f,imd(k),p%del2md(:,k))
          else
            p%del2md(:,k)=0.
          endif
        endif
! del2mi
        if (lpencil(i_del2mi)) then
          if (lmice) then
            call del2(f,imi(k),p%del2mi(:,k))
          else
            p%del2mi(:,k)=0.
          endif
        endif
! gndglnrho
        if (lpencil(i_gndglnrho)) call dot_mn(p%gnd(:,:,k),p%glnrho(:,:),p%gndglnrho(:,k))
! glnndglnrho
        if (lpencil(i_glnndglnrho)) call dot_mn(p%glnnd(:,:,k),p%glnrho(:,:),p%glnndglnrho(:,k))
! udrop
        if (lpencil(i_udrop)) then
          if (lnoaerosol) then
            p%udrop=0.
          else
            p%udrop(:,:,k)=p%uu(:,:)
            p%udrop(:,1,k)=p%udrop(:,1,k)-1e6*dsize(k)**2
          endif
        endif
!
! udropgnd
        if (lpencil(i_udropgnd)) call dot_mn(p%udrop(:,:,k),p%gnd(:,:,k),p%udropgnd(:,k))

!md
        if (lpencil(i_md)) then
          p%md(:,k) = md_k
        endif
!nd
        if (lpencil(i_nd)) then
          p%nd(:,k) = nd_k
        endif
!
      enddo   ! do k=1,ndustspec
!
!  fcloud
!
      if (lpencil(i_fcloud)) then
        do i=1,nx
          ttt=p%nd(i,:)*dsize**3
          if (ndustspec>1) ttt=spline_integral(dsize,ttt)
          p%fcloud(i)=4.0/3.0*pi*rho_w*ttt(ndustspec)
        enddo
      endif
!
!  ppsat is a  saturation pressure in cgs units
!
      if (lpencil(i_ppsat)) then
        T_tmp=p%TT-273.15
        p%ppsat=(aa0 + aa1*T_tmp    + aa2*T_tmp**2  &
                     + aa3*T_tmp**3 + aa4*T_tmp**4  &
                     + aa5*T_tmp**5 + aa6*T_tmp**6)*1e3
!        p%ppsat=6.035e12*exp(-5938.*p%TT1)
      endif
!
!  ppsf is a  saturation pressure in cgs units
!  correction procedure when droplets out of range.
!  Particles don't become smaller than 1.01e-6.
!  "sf" stands for surface.
!
      if (lpencil(i_ppsf)) then
        do k=1, ndustspec
          if (dsize(k)>0. .and. dsize(k)/=1.01e-6) then
            if (.not.ldcore) then
              ! catch extremely large values in p%TT1 during pencil check
              T_tmp = AA*p%TT1
              !NILS: Commented out the line below because it caused problems even when p%TT=1050.
              !if (lpencil_check_at_work) T_tmp = T_tmp / exp(real(nint(alog(T_tmp))))
              p%ppsf(:,k)=p%ppsat*exp(T_tmp/(2.*dsize(k))-2.75e-8*0.1/(2.*(dsize(k)-1.01e-6)))
            endif
          endif
        enddo
      endif
!
! ccondens
!
      if (lpencil(i_ccondens)) then
        call get_ccondens(p,ttt)
      endif
!
!  dndr means rhs of dn/dt formula.
!
!        if (lpencil(i_dndr)) then
!           if (lnoaerosol) then
!              p%dndr=0.
!            else
!              if (.not. ldcore) then
!                Imr=Dwater*m_w*p%ppsat/Rgas/p%TT/rho_w
!                if (lsubstep) then
!                  p%dndr=0.
!
!                  do k=1,ndustspec
!                    nd_substep(:,k)=f(l1:l2,m,n,ind(k))
!                  enddo
!
!  fixed timestep [in seconds]
!
!                  dt_substep=2e-7
!                  do i=1,int(dt/dt_substep)
!
!                    do k=1,ndustspec
!                      nd_substep_0(:,k)=nd_substep(:,k)
!                    enddo
!
!                    call droplet_redistr(p,f,ppsf_full(:,:,1),dndr_tmp,nd_substep,0)
!
!                    do k=1,ndustspec
!                      K1(:,k)=-Imr*dndr_tmp(:,k)
!                    enddo
!
!  key procedure
!
!                    do k=1,ndustspec
!                      nd_substep(:,k)=nd_substep_0(:,k)+K1(:,k)*dt_substep/2.
!                    enddo
!                    call droplet_redistr(p,f,ppsf_full(:,:,1),dndr_tmp,nd_substep,0)
!                    do k=1,ndustspec
!                      K2(:,k)=-Imr*dndr_tmp(:,k)
!                    enddo
!
!                    do k=1,ndustspec
!                      nd_substep(:,k)=nd_substep_0(:,k)+K2(:,k)*dt_substep/2.
!                    enddo
!                    call droplet_redistr(p,f,ppsf_full(:,:,1),dndr_tmp,nd_substep,0)
!                    do k=1,ndustspec
!                      K3(:,k)=-Imr*dndr_tmp(:,k)
!                    enddo
!
!                    do k=1,ndustspec
!                      nd_substep(:,k)=nd_substep_0(:,k)+K3(:,k)*dt_substep
!                    enddo
!                    call droplet_redistr(p,f,ppsf_full(:,:,1),dndr_tmp,nd_substep,0)
!                    do k=1,ndustspec
!                      K4(:,k)=-Imr*dndr_tmp(:,k)
!                    enddo
!
!                    do k=1,ndustspec
!                      nd_substep(:,k)=nd_substep_0(:,k)+dt_substep/6.*(K1(:,k)+2.*K2(:,k)+2.*K3(:,k)+K4(:,k))
!                    enddo
!
!                  enddo
!
!                  do k=1,ndustspec
!                    p%dndr(:,k)=(nd_substep(:,k)-f(l1:l2,m,n,ind(k)))/dt
!                  enddo
!
!  this is used with lsemi_chemistry
!
!                else
!                  call droplet_redistr(p,f,ppsf_full(:,:,1),dndr_tmp,nd_substep,0)
!                  if (lsemi_chemistry) Imr=1.
!                  do k=1,ndustspec
!                    p%dndr(:,k)=-Imr*dndr_tmp(:,k)
!                  enddo
!                endif
!
!              endif
!            endif
!        endif
! udropav
!        if (lpencil(i_udropav)) then
!          if (lnoaerosol) then
!            p%udropav=0.
!          else
!            p%udropav(:,:)=p%uu(:,:)
!            p%udropav(:,1)=p%uu(:,1)-1e6*p%cc**2
!          endif
!        endif
! rhodsum1
      if (lpencil(i_rhodsum1)) p%rhodsum1=1./(p%rhodsum+tini)
! glnrhodsum
      if (lpencil(i_glnrhodsum)) then
        if (ndustspec==1) then
          p%glnrhodsum=p%glnrhod(:,:,1)
        else
          do i=1,3
            p%glnrhodsum(:,i)=p%rhodsum1*p%grhodsum(:,i)
          enddo
        endif
      endif
! nd
      if (ldustcoagulation_simplified) then
!
        call coag_kernel(p)
        do k=1,ndustspec
          Nd_rho(:,k)=p%nd(:,k)*dsize(k)*p%rho
!          p%nd(:,k)*(dsize(k+1)-dsize(k))*p%rho
!        Ntot_tmp=Ntot_tmp+Nd_rho(1,k)
        enddo 
!       print*,'Ntot_tmp=',Ntot_tmp
!        Nd_rho(:,ndustspec)=p%nd(:,ndustspec)*(dsize(ndustspec)-dsize(ndustspec-1))*p%rho
!     
        Coags=0.
        do i=1,ndustspec
        do k=1,ndustspec
          CoagS(:,i)=CoagS(:,i)+Nd_rho(:,k)*dkern(:,i,k)
        enddo  
        enddo
!
        do k=1,ndustspec
          p%nd(:,k)=(Nd_rho(:,k)-Nd_rho(:,k)*CoagS(:,k)*dt)/dsize(k)/p%rho
        enddo 
!        p%nd(:,ndustspec)=(Nd_rho(:,ndustspec)-CoagS(:,ndustspec)*dt)/(dsize(ndustspec)-dsize(ndustspec-1))/p%rho
!
      endif  
!
    endsubroutine calc_pencils_dustdensity
!***********************************************************************
    subroutine dndmd_dt(f,df,p)
!
!  continuity equation
!  calculate dnd/dt = - u.gradnd - nd*divud
!
!   7-jun-02/axel: incoporated from subroutine pde
!
      use Sub, only: identify_bcs, dot_mn, del2fj, dot2fj, del6, u_dot_grad_alt
      use Special, only: special_calc_dustdensity
      use General, only: spline_integral
      use Deriv, only: der6
      use Chemistry, only: cond_spec_cond, cond_spec_nucl
!
      real, contiguous,dimension(:,:,:,:) :: f
      real, contiguous,dimension(:,:,:,:) :: df
      type (pencil_case) :: p
!
      real, dimension (nx) :: mfluxcond,fdiffd,gshockgnd, Imr, tmp1, tmp2
!  udglnnd, glnnd and del6lnnd of species k are computed here as locals instead of
!  using (ndustspec)-sized pencils: avoids ndustspec-sized temporaries (registers)
!  in the GPU kernel.
      real, dimension (nx,3) :: glnnd_k
      real, dimension (nx) :: diffus_diffnd,diffus_diffnd3,advec_hypermesh_nd
      integer, dimension(nx) :: kk_vec
      real, dimension (nx,ndustspec) :: dndr_tmp=0.,  dndr
      real, dimension (nx,ndustspec) :: nd_substep, nd_substep_0, K1,K2,K3,K4
      integer :: k,i,j
!
      intent(in)  :: f,p
      intent(inout) :: df
!
!  identify module and boundary conditions
!
      if (headtt .or. ldebug) print*,'dndmd_dt: SOLVE dnd_dt, dmd_dt, dmi_dt'
      if (headtt) then
        call identify_bcs('nd',ind(1))
        if (lmdvar) call identify_bcs('md',imd(1))
        if (lmice) call identify_bcs('mi',imi(1))
      endif
!
!  Continuity equations for nd, md and mi.
!
      if (ldustcontinuity .and. (.not. latm_chemistry)) then
!
        if (ldustdensity_log) then
          do k=1,ndustspec
            call get_glnnd_log(f,p,k,glnnd_k)
            call u_dot_grad_alt(f,ind(k),glnnd_k,p%uud(:,:,k),tmp1,iadvec_ddensity)
            df(l1:l2,m,n,ilnnd(k)) = df(l1:l2,m,n,ilnnd(k)) - tmp1 - p%divud(:,k)
          enddo
        else
          df(l1:l2,m,n,ind) = df(l1:l2,m,n,ind) - p%udgnd - p%nd*p%divud
        endif
        if (lmdvar) df(l1:l2,m,n,imd) = df(l1:l2,m,n,imd) - p%udgmd
        if (lmice)  df(l1:l2,m,n,imi) = df(l1:l2,m,n,imi) - p%udgmi

      elseif (latm_chemistry) then
!
!  Beginning of the atmospheric case
!
!  Redistribution over the size in the atmospheric physics case
!
!          if (ldcore) then
!            Imr=Dwater*m_w*p%ppsat/Rgas/p%TT/rho_w
!           do i=1, ndustspec0
!            do k=1, ndustspec
!               ppsf_full(:,k,i)=p%ppsat*exp(AA*p%TT1/2./dsize(k) &
!                                -BB(i)/(8.*dsize(k)**3))
!             enddo
!             !call droplet_redistr(p,f,ppsf_full(:,:,i),dndr_tmp,nd_substep,i)
!             do k=1, ndustspec;
!               dndr_full(:,k,i)=-Imr*dndr_tmp(:,k)
!               df(l1:l2,m,n,idcj(k,i))=df(l1:l2,m,n,idcj(k,i))+dndr_full(:,k,i)
!             enddo
!            enddo
!            do k=1, ndustspec
!              if (k==1) then
!                df(l1:l2,m,n,ind(k)) = 0.
!              else
!               tmp1=0.
!               do i=1, ndustspec0
!                    +p%dndr(:,k)
!                     + dndr_full(:,k,i)*dds0(i)/(dsize0_max-dsize0_min)
!                 tmp1=tmp1+dndr_full(:,k,i)*dds0(i)/(dsize0_max-dsize0_min)
!               enddo
!               df(l1:l2,m,n,ind(k)) = df(l1:l2,m,n,ind(k)) + tmp1
!               df(l1:l2,m,n,ind(k)) = df(l1:l2,m,n,ind(k))  - p%udropgnd(:,k)
!              endif
!            enddo
!          else
!
        df(l1:l2,m,n,ind) = df(l1:l2,m,n,ind) - p%udropgnd
!
!          endif
!
!   End of atmospheric case
!
      endif  ! elseif (latm_chemistry)
!
!  if lsemi_chemistry is true.
!
!      if (lsemi_chemistry) then
!        do k=1,ndustspec
!          df(l1:l2,m,n,ind(k)) = df(l1:l2,m,n,ind(k)) + p%dndr(:,k)
!        enddo
!      endif
!      
      if (latm_chemistry .or. lsemi_chemistry) then 
!  
        if (lnoaerosol) then
          dndr=0.
        else
!              
          Imr=Dwater*m_w*p%ppsat/Rgas/p%TT/rho_w
!              
          if (lsubstep) then

            dndr=0.
            nd_substep=f(l1:l2,m,n,ind)
!
!  fixed timestep [in seconds]
!
!            dt_substep=2e-7
            do i=1,int(dt/dt_substep)

              nd_substep_0=nd_substep
              call droplet_redistr(p,f,ppsf_full(:,:,1),dndr_tmp,nd_substep,0)
              K1=0.
              do k=1,ndustspec
                K1(:,k)=-Imr*dndr_tmp(:,k)
              enddo
!
!  key procedure
!
              nd_substep=nd_substep_0+K1*dt_substep/2.
              call droplet_redistr(p,f,ppsf_full(:,:,1),dndr_tmp,nd_substep,0)
              K2=0.
              do k=1,ndustspec
                K2(:,k)=-Imr*dndr_tmp(:,k)
              enddo
              nd_substep=nd_substep_0+K2*dt_substep/2.
              call droplet_redistr(p,f,ppsf_full(:,:,1),dndr_tmp,nd_substep,0)
              K3=0.
              do k=1,ndustspec
                K3(:,k)=-Imr*dndr_tmp(:,k)
              enddo
              nd_substep=nd_substep_0+K3*dt_substep
              K4=0.
              call droplet_redistr(p,f,ppsf_full(:,:,1),dndr_tmp,nd_substep,0)
              do k=1,ndustspec
                K4(:,k)=-Imr*dndr_tmp(:,k)
              enddo
              nd_substep=nd_substep_0+dt_substep/6.*(K1+2.*K2+2.*K3+K4)
            enddo
!            
            do k=1,ndustspec
              dndr(:,k)=(nd_substep(:,k)-f(l1:l2,m,n,ind(k)))/dt
            enddo
!
          else   ! if (lsubstep)
!           
            if (ldustcondensation_simplified) then
              call droplet_redistr(p,f,ppsf_full(:,:,1),dndr_tmp,nd_substep,0)
              if (lsemi_chemistry) Imr=1.
              do k=1,ndustspec
                dndr(:,k)=-Imr*dndr_tmp(:,k)
              enddo
            endif   
!            
          endif  ! if (lsubstep)
        endif    ! if (lnoaerosol)

        df(l1:l2,m,n,ind) = df(l1:l2,m,n,ind) + dndr

      else  !if (latm_chemistry .or. lsemi_chemistry)
!
!  Calculate kernel of coagulation equation
!
        if (ldustcoagulation .and. .not. lcoala) then
          call coag_kernel(p)
!
!  Dust coagulation due to sticking
!
          call dust_coagulation(f,df,p)
        endif
!
!  Dust growth due to condensation on grains
!  (This is not used by Natalia's routines, although it is not obvious why.)
!
        if (ldustcondensation) then
          call dust_condensation(f,df,p,mfluxcond)
          !
          ! Condensation on droplets will have a feedback on the species and continuity eqs.
          !
          if (dust_chemistry=='condensing_species') then
            call cond_spec_cond(f,df,p,ad,dustbin_width,mfluxcond)
          endif
       endif
!
!  Nucleation of condensing species into droplets
!
       if (ldustnucleation) then
         do i=1,nx
           if (p%nucl_rmin(i)>ad(1) .and. p%nucl_rmin(i)<ad(ndustspec)) then
             select case (dust_binning)
             case ('lin_radius')
               kk_vec(i)=max(1,int(1+(p%nucl_rmin(i)-ad(1))/dustbin_width))                      
             case ('log_radius')
               kk_vec(i)=max(1,int(1+alog(p%nucl_rmin(i)/ad(1))/dustbin_width))
             case ('log_mass')
               call fatal_error('dndmd_dt','not implemented for llog_massbins yet')        
             case default
               call fatal_error('register_dustvelocity','no valid dust_binning')
             endselect
             if (kk_vec(i) > ndustspec) call fatal_error('dndmd_dt','kk is too large')
             df(l1+i-1,m,n,ind(kk_vec(i)))=df(l1+i-1,m,n,ind(kk_vec(i)))+p%nucl_rate(i)/dustbin_width
           else
             kk_vec(i)=0
           endif
         enddo
!
         call cond_spec_nucl(f,df,p,kk_vec,ad)
       endif
     endif   !if (latm_chemistry .or. lsemi_chemistry)
!
!  Loop over dust layers
!  this is a non-atmospheric case (for latm_chemistry=F)
!
      if (.not.(latm_chemistry) .and. dimensionality>0) then

        do k=1,ndustspec
!
!  Add diffusion on dust
!
          fdiffd=0.0
! AJ: this only works if diffusion coefficient is same for all species:
          diffus_diffnd=0.0   ! Do not sum diffusion from all dust species
          diffus_diffnd3=0.0
!
          if (ldiffd_simplified) then
            fdiffd=fdiffd + diffnd_ndustspec(k)*p%del2nd(:,k)
            if (lupdate_courant_dt) diffus_diffnd=diffus_diffnd+diffnd_ndustspec(k)*dxyz_2
          endif
!
!  diffusive time step
!
          if (ldiffd_simpl_anisotropic) then
            if (ldustdensity_log) then
              call del2fj(f,diffnd_anisotropic,ind(k),tmp1)
              call get_glnnd_log(f,p,k,glnnd_k)
              call dot2fj(glnnd_k,diffnd_anisotropic,tmp2)
              fdiffd = fdiffd + tmp1 + tmp2
            else
              call del2fj(f,diffnd_anisotropic,ind(k),tmp1)
              fdiffd = fdiffd + tmp1
            endif
            if (lupdate_courant_dt) diffus_diffnd=diffus_diffnd + &
                                              (diffnd_anisotropic(1)*dline_1(:,1)**2 + &
                                               diffnd_anisotropic(2)*dline_1(:,2)**2 + &
                                               diffnd_anisotropic(3)*dline_1(:,3)**2)
          endif
!
          if (ldiffd_dusttogasratio) then
            if (ldustdensity_log) then
              fdiffd = fdiffd + diffnd_ndustspec(k)*(p%del2nd(:,k) - p%glnndglnrho(:,k) - p%del2lnrho)
            else
              fdiffd = fdiffd + diffnd_ndustspec(k)*(p%del2nd(:,k) - p%gndglnrho(:,k) - &
                       p%nd(:,k)*p%del2lnrho)
            endif
            if (lupdate_courant_dt) diffus_diffnd=diffus_diffnd+diffnd_ndustspec(k)*dxyz_2
          endif
!
          if (ldiffd_hyper3) then
            if (ldustdensity_log) then
              fdiffd = fdiffd + 1/p%nd(:,k)*diffnd_hyper3*p%del6nd(:,k)   !MR: a good approximation?
            else
              fdiffd = fdiffd + diffnd_hyper3*p%del6nd(:,k)
            endif
            if (lupdate_courant_dt) diffus_diffnd3=diffus_diffnd3+diffnd_hyper3*dxyz_6
          endif
!
          if (ldiffd_hyper3_polar) then
            do j=1,3
              call der6(f,ind(k),tmp1,j,IGNOREDX=.true.)
              fdiffd = fdiffd + diffnd_hyper3*pi4_1*tmp1*dline_1(:,j)**2
            enddo
            if (lupdate_courant_dt) diffus_diffnd3=diffus_diffnd3+diffnd_hyper3*pi4_1*dxmin_pencil**4
          endif
!
          if (ldiffd_hyper3_mesh) then
            do j=1,3
              call der6(f,ind(k),tmp1,j,IGNOREDX=.true.)
              fdiffd = fdiffd + diffnd_hyper3_mesh*pi5_1/60.*tmp1*dline_1(:,j)
            enddo
            if (lupdate_courant_dt) then 
              advec_hypermesh_nd=diffnd_hyper3_mesh*pi5_1*sqrt(dxyz_2)
              advec2_hypermesh=advec2_hypermesh+advec_hypermesh_nd**2
            endif
            if (headtt) print*,'dnd_dt: diffnd_hyper3_mesh=', diffnd_hyper3_mesh
          endif
!
          if (ldiffd_hyper3lnnd) then
            if (ldustdensity_log) then
              call del6(f,ind(k),tmp1)
              fdiffd = fdiffd + diffnd_hyper3*tmp1
            elseif (headtt) then
              call warning('dndmd_dt','del6lnnd not available for non-logarithmic dust density')
            endif
            if (lupdate_courant_dt) diffus_diffnd3=diffus_diffnd3+diffnd_hyper3*dxyz_6
          endif
!
          if (ldiffd_shock) then
            call dot_mn(p%gshock,p%gnd(:,:,k),gshockgnd)
            fdiffd = fdiffd + diffnd_shock*p%shock*p%del2nd(:,k) + diffnd_shock*gshockgnd
            if (lupdate_courant_dt) diffus_diffnd=diffus_diffnd+diffnd_shock*p%shock*dxyz_2
          endif

          if (lupdate_courant_dt) then 
            maxdiffus=max(maxdiffus,diffus_diffnd)
            maxdiffus3=max(maxdiffus3,diffus_diffnd3)
          endif
!
!  Add diffusion term.
!
          if (ldustdensity_log) then
            df(l1:l2,m,n,ilnnd(k)) = df(l1:l2,m,n,ilnnd(k)) + fdiffd
          else
            df(l1:l2,m,n,ind(k))   = df(l1:l2,m,n,ind(k))   + fdiffd
          endif
!
        enddo  ! do k=1,ndustspec
!
        if (lmdvar) df(l1:l2,m,n,imd) = df(l1:l2,m,n,imd) + diffmd*p%del2md
        if (lmice) df(l1:l2,m,n,imi) = df(l1:l2,m,n,imi) + diffmi*p%del2mi
!
      endif   ! if (.not.latm_chemistry .and. .not.dimensionality>0)

      if (.not.latm_chemistry) then
!
!  Apply border profile
!
        if (lborder_profiles) then
          do k=1,ndustspec
            call set_border_dustdensity(f,df,p,k)
          enddo
        endif
!
        if (ldust_cdtc) then
!
!  Maximum time step constrain is given by reac_dust*kern_max
!
          reac_dust=0.
          do k=1,ndustspec
!
!  calculate maximum of *relative* reaction rate
!
            reac_dust=max(reac_dust,p%nd(:,k))
          enddo
          reac_dust=reac_dust*Kern_max

        endif
      endif

      if (lspecial) call special_calc_dustdensity(f,df,p)

      if (ldustcoagulation .and. lcoala) then
        call coala_coagulation(df,p)
      endif
!
      call calc_diagnostics_dustdensity(f,p)

    endsubroutine dndmd_dt
!***********************************************************************
    subroutine get_glnnd_log(f,p,k,glnnd_k)
!
!  grad(ln nd) of species k for logarithmic dust density; reuses the glnnd
!  pencil if it has been calculated anyway.
!
      use Sub, only: grad
!
      real, contiguous,dimension(:,:,:,:) :: f
      type (pencil_case) :: p
      integer :: k
      real, dimension (nx,3) :: glnnd_k
!
      intent(in) :: f,p,k
      intent(out) :: glnnd_k
!
      if (lpencil(i_glnnd)) then
        glnnd_k=p%glnnd(:,:,k)
      else
        call grad(f,ilnnd(k),glnnd_k)
      endif
!
    endsubroutine get_glnnd_log
!***********************************************************************
    subroutine calc_diagnostics_dustdensity(f,p)
!
!  Diagnostic output
!
      use Diagnostics

      type (pencil_case) :: p
      real, contiguous,dimension(:,:,:,:) :: f

      integer :: k

      if (ldiagnos) then
!
!  do loop for dust species
!
        do k=1,ndustspec
!
          call sum_mn_name(p%md(:,k),idiag_mdm(k))
          call sum_mn_name(p%nd(:,k),idiag_ndm(k))
          if (idiag_nd2m(k)/=0) call sum_mn_name(p%nd(:,k)**2,idiag_nd2m(k))
          if (idiag_ndmin(k)/=0) call max_mn_name(-p%nd(:,k),idiag_ndmin(k),lneg=.true.)
          call max_mn_name(p%nd(:,k),idiag_ndmax(k))
          call sum_mn_name(p%rhod(:,k),idiag_rhodm(k))
          if (idiag_rhodmin(k)/=0) call max_mn_name(-p%rhod(:,k),idiag_rhodmin(k),lneg=.true.)
          call max_mn_name(p%rhod(:,k),idiag_rhodmax(k))
          call sum_mn_name(p%divud(:,k),idiag_divud2m(k))
!
!  rms of dust-to-gas ratio
!
          if (idiag_epsdrms(k)/=0) call sum_mn_name(p%epsd(:,k)**2,idiag_epsdrms(k),lsqrt=.true.)
!
!  mean of dust-to-gas ratio
!
          call sum_mn_name(p%epsd(:,k),idiag_epsdm(k))
!
!  max of dust-to-gas ratio
!
          call max_mn_name(p%epsd(:,k),idiag_epsdmax(k))
!
!  min of dust-to-gas ratio
!
          if (idiag_epsdmin(k)/=0) call max_mn_name(-p%epsd(:,k),idiag_epsdmin(k),lneg=.true.)
!
          if (idiag_ndmt/=0) then
            if (lfirstpoint .and. k/=1) then
              lfirstpoint = .false.
              call sum_mn_name(p%nd(:,k),idiag_ndmt)
              lfirstpoint = .true.
            else
              call sum_mn_name(p%nd(:,k),idiag_ndmt)
            endif
          endif
          if (idiag_rhodmt/=0) then
            if (lfirstpoint .and. k/=1) then
              lfirstpoint = .false.
              call sum_mn_name(p%md(:,k)*p%nd(:,k),idiag_rhodmt)
              lfirstpoint = .true.
            else
              call sum_mn_name(p%md(:,k)*p%nd(:,k),idiag_rhodmt)
            endif
          endif
          if (idiag_rhoimt/=0) then
            if (lfirstpoint .and. k/=1) then
              lfirstpoint = .false.
              call sum_mn_name(f(l1:l2,m,n,imi(k))*p%nd(:,k),idiag_rhoimt)
              lfirstpoint = .true.
            else
              call sum_mn_name(f(l1:l2,m,n,imi(k))*p%nd(:,k),idiag_rhoimt)
            endif
          endif
!
! If 1d averages are calculated first
!
          if (l1davgfirst) then
            if (idiag_rhodmz(k)/=0) call xysum_mn_name_z(p%nd(:,k)*p%md(:,k),idiag_rhodmz(k))
            if (idiag_ndmx(k)/=0) call yzsum_mn_name_x(p%nd(:,k)*p%md(:,k),idiag_ndmx(k))
            if (idiag_ndmz(k)/=0) call xysum_mn_name_z(p%nd(:,k)*p%md(:,k),idiag_ndmz(k))
          endif
        enddo    !do k=1,ndustspec
!
        if (idiag_MMxm/=0) call sum_mn_name(spread(momcons_sum_x,1,nx), idiag_MMxm)
        if (idiag_MMym/=0) call sum_mn_name(spread(momcons_sum_y,1,nx), idiag_MMym)
        if (idiag_MMzm/=0) call sum_mn_name(spread(momcons_sum_z,1,nx), idiag_MMzm)
        if (idiag_KKm/=0) call sum_mn_name(spread((-dndfac_sum/nx),1,nx), idiag_KKm)
        if (idiag_KK2m/=0) call sum_mn_name(spread((-dndfac_sum2/nx),1,nx), idiag_KK2m)
        if (idiag_adm/=0)  &
          call sum_mn_name(sum(spread((md/(4/3.*pi*rhods))**(1/3.),1,nx)*p%nd,2)/sum(p%nd,2), idiag_adm)
        if (idiag_mdmtot/=0) call sum_mn_name(sum(spread(md,1,nx)*p%nd,2), idiag_mdmtot)
!
!  compute moments, works independently of lmdvar
!
        do k=0,mmom
          if (idiag_rmom(k)/=0) call sum_mn_name(sum(p%md**(k/3.)*p%nd,2),idiag_rmom(k))
          if (idiag_admom(k)/=0) then
            if (lradius_binning) then
               !call sum_mn_name(sum(p%ad**k*p%nd,2)*dlnad,idiag_admom(k))
              ! 2024-06-14/AB: the thing above seems wrong, and would affect earlier work.
               call sum_mn_name(sum(p%ad**k*p%nd,2)*dustbin_width,idiag_admom(k))
            else
              if (llog10_for_admom_above10.and.k>10) then
                call sum_mn_name(sum(p%ad**k*p%nd,2),idiag_admom(k),llog10=.true.)
              else
                call sum_mn_name(sum(p%ad**k*p%nd,2),idiag_admom(k))
              endif
            endif
          endif
        enddo
      endif
!
!  2d-averages
!
      if (l2davgfirst) then
        call zsum_mn_name_xy(p%nd(:,1),idiag_ndmxy)
        call zsum_mn_name_xy(p%rhod(:,1),idiag_rhodmxy)
      endif
!
    endsubroutine calc_diagnostics_dustdensity
!***********************************************************************
    subroutine set_border_dustdensity(f,df,p,k)
!
!  Calculates the driving term for the border profile
!  of the lnrho variable.
!
!  28-jul-06/wlad: coded
!
      use BorderProfiles,  only: border_driving,set_border_initcond
!
      real, contiguous,dimension(:,:,:,:) :: f
      real, contiguous,dimension(:,:,:,:) :: df
      real, dimension (nx) :: f_target
      type (pencil_case)  :: p
      integer :: k
!
      select case (bordernd)
!
      case ('zero','0')
!
        if (ldustdensity_log) then
          f_target=0.
        else
          f_target=1.
        endif
        call border_driving(f,df,p,f_target,ind(k))
!
      case ('initial-condition')
        call set_border_initcond(f,ind(k),f_target)
        call border_driving(f,df,p,f_target,ind(k))
      endselect
!
    endsubroutine set_border_dustdensity
!***********************************************************************
    subroutine redist_mdbins(f)
!
!  Redistribute dust number density and dust density in mass bins
!
!
      real, contiguous,dimension(:,:,:,:) :: f
      real, dimension (nx,ndustspec) :: nd
      real, dimension (ndustspec) :: ndnew,mdnew,minew
      integer :: j,k,i_targ,l,lgh
      real, dimension(ndustspec) :: md
!
!  Loop over pencil
!
      do m=m1,m2; do n=n1,n2
        nd = f(l1:l2,m,n,ind)
        do l=1,nx
          lgh=l+nghost
          md = f(lgh,m,n,imd)
          if (lmice) mi = f(lgh,m,n,imi)
          mdnew = 0.5*(mdminus+mdplus)
          ndnew = 0.
          minew = 0.
!
!  Check for interval overflows on all species
!
          do k=1,ndustspec
            i_targ = k
            if (md(k) >= mdplus(k)) then     ! Gone to higher mass bin
              !do j=k+1,ndustspec+1
!AXEL: this writes out of bounds
              do j=k+1,ndustspec
                i_targ = j
                if (md(k) >= mdminus(j) .and. md(k) < mdplus(j)) exit
              enddo
            elseif (md(k) < mdminus(k)) then ! Gone to lower mass bin
              !do j=k-1,0,-1
!AXEL: this writes out of bounds
              do j=k-1,1,-1
                i_targ = j
                if (md(k) >= mdminus(j) .and. md(k) < mdplus(j)) exit
              enddo
            endif
!
!  Top boundary overflows are ignored
!
            if (i_targ >= ndustspec) i_targ = ndustspec
!
!  Put all overflowing grains into relevant interval
!
            if (i_targ >= 1 .and. nd(l,k)/=0.) then
              mdnew(i_targ) = (nd(l,k)*md(k) + ndnew(i_targ)*mdnew(i_targ))/(nd(l,k) + ndnew(i_targ))
              if (lmice) minew(i_targ) = (nd(l,k)*mi(k) + &
                                         ndnew(i_targ)*minew(i_targ))/(nd(l,k) + ndnew(i_targ))
              ndnew(i_targ) = ndnew(i_targ) + nd(l,k)
            elseif (i_targ == 0) then        !  Underflow below lower boundary
              if (lpscalar_nolog) then
                f(lgh,m,n,ilncc) = f(lgh,m,n,ilncc) + nd(l,k)*md(k)*unit_md*exp(-f(lgh,m,n,ilnrho))
              elseif (lpscalar) then
                f(lgh,m,n,ilncc) = log(exp(f(lgh,m,n,ilncc)) + &
                                   nd(l,k)*md(k)*unit_md*exp(-f(lgh,m,n,ilnrho)))
              endif
            endif
          enddo
          f(lgh,m,n,ind) = ndnew
          f(lgh,m,n,imd) = mdnew
          if (lmice) f(lgh,m,n,imi) = minew
        enddo
      enddo; enddo
!
    endsubroutine redist_mdbins
!***********************************************************************
    subroutine dust_condensation(f,df,p,mfluxcond)
!
!  dust_condensation_lmdvar is the old dust_condensation routine.
!  For lmdvar=.false., we use an advection formalism in mass space.
!
      real, contiguous,dimension(:,:,:,:) :: f
      real, contiguous,dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real, dimension (nx) :: mfluxcond
!
      if (lmdvar) then
        call dust_condensation_lmdvar(f,df,p,mfluxcond)
      else
        call dust_condensation_nolmdvar(f,df,p,mfluxcond)
      endif
!
    endsubroutine dust_condensation
!***********************************************************************
    subroutine dust_condensation_nolmdvar(f,df,p,mfluxcond)
!
!  Calculate condensation of dust on existing dust surfaces
!  a*adot = GS
!  m = (4pi/3) rhow a^3
!  mdot = 4pi rhow a^2 adot = 4pi rhow a GS
!  lambda = mdot/m = 3 GS/a^2, and GS = mfluxcond
!  This is not executed with Natalia's version.
!
!  27-jan-15/axel+nils: coded
!
      real, contiguous,dimension(:,:,:,:) :: f
      real, contiguous,dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real, dimension (nx) :: mfluxcond, mfluxcondp, mfluxcondm, cc_tmp
      real, dimension (nx) :: coefkp, coefkm, coefk0
      real :: dampfact
      integer :: k
!
!  Calculate mass flux of condensing monomers
!  But only if not lsemi_chemistry, because then we run Natalia's stuff.
!
      if (.not.lsemi_chemistry) then

        call get_mfluxcond(f,mfluxcond,p%rho,p%TT1,cc_tmp,p)
!
!  upwinding, first for radius bins
!
        if (lradius_binning) then
!
!  In the free molecule regime, there is no 1/r in the condensation.
!  For k=1, nothing needs to be done, unless we want to introduce damping.
!  This part is used for modeling of condensing species.
!
           if (lfree_molecule) then
              select case (dust_binning)
              case ('lin_radius')
                 do k=2,ndustspec-1
                    coefkm=mfluxcond/dustbin_width
                    df(l1:l2,m,n,ind(k)) = df(l1:l2,m,n,ind(k)) &
                         -coefkm*(f(l1:l2,m,n,ind(k))-f(l1:l2,m,n,ind(k-1)))
                 enddo
              case ('log_radius')
                 do k=2,ndustspec-1
                    coefkm=2.*mfluxcond/(dustbin_width*(ad(k)+ad(k-1)))
                    df(l1:l2,m,n,ind(k)) = df(l1:l2,m,n,ind(k)) &
                         -coefkm*(f(l1:l2,m,n,ind(k))-f(l1:l2,m,n,ind(k-1)))
                 enddo
              endselect
          else
!
!  Alternative I (does not work when coagulation is also used).
!  Start with the first mass bin...
!
            k=1
            mfluxcondp=(abs(mfluxcond)-mfluxcond)
            mfluxcondm=(abs(mfluxcond)+mfluxcond)
            coefkp=.5*mfluxcondp/(ad(k+1)-ad(k))
            coefk0=  -mfluxcondm/ ad(k)-coefkp
            df(l1:l2,m,n,ind(k)) = df(l1:l2,m,n,ind(k)) &
                                  +coefkp*f(l1:l2,m,n,ind(k+1))/ad(k+1) &
                                  +coefk0*f(l1:l2,m,n,ind(k))  /ad(k)
!
!  Finish with the last mass bin...
!
            k=ndustspec
            mfluxcondm=(abs(mfluxcond)+mfluxcond)
            coefkm=.5*mfluxcondm/(ad(k)-ad(k-1))
            coefk0=  -mfluxcondp/ ad(k)-coefkm
            df(l1:l2,m,n,ind(k)) = df(l1:l2,m,n,ind(k)) &
                                  +coefkm*f(l1:l2,m,n,ind(k-1))/ad(k-1) &
                                  +coefk0*f(l1:l2,m,n,ind(k))  /ad(k)
!
!  ... then loop over mass bins
!
            do k=2,ndustspec-1
              mfluxcondp=(abs(mfluxcond)-mfluxcond)
              mfluxcondm=(abs(mfluxcond)+mfluxcond)
              coefkp=+.5*mfluxcondp/(ad(k+1)-ad(k))
              coefkm=+.5*mfluxcondm/(ad(k)-ad(k-1))
              coefk0=-(coefkp+coefkm)
              df(l1:l2,m,n,ind(k)) = df(l1:l2,m,n,ind(k)) &
                                    +coefkp*f(l1:l2,m,n,ind(k+1))/ad(k+1) &
                                    +coefkm*f(l1:l2,m,n,ind(k-1))/ad(k-1) &
                                    +coefk0*f(l1:l2,m,n,ind(k))  /ad(k)
            enddo
          endif
!
!  same but for mass bins
!
        else
!
!  in the free molecule regime, there is no 1/r in the condensation.
!  For k=1, nothing needs to be done, unless we want to introduce damping.
!  This part is used for modeling of condensing species.
!
          if (lfree_molecule) then
            do k=2,ndustspec-1
              coefk0=mfluxcond/dustbin_width
              df(l1:l2,m,n,ind(k)) = df(l1:l2,m,n,ind(k)) &
                -coefk0*(f(l1:l2,m,n,ind(k))-f(l1:l2,m,n,ind(k-1)))
            enddo
          else
!
!  Alternative II (lradius_binning=F; preferred when coagulation is also used).
!  Must not use llin_radiusbins=T with lradius_binning=F'.
!
!  Define empirical damping factor (scaling with dlnmd to be checked).
!
            dampfact=.1/dlnmd*3.
!
!  Start with the first mass bin...
!
            k=1
            mfluxcondp=(abs(mfluxcond)-mfluxcond)
            mfluxcondm=(abs(mfluxcond)+mfluxcond)
            coefkp=.5*mfluxcondp/dlnmd*3.
            coefk0=  -mfluxcondm*dampfact-coefkp
            df(l1:l2,m,n,ind(k))=df(l1:l2,m,n,ind(k))+coefkp*f(l1:l2,m,n,ind(k+1))/ad(k+1)**2 &
                                                     +coefk0*f(l1:l2,m,n,ind(k))  /ad(k)  **2
!
!  Finish with the last mass bin...
!
            k=ndustspec
            mfluxcondm=(abs(mfluxcond)+mfluxcond)
            coefkm=.5*mfluxcondm/dlnmd*3.        
            if (lzero_upper_kern) then
              coefk0 = 0.
            else
              coefk0 = -mfluxcondp*dampfact-coefkm
            endif
            df(l1:l2,m,n,ind(k))=df(l1:l2,m,n,ind(k))+coefkm*f(l1:l2,m,n,ind(k-1))/ad(k-1)**2 &
                                                     +coefk0*f(l1:l2,m,n,ind(k))  /ad(k)  **2
!
!  ... then loop over mass bins; note that dlnm/dr = 3/r.
!
            do k=2,ndustspec-1
              mfluxcondp=(abs(mfluxcond)-mfluxcond)
              mfluxcondm=(abs(mfluxcond)+mfluxcond)
              coefkp=+.5*mfluxcondp/dlnmd*3.
              coefkm=+.5*mfluxcondm/dlnmd*3.
              coefk0=-(coefkp+coefkm)
              df(l1:l2,m,n,ind(k)) = df(l1:l2,m,n,ind(k)) &
                                    +coefkp*f(l1:l2,m,n,ind(k+1))/ad(k+1)**2 &
                                    +coefkm*f(l1:l2,m,n,ind(k-1))/ad(k-1)**2 &
                                    +coefk0*f(l1:l2,m,n,ind(k))  /ad(k)  **2
            enddo
!
          endif
        endif
      endif
!
    endsubroutine dust_condensation_nolmdvar
!***********************************************************************
    subroutine dust_condensation_lmdvar(f,df,p,mfluxcond)
!
!  Calculate condensation of dust on existing dust surfaces
!
      real, contiguous,dimension(:,:,:,:) :: f
      real, contiguous,dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      real, dimension (nx) :: mfluxcond, cc_tmp
      real :: dmdfac
      integer :: k,l,lgh
!
!  Calculate mass flux of condensing monomers
!
! NILS: I don't undestand where cc_tmp comes from - it seems to me that
! NILS: it is not defined anywhere.....
        call get_mfluxcond(f,mfluxcond,p%rho,p%TT1,cc_tmp,p)
!
!  Loop over pencil
!
        if (dust_chemistry=='simplified') then
          do l=1,nx
            lgh=l+nghost
            do k=1,ndustspec
              df(lgh,m,n,imd(k)) = df(lgh,m,n,imd(k)) + 4*pi*ad(k)*p%rho(l)*mfluxcond(l)
            enddo
          enddo
        else
          do l=1,nx
            lgh=l+nghost
            do k=1,ndustspec
              dmdfac = surfd(k)*mfluxcond(l)/unit_md
              if (lmice) then
                if (p%mi(l,k) + dt_beta_ts(itsub)*dmdfac < 0.) dmdfac = -p%mi(l,k)/dt_beta_ts(itsub)
              endif
              if (cc_tmp(l) < 1e-6 .and. dmdfac > 0.) dmdfac=0.
              if (lmice) df(lgh,m,n,imi(k)) = df(lgh,m,n,imi(k)) + dmdfac
              df(lgh,m,n,imd(k)) = df(lgh,m,n,imd(k)) + dmdfac
!
! NB: it is should be changed for the chemistry case
! one needs to make the corresponding pencil
!
!          if (lpscalar_nolog) then
!            df(3+l,m,n,ilncc) = df(3+l,m,n,ilncc) - &
!                p%rho1(l)*dmdfac*p%nd(l,k)*unit_md
!          elseif (lpscalar) then
!            df(3+l,m,n,ilncc) = df(3+l,m,n,ilncc) - &
!                p%rho1(l)*dmdfac*p%nd(l,k)*unit_md*p%cc1(l)
!          endif
!
            enddo
          enddo
        endif
!
    endsubroutine dust_condensation_lmdvar
!***********************************************************************
    subroutine get_mfluxcond(f,mfluxcond,rho,TT1,cc,p)
!
!  Calculate mass flux of condensing monomers
!
      use Diagnostics, only: max_mn_name, sum_mn_name
      use EquationOfState, only: getmu,eoscalc,getpressure
      use Chemistry, only: find_species_index, condensing_species_rate
!
      real, contiguous,dimension(:,:,:,:) :: f
      real, dimension (nx) :: mfluxcond,rho,TT1,cc
      type (pencil_case) :: p

      real, dimension (nx) :: supsatratio1,pp,ppmon,ppsat,vth
      real :: mu
!
      select case (dust_chemistry)
!
      case ('ice')
        call getmu(f,mu)    ! get mu from eos module
        call eoscalc(ilnrho_ss,f(l1:l2,m,n,ilnrho),f(l1:l2,m,n,iss),pp=pp)
        ppmon = pp*cc*mu/mumon
        ppsat = 6.035e12*exp(-5938*TT1)
        vth = real((3*k_B/(TT1*mmon))**0.5)
        supsatratio1 = ppsat/ppmon
!
        mfluxcond = vth*cc*rho*(1-supsatratio1)
        if (ldiagnos) then
          if (idiag_ssrm/=0)   call sum_mn_name(1/supsatratio1,idiag_ssrm)
          if (idiag_ssrmax/=0) call max_mn_name(1/supsatratio1,idiag_ssrmax)
        endif
      case ('aerosol')
!        if (it == 1) call getmu_array(f,mu1_array)
!        call eoscalc(ilnrho_ss,f(l1:l2,m,n,ilnrho),f(l1:l2,m,n,iss),pp=pp)
!        call getpressure(ppmon,1./TT1,rho,p%mu1)
        ppmon=p%pp
        ppsat = 6.035e12*exp(-5938*TT1)
        vth = real((3*k_B/(TT1*mmon))**0.5)
        supsatratio1 = ppsat/ppmon
!
        mfluxcond = vth*cc*rho*(1-supsatratio1)
        if (ldiagnos) then
          if (idiag_ssrm/=0)   call sum_mn_name(1/supsatratio1,idiag_ssrm)
          if (idiag_ssrmax/=0) call max_mn_name(1/supsatratio1,idiag_ssrmax)
        endif
!
!  Condensation obtained from passive scalar equation.
!
      case ('pscalar')
        if (lpscalar_nolog) then
          mfluxcond=G_condensparam*f(l1:l2,m,n,icc)
        elseif (lpscalar) then
          mfluxcond=G_condensparam*exp(f(l1:l2,m,n,ilncc))
        endif
!
!  Condensation obtained from passive scalar equation.
!
      case ('condensing_species_test')
        mfluxcond=G_condensparam
!
      case ('condensing_species')
        call condensing_species_rate(p,mfluxcond)
!
!  Assume a hat(om*t) time behavior
!
      case ('hat(om*t)')
        mfluxcond=real(GS_condensparam0+GS_condensparam*tanh(20.*cos(supsatratio_omega*t)))
!
!  Assume a cos(om*t) time behavior
!
      case ('cos(om*t)')
        mfluxcond=real(GS_condensparam0+GS_condensparam*cos(supsatratio_omega*t))
!
!  Allow only positive values (but commented out now).
!
      case ('simplified')
        mfluxcond=GS_condensparam

      case default
        call fatal_error('get_mfluxcond','no such dust_chemistry: '//trim(dust_chemistry))
      endselect
!
    endsubroutine get_mfluxcond
 !***********************************************************************
    subroutine dustdensity_before_boundary(f)
!
!  Check for dust grain mass interval overflows and redistribute mdbins.
!
      real, contiguous,dimension(:,:,:,:) :: f
!
      if (.not. lchemistry) then
        call null_dust_vars(f)
        if (lmdvar .and. lfirst) call redist_mdbins(f)
      endif

    endsubroutine dustdensity_before_boundary
!***********************************************************************
    subroutine dustdensity_after_boundary(f)
!
      use Quiet

      real, contiguous,dimension(:,:,:,:) :: f
!
! To start collision on the fly.
!
      if (t >= tstart_droplet_coagulation) lcalcdkern=.true. 

      call keep_compiler_quiet(f)

    endsubroutine dustdensity_after_boundary
!***********************************************************************
    subroutine get_deltavd_turbu(deltavd_turbu,l,i,j)
!
      real, intent(OUT) :: deltavd_turbu
      integer, intent(IN) :: l,i,j

      !
      !TP: this seems to be deprecated so put on comment to remove the dependency on tausd1 for now. Yell at me if you needed this.
      !
      !tl01=1/tl0
      !teta1=1/teta
      !if ( (tausd1(l,i) > tl01 .and. tausd1(l,j) > tl01) .and. &
      !     (tausd1(l,i) < teta1 .and. tausd1(l,j) < teta1)) then
      !  deltavd_turbu = ul0*3/(tausd1(l,j)/tausd1(l,i)+1.)*(1/(tl0*tausd1(l,j)))**0.5
      !elseif (tausd1(l,i) < tl01 .and. tausd1(1,j) > tl01 .or. &
      !    tausd1(l,i) > tl01 .and. tausd1(l,j) < tl01) then
      !  deltavd_turbu = ul0
      !elseif (tausd1(l,i) < tl01 .and. tausd1(l,j) < tl01) then
      !  deltavd_turbu = ul0*tl0*0.5*(tausd1(l,j) + tausd1(l,i))
      !elseif (tausd1(l,i) > teta1 .and. tausd1(l,j) > teta1) then
      !  deltavd_turbu = ueta/(teta+tini)*(tausd1(l,i)/tausd1(l,j)-1.)
      !else
      !  call fatal_error('get_deltavd_turbu','this should never happen')
      !endif
!
    endsubroutine get_deltavd_turbu
!***********************************************************************
    subroutine get_deltavd_turbu_ormel(deltavd_turbu,l,i,j,p)
!
      real, intent(OUT) :: deltavd_turbu
      integer, intent(IN) :: l,i,j
      type(pencil_case) :: p

      real, parameter :: yr        = 31556926.
      real, parameter :: u         = 1660538921e-33
      real, parameter :: mu_gas    = 23e-1
      real, parameter :: mh        = 100749e-5*1660538921e-33

      real :: nh,cs,Re,t_eta
      real :: ts_i,ts_j,ts_1,St_1,St_2,x_St,beta_St
      real :: res
      real :: t_dyn

      t_dyn = sqrt(3.*pi/(32.*G_newton_cgs*p%rho(l)))
      nh = p%rho(l)/(mu_gas*mh)
      cs = sqrt(gamma*k_B*p%TT(l)/(mu_gas*mh))        !sound speed
      Re = 62e6*sqrt(nh/1e5)*sqrt(p%TT(l)/10.)  !Reynolds number
      t_eta = t_dyn/sqrt(Re)

      !stopping times
      ts_i = sqrt(pi*gamma/8) * rhograin*ad(i)/(p%rho(l)*cs)
      ts_j = sqrt(pi*gamma/8) * rhograin*ad(j)/(p%rho(l)*cs)
      ts_1 = ts_i

      !stokes numbers
      St_1    = ts_i/t_dyn
      St_2    = ts_j/t_dyn

      !to symmetrize dv
      if (j > i) then
         ts_1    = ts_j
         St_1    = ts_j/t_dyn
         St_2    = ts_i/t_dyn
      endif

      x_St    = St_2/St_1

      beta_St = 3.2 - (1. + x_St) + 2./(1. + x_St) * (1./2.6 + x_St**3/(1.6 + x_St))

      if (ts_1 < t_eta) then
         if (abs(St_1 - St_2) < epsilon(St_1)) then
            res = 0.
         else
            res = alpha_turb * cs**2 * (St_1 - St_2)/(St_1 + St_2) * (St_1**2/(St_1 + 1./sqrt(Re)) + St_2**2/(St_2 + 1./sqrt(Re)))
         endif
      else if ( (t_eta <= ts_1) .and. (ts_1 < t_dyn) ) then
         res = alpha_turb * cs**2 * beta_St * St_1
      else
         res = alpha_turb * cs**2 * (1./(St_1 + 1.) + 1./(St_2 + 1.))
      endif
      deltavd_turbu = sqrt(res)
!
    endsubroutine get_deltavd_turbu_ormel
!***********************************************************************
     subroutine get_deltavd(l,i,j,deltavd,p)

      use Sub, only: dot2

      type(pencil_case) :: p
      integer :: l,i,j,lgh
      real :: deltavd,deltavd_therm
      real :: deltavd_turbu,fact
      real :: deltavd_drift2, deltavd_drift2a, deltavd_drift2b
      real :: ust
!
!  Relative macroscopic speed; allow for possibility of finite kernel
!  even for i=j if self-collisions are turned on (lself_collisions=T).
!
      lgh=l+nghost
      if (lself_collisions) then
        if (i==j) then
          select case (self_collisions)
          case ('average')
            fact=.5*self_collision_factor
            call dot2(fact*(p%uud(l,:,j)+p%uud(l,:,i)),deltavd_drift2)
          case ('neighbor')
            fact=self_collision_factor
            if (i==1) then
              call dot2(fact*(p%uud(l,:,i+1)-p%uud(l,:,i)),deltavd_drift2)
            elseif (i==ndustspec) then
              call dot2(fact*(p%uud(l,:,i-1)-p%uud(l,:,i)),deltavd_drift2)
            else
              fact=.5*self_collision_factor
              call dot2(fact*(p%uud(l,:,i+1)-p%uud(l,:,i)),deltavd_drift2a)
              call dot2(fact*(p%uud(l,:,i-1)-p%uud(l,:,i)),deltavd_drift2a)
              deltavd_drift2=deltavd_drift2a+deltavd_drift2b
            endif
          case ('neighbor_asymmetric')
            fact=self_collision_factor
            if (i==ndustspec) then
              call dot2(fact*(p%uud(l,:,i-1)-p%uud(l,:,i)),deltavd_drift2)
            else
              call dot2(fact*(p%uud(l,:,i+1)-p%uud(l,:,i)),deltavd_drift2)
            endif
          case default
            call fatal_error('dustdensity:coag_kernel','no such self_collisions: '// &
                             trim(self_collisions))
          endselect
        else
          call dot2(p%uud(l,:,i)-p%uud(l,:,j),deltavd_drift2)
        endif
      else
        call dot2(p%uud(l,:,i)-p%uud(l,:,j),deltavd_drift2)
      endif
!
!  Relative thermal speed is only important for very light particles
!  urms^2 = 8*kB*T/(pi*m_red)
!
      if (ldeltavd_thermal) then
        deltavd_therm = real(sqrt( 8*k_B/(pi*p%TT1(l))*(p%md(l,i)+p%md(l,j))/(p%md(l,i)*p%md(l,j)*unit_md) ))
      else
        deltavd_therm=0.
      endif
!
!  Relative turbulent speed depends on stopping time regimes
!
      if (ldeltavd_turbulent) then
        call get_deltavd_turbu(deltavd_turbu,l,i,j)
      elseif (ldeltavd_turbulent_ormel) then
        call get_deltavd_turbu_ormel(deltavd_turbu,l,i,j,p)
      else
        deltavd_turbu = 0.
      endif
!
!  Add all speed contributions quadratically
!
      deltavd = sqrt(deltavd_drift2+deltavd_therm**2+deltavd_turbu**2+deltavd_imposed**2)

!
!  Stick only when relative speed is below sticking speed
!
      if (ludstickmax) then
        ust = ustcst * (ad(i)*ad(j)/(ad(i)+ad(j)))**(2/3.) * &
              ((p%md(l,i)+p%md(l,j))/(p%md(l,i)*p%md(l,j)*unit_md))**(1/2.)
        if (deltavd > ust) deltavd = 0.
      endif

    endsubroutine get_deltavd
!***********************************************************************
    subroutine coag_kernel(p)
!
!  Calculate kernel of coagulation equation; collision rate = ni*nj*kernel
!
      type(pencil_case) :: p

      real, dimension (nx) :: TT,Kn, cor_factor, D_coeff, Di, Dk, Dik, KBC, vmean_i, vmean_k
      real, dimension (nx) :: vmean_ik, gamma_i, gamma_k, omega_i, omega_k, sigma_ik
!
      real :: deltavd
      real :: mu_air,rho_air, Rik 
      integer :: i,j,l,k,lgh
!
      if (ldustcoagulation) then
!
!  As a test, can set kernel to a constant 
!
        if (.not.lcalcdkern) then
          if (lpiecewise_constant_kernel) then
            dkern = dkern_cst
          else
            dkern = dkern_cst
            !TP: multiply by 0.5 here since I believe based on the code,
            !self-coagulation would be otherwise overcounted.
            do i=1,ndustspec
              dkern(:,i,i) = dkern(:,i,i)*0.5
            enddo
          endif
        else
!
          do l=1,nx
            lgh=l+nghost
            do i=1,ndustspec
              do j=i,ndustspec
               call get_deltavd(l,i,j,deltavd,p)
!
!  Calculate kernel
!
                if (lkernel_mean) then
!
!  Mean kernel for Smoluchowski equation.
!
                  dkern(l,i,j) = kernel_mean(i,j)
!
!  If nothing special is done, we will start to loose mass when the
!  larger particles reach the upper boundary. Set lzero_upper_kern=T
!  to make sure that no particles leave the upper boundary, and hence
!  that no mass is lost.
!
                elseif (lzero_upper_kern .and. (i >= ndustspec-1 .or. j >= ndustspec-1)) then
                  dkern(l,i,j) = 0.
                elseif (lno_deltavd) then
                  dkern(l,i,j) = scolld(i,j)*deltavd_const
                else
                  dkern(l,i,j) = scolld(i,j)*deltavd
                endif
!
                dkern(l,j,i) = dkern(l,i,j)
              enddo
            enddo
          enddo
        endif
      
      elseif (ldustcoagulation_simplified) then
!
!     this is calculation of the coagulation coeficient (kernel) according to Kulmala et al., 
!     Tellus (2001) 53B, 479-490 
!
!     air dynamic viscosity mu_air=0.02 (g/cm/s) and air density rho_air=0.12 (g/cm^3)  
!
        mu_air=2.e-4
        rho_air=1.2e-3 
        TT=1./p%TT1
        
        do i=1,ndustspec   
        do k=i,ndustspec 
!         
          Rik=dsize(i)+dsize(k)
!        
!     Knudsen number Kn 
!
          Kn=2.*mu_air/rho_air*sqrt(pi*2e-24/(2.8*k_B*TT))/(Rik/2.)
!
!     Cunningham correction factor cor_factor
!
          cor_factor=1.+Kn*(1.142+0.558*exp(-0.999/Kn))

          D_coeff=k_B*cor_factor*TT/(6.*pi*mu_air) 
          Di=D_coeff/dsize(i)
          Dk=D_coeff/dsize(k)
          Dik=(Di+Dk)
          KBC=4*pi*(dsize(i)+dsize(k))*(Di+Dk)
          vmean_i=sqrt(8.*k_B*TT/pi/(4./3*pi*dsize(i)**3))
          vmean_k=sqrt(8.*k_B*TT/pi/(4./3*pi*dsize(k)**3))
          vmean_ik=sqrt(vmean_i**2+vmean_k**2)
          gamma_i=8.*Di/pi/vmean_i
          gamma_k=8.*Dk/pi/vmean_k
          omega_i=((Rik+gamma_i)**3-(Rik**2+gamma_i**2)**1.5)/(3.*Rik*gamma_i)-Rik
          omega_k=((Rik+gamma_k)**3-(Rik**2+gamma_k**2)**1.5)/(3.*Rik*gamma_k)-Rik
          sigma_ik=sqrt(omega_i**2+omega_k**2)
!
          dkern(:,i,k)=KBC/( Rik/(Rik+sigma_ik) + 4.*Dik/(vmean_ik*Rik) )
!          
        enddo
        enddo
        
        do i=1,ndustspec   
        do k=1,i-1 
          dkern(:,i,k)=dkern(:,k,i)
        enddo
        enddo
!
      endif  ! if (ldustcoagulation_simplified)
!
    endsubroutine coag_kernel
!***********************************************************************
    subroutine dust_coagulation(f,df,p)
!
!  Dust coagulation due to collisional sticking.
!  The standard formulation is in terms of mass binning,
!  so the total particle number density is N = int n dlnm.
!  Here, n is however normalized as if dlnm=1, because N = sum n,
!  without any differential.
!  However, when doing also condensation, it is necessary
!  to use radius binning, i.e., N = int n da = int n*a dlnad.
!  This is now invoked by saying lradius_binning=T.
!
!   8-sep-16/axel: new momentum-conserving term
!
      real, contiguous,dimension(:,:,:,:) :: f
      real, contiguous,dimension(:,:,:,:) :: df
      type (pencil_case) :: p
!
      real :: dndfac, dndfaci, dndfacj, tmp
      real :: momcons_term_x,momcons_term_y,momcons_term_z
      integer :: i,j,k,l,lgh
      logical :: lmdvar_noevolve=.false.
!
!  Carry out integration over all bins.
!  dndfac_sum is used for diagnostics
!
      dndfac_sum=0.
      dndfac_sum2=0.
      momcons_sum_x=0.
      momcons_sum_y=0.
      momcons_sum_z=0.

      do l=1,nx
        lgh=l+nghost
        do i=1,ndustspec; do j=i,ndustspec
          dndfac = -dkern(l,i,j)*p%nd(l,i)*p%nd(l,j)
          if (lmomcons2) then
            dndfaci = -dkern(l,i,j)*p%nd(l,j)
            dndfacj = -dkern(l,i,j)*p%nd(l,j)
          endif
          dndfac_sum = dndfac_sum + dndfac
          !dndfac_sum2= dndfac_sum2+ dndfac
!
!  do second term (with minus sign, which is in dndfac factor):
!    - fk \sum Kik fi term
!    - fk mk uk \sum Kik fi term
!  It is done twice for a triangle, but since the array is symmetric
!  in i and j, we get twice half the part, which is the full part.
!
          if (dndfac/=0.0) then
            if (lradius_binning) then
              df(lgh,m,n,ind(i)) = df(lgh,m,n,ind(i)) + dndfac*p%ad(l,i)*dlnad
              df(lgh,m,n,ind(j)) = df(lgh,m,n,ind(j)) + dndfac*p%ad(l,j)*dlnad
            else
              df(lgh,m,n,ind(i)) = df(lgh,m,n,ind(i)) + dndfac
              df(lgh,m,n,ind(j)) = df(lgh,m,n,ind(j)) + dndfac
              if (lmomcons2) then
                df(lgh,m,n,iudz(i)) = df(lgh,m,n,iudz(i)) - dndfaci*f(lgh,m,n,iudz(i))
                df(lgh,m,n,iudz(j)) = df(lgh,m,n,iudz(j)) - dndfacj*f(lgh,m,n,iudz(j))
                !df(lgh,m,n,iudz(i)) = df(lgh,m,n,iudz(i)) - dndfac*f(lgh,m,n,iudz(i))/ &
                !  (p%md(l,i)*(p%nd(l,i)+dt*df(lgh,m,n,ind(i))))
                !df(lgh,m,n,iudz(j)) = df(lgh,m,n,iudz(j)) - dndfac*f(lgh,m,n,iudz(j))/ &
                !  (p%md(l,j)*(p%nd(l,j)+dt*df(lgh,m,n,ind(j))))
              endif
            endif
            !do k=j,ndustspec+1
!AB: the above line is from revision r3271 (2004-04-12).
!AB: but the index k=ndustspec+1 runs out of bounds, so I changed it.
            do k=j,ndustspec
              if (p%md(l,i) + p%md(l,j) >= mdminus(k) .and. p%md(l,i) + p%md(l,j) < mdplus(k)) then
                if (lmdvar) then
                  df(lgh,m,n,ind(k)) = df(lgh,m,n,ind(k)) - dndfac
                  dndfac_sum2= dndfac_sum2 - dndfac
                  if (.not.lmdvar_noevolve) then
                    if (p%nd(l,k) < ndmin_for_mdvar) then
                      f(lgh,m,n,imd(k)) = p%md(l,i) + p%md(l,j)
                    else
                      tmp=max(p%nd(l,k),epsi)
                      df(lgh,m,n,imd(k)) = df(lgh,m,n,imd(k)) - &
                          (p%md(l,i) + p%md(l,j) - p%md(l,k))*1./tmp*dndfac
                          !(p%md(l,i) + p%md(l,j) - p%md(l,k))*1./p%nd(l,k)*dndfac
                    endif
                  endif
                  if (lmice) then
                    if (p%nd(l,k) == 0.) then
                      f(lgh,m,n,imi(k)) = p%mi(l,i) + p%mi(l,j)
                    else
                      df(lgh,m,n,imi(k)) = df(lgh,m,n,imi(k)) - (p%mi(l,i) + p%mi(l,j) - p%mi(l,k))* &
                                           1/p%nd(l,k)*dndfac
                    endif
                  endif
                  exit
                else
                  if (lradius_binning) then
                    df(lgh,m,n,ind(k)) = df(lgh,m,n,ind(k)) - dndfac*(p%md(l,i)+p%md(l,j))/p%md(l,k) &
                                        *(p%ad(l,k)/p%ad(l,j))**2*p%ad(l,i)*dlnad
                  else
                    df(lgh,m,n,ind(k)) = df(lgh,m,n,ind(k)) - dndfac*(p%md(l,i)+p%md(l,j))/p%md(l,k)
                    dndfac_sum2= dndfac_sum2 - dndfac
!
!  momentum conservation treatment (first term)
!  dvk/dt = 1/2 \sum Kij (mi*ui+mj*uj)/mk fi fj
!  Only the gain term is needed (i.e.; the loss term should NOT be included)
!
                    if (lmomcons2) then
                      df(lgh,m,n,iudz(k)) = df(lgh,m,n,iudz(k))+dndfac*(p%md(l,i)+p%md(l,j))/p%md(l,k) &
                          !*p%md(l,k)*f(lgh,m,n,iudz(k))/ &
                          !(p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                          *f(lgh,m,n,iudz(k))/((p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                    elseif (lmomcons3) then
                      momcons_term_x= -dndfac_sum2*f(lgh,m,n,iudx(i))/ &
                                       (p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                      df(lgh,m,n,iudx(k)) = df(lgh,m,n,iudx(k)) + momcons_term_x
!
                      momcons_term_y= -dndfac_sum2*f(lgh,m,n,iudy(i))/ &
                                      (p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                      df(lgh,m,n,iudy(k)) = df(lgh,m,n,iudy(k)) + momcons_term_y
!
                      momcons_term_z= -dndfac_sum2*f(lgh,m,n,iudz(i))/ &
                                      (p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                      df(lgh,m,n,iudz(k)) = df(lgh,m,n,iudz(k)) + momcons_term_z
!
                      momcons_sum_x=momcons_sum_x+momcons_term_x
                      momcons_sum_y=momcons_sum_y+momcons_term_y
                      momcons_sum_z=momcons_sum_z+momcons_term_z
                    elseif (lmomcons) then
                      momcons_term_x= -dndfac*(p%md(l,i)*f(lgh,m,n,iudx(i)) &
                                              +p%md(l,j)*f(lgh,m,n,iudx(j)) &
                                              -p%md(l,k)*f(lgh,m,n,iudx(k)))/ &
                                              (p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                      df(lgh,m,n,iudx(k)) = df(lgh,m,n,iudx(k)) + momcons_term_x
!
                      momcons_term_y= -dndfac*(p%md(l,i)*f(lgh,m,n,iudy(i)) &
                                              +p%md(l,j)*f(lgh,m,n,iudy(j)) &
                                              -p%md(l,k)*f(lgh,m,n,iudy(k)))/ &
                                              (p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                      df(lgh,m,n,iudy(k)) = df(lgh,m,n,iudy(k)) + momcons_term_y
!
                      if (lmomconsb) then
                        momcons_term_z= -dndfac*(2*p%md(l,i)*f(lgh,m,n,iudz(i)) &
                                                +2*p%md(l,j)*f(lgh,m,n,iudz(j)) &
                                                -(p%md(l,i)+p%md(l,j))*f(lgh,m,n,iudz(k)))/ &
                                                (p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                      else
                        momcons_term_z= -dndfac*(p%md(l,i)*f(lgh,m,n,iudz(i)) &
                                                +p%md(l,j)*f(lgh,m,n,iudz(j)) &
                                                -p%md(l,k)*f(lgh,m,n,iudz(k)))/ &
                                                (p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                      endif

                      df(lgh,m,n,iudz(k)) = df(lgh,m,n,iudz(k)) + momcons_term_z * momcons_term_frac
                      momcons_sum_x=momcons_sum_x+momcons_term_x
                      momcons_sum_y=momcons_sum_y+momcons_term_y
                      momcons_sum_z=momcons_sum_z+momcons_term_z

                    elseif (lmomcons3b) then
                      df(lgh,m,n,iudx(k)) = df(lgh,m,n,iudx(k))-dndfac*(p%md(l,i)*f(lgh,m,n,iudx(i)) &
                                           +p%md(l,j)*f(lgh,m,n,iudx(j)) &
                                           -((p%md(l,i)+p%md(l,j))*f(lgh,m,n,iudx(k))))/ &
                                           (p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                      df(lgh,m,n,iudy(k)) = df(lgh,m,n,iudy(k))-dndfac*(p%md(l,i)*f(lgh,m,n,iudy(i)) &
                                           +p%md(l,j)*f(lgh,m,n,iudy(j)) &
                                           -((p%md(l,i)+p%md(l,j))*f(lgh,m,n,iudy(k))))/ &
                                           (p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                      df(lgh,m,n,iudz(k)) = df(lgh,m,n,iudz(k))-dndfac*(p%md(l,i)*f(lgh,m,n,iudz(i)) &
                                           +p%md(l,j)*f(lgh,m,n,iudz(j)) &
                                           -((p%md(l,i)+p%md(l,j))*f(lgh,m,n,iudz(k))))/ &
                                           (p%md(l,k)*(p%nd(l,k)+dt*df(lgh,m,n,ind(k))))
                    endif
                  endif
                  exit
                endif
              endif
            enddo
          endif
        enddo; enddo
      enddo
!
    endsubroutine dust_coagulation
!***********************************************************************
    subroutine coala_coagulation(df,p)
!
!
!
      use Coala, only: coala_advance
      real, contiguous,dimension(:,:,:,:) :: df
      type (pencil_case) :: p
      integer :: i,j,l,lgh
      real, dimension(ndustspec) :: updated_nd,updated_rho
      real, dimension(ndustspec) :: new_rhod,new_nd
      real :: deltav(ndustspec,ndustspec)
      real, dimension(nx,3,ndustspec) :: old_uud

      if (llast) then
        do l=1,nx
          lgh=l+nghost
          do i=1,ndustspec
            updated_nd(i) = p%nd(l,i) + dt_beta_ts(itsub)*df(lgh,m,n,ind(i))
            updated_rho(i) = updated_nd(i)*md(i)
            old_uud(l,:,i) = p%uud(l,:,i)
            p%uud(l,:,i) = p%uud(l,:,i) + dt_beta_ts(itsub)*df(lgh,m,n,iudx(i):iudz(i))
          enddo
          do i=1,ndustspec
            do j=i,ndustspec
              call get_deltavd(l,i,j,deltav(i,j),p)
              deltav(j,i) = deltav(i,j)
            enddo
          enddo
          call coala_advance(updated_rho,rhodust_floor,deltav,new_rhod)
          do i=1,ndustspec
            new_nd(i) = new_rhod(i)/md(i)
            df(lgh,m,n,ind(i)) = 1/dt_beta_ts(itsub)*(new_nd(i)-p%nd(l,i))
            p%uud(l,:,i) = old_uud(l,:,i)
          enddo
        enddo
      endif

    endsubroutine coala_coagulation
!***********************************************************************
    subroutine read_dustdensity_init_pars(iomsg)
!
      use File_io, only: parallel_unit
!
      character(LEN=*), intent(out) :: iomsg
      integer :: iostat
!
      read(parallel_unit, NML=dustdensity_init_pars, IOSTAT=iostat, IOMSG=iomsg)
      if (iostat==0) iomsg=""
!
    endsubroutine read_dustdensity_init_pars
!***********************************************************************
    subroutine write_dustdensity_init_pars(unit)
!
      integer, intent(in) :: unit
!
      write(unit, NML=dustdensity_init_pars)
!
    endsubroutine write_dustdensity_init_pars
!***********************************************************************
    subroutine read_dustdensity_run_pars(iomsg)
!
      use File_io, only: parallel_unit
!
      character(LEN=*), intent(out) :: iomsg
      integer :: iostat
!
      read(parallel_unit, NML=dustdensity_run_pars, IOSTAT=iostat, IOMSG=iomsg)
      if (iostat==0) iomsg=""
!
    endsubroutine read_dustdensity_run_pars
!***********************************************************************
    subroutine write_dustdensity_run_pars(unit)
!
      integer, intent(in) :: unit
!
      write(unit, NML=dustdensity_run_pars)
!
    endsubroutine write_dustdensity_run_pars
!***********************************************************************
    subroutine null_dust_vars(f)
!
!  Force certain dust variables to be zero if they have become negative
!
      real, contiguous,dimension(:,:,:,:) :: f
!
      if (ldustnulling) then

        where (f(l1:l2,m1:m2,n1:n2,ind) < 0.) f(l1:l2,m1:m2,n1:n2,ind) = 0.

        if (lmice) then
          where (f(l1:l2,m1:m2,n1:n2,imi) < 0.) f(l1:l2,m1:m2,n1:n2,imi) = 0.
        endif

        if (lpscalar_nolog) then
          where (f(l1:l2,m1:m2,n1:n2,ilncc) < 0.) f(l1:l2,m1:m2,n1:n2,ilncc) = 1.e-6
        endif

      endif
!
    endsubroutine null_dust_vars
!***********************************************************************
    subroutine rprint_dustdensity(lreset,lwrite)
!
!  Reads and registers print parameters relevant for dust density.
!
!   3-may-02/axel: coded
!
      use Diagnostics, only: parse_name
      use FArrayManager, only: farray_index_append
      use General, only: itoa, loptest, get_species_nr
!
      logical :: lreset
      logical, optional :: lwrite
!
      integer :: iname, inamez, inamex, inamexy, k
      character (len=intlen) :: sdust
      character (len=fmtlen) :: sname
!
!  Write information to index.pro that should not be repeated for all species.
!
      if (loptest(lwrite)) call farray_index_append('ndustspec',ndustspec)
!
!  Reset everything in case of reset.
!
      if (lreset) then
        idiag_mdm=0; idiag_KKm=0; idiag_KK2m=0; idiag_MMxm=0; idiag_MMym=0; idiag_MMzm=0
        idiag_ndm=0; idiag_ndmin=0; idiag_ndmax=0; idiag_ndmt=0; idiag_rhodm=0
        idiag_rhodmin=0; idiag_rhodmax=0; idiag_rhodmxy=0; idiag_ndmxy=0
        idiag_nd2m=0; idiag_rhodmt=0; idiag_rhoimt=0; idiag_epsdrms=0
        idiag_epsdm=0; idiag_epsdmax=0; idiag_epsdmin=0
        idiag_rhodmz=0; idiag_ndmx=0; idiag_adm=0; idiag_mdmtot=0
        idiag_ndmz=0; idiag_rmom=0
        idiag_rmom=0; idiag_admom=0; idiag_divud2m=0
      endif
!
!  Loop over dust species (for species-dependent diagnostics).
!
      do k=1,ndustspec
        sdust=itoa(k-1)
        if (ndustspec == 1) sdust=''
!
!  iname runs through all possible names that may be listed in print.in
!
        if (lroot.and.ip<14) print*,'rprint_dustdensity: run through parse list'
        do iname=1,nname
          call parse_name(iname,cname(iname),cform(iname),'mdm'//trim(sdust),idiag_mdm(k))
          call parse_name(iname,cname(iname),cform(iname),'ndm'//trim(sdust),idiag_ndm(k))
          call parse_name(iname,cname(iname),cform(iname),'nd2m'//trim(sdust),idiag_nd2m(k))
          call parse_name(iname,cname(iname),cform(iname),'ndmin'//trim(sdust),idiag_ndmin(k))
          call parse_name(iname,cname(iname),cform(iname),'ndmax'//trim(sdust),idiag_ndmax(k))
          call parse_name(iname,cname(iname),cform(iname),'rhodm'//trim(sdust),idiag_rhodm(k))
          call parse_name(iname,cname(iname),cform(iname),'rhodmin'//trim(sdust),idiag_rhodmin(k))
          call parse_name(iname,cname(iname),cform(iname),'rhodmax'//trim(sdust),idiag_rhodmax(k))
          call parse_name(iname,cname(iname),cform(iname),'epsdrms'//trim(sdust),idiag_epsdrms(k))
          call parse_name(iname,cname(iname),cform(iname),'epsdm'//trim(sdust),idiag_epsdm(k))
          call parse_name(iname,cname(iname),cform(iname),'epsdmax'//trim(sdust),idiag_epsdmax(k))
          call parse_name(iname,cname(iname),cform(iname),'epsdmin'//trim(sdust),idiag_epsdmin(k))
          call parse_name(iname,cname(iname),cform(iname),'divud2m'//trim(sdust),idiag_divud2m(k))
        enddo
!
!  check for those quantities for which we want xy-averages
!
        do inamez=1,nnamez
          call parse_name(inamez,cnamez(inamez),cformz(inamez),'rhodmz'//trim(sdust), idiag_rhodmz(k))
          call parse_name(inamez,cnamez(inamez),cformz(inamez),'ndmz'//trim(sdust), idiag_ndmz(k))
        enddo
!
!  check for those quantities for which we want xy-averages
!
        do inamex=1,nnamex
          call parse_name(inamex,cnamex(inamex),cformx(inamex),'ndmx'//trim(sdust), idiag_ndmx(k))
        enddo
!
!  End loop over dust layers.
!
      enddo
!
!  Check for those quantities for which we want z-averages.
!
        do inamexy=1,nnamexy
          call parse_name(inamexy, cnamexy(inamexy), cformxy(inamexy),'rhodmxy', idiag_rhodmxy)
          call parse_name(inamexy, cnamexy(inamexy), cformxy(inamexy),'ndmxy', idiag_ndmxy)
        enddo
!
!  Check for those quantities for which we want video slices.
!
      do iname=1,nnamev
        sname=trim(cnamev(iname))
        if (sname(1:2)=='nd') then
          if (sname(3:5)=='max') then
            cformv(iname)='DEFINED'
          elseif (get_species_nr(sname,'nd',ndustspec,'rprint_dustdensity')>0) then
            cformv(iname)='DEFINED'
          endif
        endif
      enddo   
!
!  Non-species-dependent diagnostics.
!
      do iname=1,nname
        call parse_name(iname,cname(iname),cform(iname),'MMxm',idiag_MMxm)
        call parse_name(iname,cname(iname),cform(iname),'MMym',idiag_MMym)
        call parse_name(iname,cname(iname),cform(iname),'MMzm',idiag_MMzm)
        call parse_name(iname,cname(iname),cform(iname),'KKm',idiag_KKm)
        call parse_name(iname,cname(iname),cform(iname),'KK2m',idiag_KK2m)
        call parse_name(iname,cname(iname),cform(iname),'ndmt',idiag_ndmt)
        call parse_name(iname,cname(iname),cform(iname),'rhodmt',idiag_rhodmt)
        call parse_name(iname,cname(iname),cform(iname),'rhoimt',idiag_rhoimt)
        call parse_name(iname,cname(iname),cform(iname),'ssrm',idiag_ssrm)
        call parse_name(iname,cname(iname),cform(iname),'ssrmax',idiag_ssrmax)
        call parse_name(iname,cname(iname),cform(iname),'adm',idiag_adm)
        call parse_name(iname,cname(iname),cform(iname),'mdmtot',idiag_mdmtot)
        do k=0,mmom
          sdust=itoa(k)
          call parse_name(iname,cname(iname),cform(iname),'rmom'//trim(sdust),idiag_rmom(k))
          call parse_name(iname,cname(iname),cform(iname),'admom'//trim(sdust),idiag_admom(k))
        enddo
      enddo
!
    endsubroutine rprint_dustdensity
!***********************************************************************
    subroutine get_fslices_dustdensity(f,slices)
!
!     This subroutine is for slices that access primary variables directly from
!     the f-array (i.e. assign_slices_before_ts calls). All other slices (i.e.
!     assign_slices_after_ts calls) belong in get_slices_*.
!
!     09-Oct-2026/Kishore: added dummy
!
      real, dimension (mx,my,mz,mfarray) :: f
      type (slice_data) :: slices
!
      call keep_compiler_quiet(f)
      call keep_compiler_quiet(slices%ready)
!
    endsubroutine get_fslices_dustdensity
!***********************************************************************
    subroutine get_slices_dustdensity(f,slices)
!
!  Write slices for animation of Dustdensity variables.
!
!  26-jul-06/tony: coded
!
      use Slices_methods, only: assign_slices_scal

      real, contiguous,dimension(:,:,:,:) :: f
      type (slice_data) :: slices

      integer :: ispec
      character(LEN=fmtlen) :: sname
!
!  Loop over slices
!
      sname=trim(slices%name)
      if (sname=='ndmax') then

        if (lwrite_slice_yz) slices%yz =maxval(f(ix_loc,m1:m2  ,n1:n2  ,ind),dim=3)
        if (lwrite_slice_xz) slices%xz =maxval(f(l1:l2 ,iy_loc ,n1:n2  ,ind),dim=3)
        if (lwrite_slice_xy) slices%xy =maxval(f(l1:l2 ,m1:m2  ,iz_loc ,ind),dim=3)
        if (lwrite_slice_xy2)slices%xy2=maxval(f(l1:l2 ,m1:m2  ,iz2_loc,ind),dim=3)
        if (lwrite_slice_xy3)slices%xy3=maxval(f(l1:l2 ,m1:m2  ,iz3_loc,ind),dim=3)
        if (lwrite_slice_xy4)slices%xy4=maxval(f(l1:l2 ,m1:m2  ,iz4_loc,ind),dim=3)
        if (lwrite_slice_xz2)slices%xz2=maxval(f(l1:l2 ,iy2_loc,n1:n2  ,ind),dim=3)

        slices%ready=.true.
        return
!
!  Dustdensity.
!
      elseif (sname(1:2)=='nd') then

        if (sname(3:)=='') then
          ispec=1
        else                 ! slice name is "nd" followed by a number for the species 
          read(slices%name(3:),'(i3)') ispec
        endif
        call assign_slices_scal(slices,f,ind(ispec))
      endif
!
    endsubroutine get_slices_dustdensity
!***********************************************************************
    subroutine droplet_redistr(p,f,ppsf_full_i,dndr_dr, nd_substep, i)
!
!  Redistribution over the size in the atmospheric physics case
!
!  10-may-10/Natalia: coded
!
!      use General, only: spline, spline_derivative_double

      real, contiguous,dimension(:,:,:,:) :: f
      type (pencil_case) :: p
      real, dimension (nx,ndustspec) :: dndr_dr,ff_tmp
      real, dimension (nx,ndustspec) :: ppsf_full_i, nd_substep,  nd_new
      integer :: k, i, j, jj, kk1,kk2 !, ind_tmp=6
      real :: GS
!
      intent(in) :: ppsf_full_i, i
      intent(out) :: dndr_dr
!
      call keep_compiler_quiet(f)
      call keep_compiler_quiet(ppsf_full_i)
      call keep_compiler_quiet(i)

      if (ndustspec<3) then
        dndr_dr=0.  ! Initialize the "out" array
      else
!
        if (.not.lsemi_chemistry) then
          do k=1,ndustspec
            if (dsize(k) == 0.) call fatal_error('droplet_redistr','dsize has zero value(s)')
            do j = 1,nx
              if (p%ppsat(j) == 0.0) call fatal_error('droplet_redistr','p%pp has zero value(s)')
            enddo
          enddo
!
!  compute ff_tmp, which is a bit different from the earlier one.
!
!         do k=1,ndustspec
!           if (ldcore) then
!             ff_tmp(:,k)=f(l1:l2,m,n,idcj(k,i))*(p%ppwater/p%ppsat-ppsf_full_i(:,k)/p%ppsat)
!             ff_tmp0(:,k)=init_distr_ki(k,i)*(p%ppwater/p%ppsat-ppsf_full_i(:,k)/p%ppsat)
!           endif
!         enddo
        endif
!
        nd_new=p%nd
       
!       print*,'fgdfdfdffd',maxval(p%nd),maxval(nd_new), maxval(Nd_rho), maxval(CoagS), maxval(dkern)
!       print*,'fgdfdfdffd',maxval(CoagS),maxval(Nd_rho),maxval(p%nd)

        do jj=1,nx
        do k=1,ndustspec
!
!  The following corresponds to ff_tmp = G*S*n, but without 1/r factor here.
!  Need to define some quantity for (p%ppwater(jj)/p%ppsat(jj)-p%ppsf(jj,k)/p%ppsat(jj))
!
          if (dust_chemistry=='simplified' .or. dust_chemistry=='pscalar') then
            GS=G_condensparam*supsatratio_given
          else
            GS=(p%ppwater(jj)/p%ppsat(jj)-p%ppsf(jj,k)/p%ppsat(jj))
          endif
!
          if (lsubstep) then
            ff_tmp(jj,k)=nd_substep(jj,k)*GS
          else
            ff_tmp(jj,k)=nd_new(jj,k)*GS
          endif

        enddo
        enddo
!
!  dndr_dr = (d/dr)(GSn), where ff_tmp=GSn
!
        call deriv_size(ff_tmp,dndr_dr,dsize)
!
!   (d/dr)(GS/r) = -GSn/r^2 + (1/r)*(d/dr)(GSn)
!   where ff_tmp = GSn and dndr_dr=(d/dr)(GSn)
!
        do jj=1,nx
        do k=1,ndustspec
          dndr_dr(jj,k)=-1./dsize(k)**2*ff_tmp(jj,k)+dndr_dr(jj,k)/dsize(k)
        enddo
        enddo
!
! boundary onditions:
!
        if (ndustspec > 3) then
          kk1=ndustspec-2
          kk2=ndustspec
          do k = kk1,kk2
                dndr_dr(:,k)=0.
          enddo
        endif
!
      endif
!
    endsubroutine droplet_redistr
!***********************************************************************
    subroutine deriv_size(ff, dff_dr, dsize_loc)
!
!   Calculation of the derivative of the function ff on the size r
!   Compute dndr_dr = (d/dr)(GSn), where GSn = ff.
!
      real, dimension (nx,ndustspec) ::  ff,dff_dr
      real, dimension (ndustspec) :: dsize_loc

      integer :: k
      integer, parameter :: i1=1,i2=min(ndustspec,2),i3=min(ndustspec,3)
      integer, parameter :: ii1=ndustspec, ii2=max(ndustspec-1,1),ii3=max(ndustspec-2,1)
      real :: rr1=0.,rr2=0.,rr3=0.
      intent(in) :: ff, dsize_loc
      intent(out) :: dff_dr
      integer :: ndust_2nd_species
!
!  df/dx = y0*(2x-x1-x2)/(x01*x02)+y1*(2x-x0-x2)/(x10*x12)+y2*(2x-x0-x1)/(x20*x21)
!  Where: x01 = x0-x1, x02 = x0-x2, x12 = x1-x2, etc.
!
      if (ndustspec>=3) then

        rr1=dsize_loc(i1)
        rr2=dsize_loc(i2)
        rr3=dsize_loc(i3)
!
        dff_dr(:,i1) = (ff(:,i1)*(rr1-rr2+rr1-rr3)/((rr1-rr2)*(rr1-rr3))  &
                      - ff(:,i2)*(rr1-rr3)/((rr1-rr2)*(rr2-rr3)) &
                      + ff(:,i3)*(rr1-rr2)/((rr1-rr3)*(rr2-rr3)) )
!
!  interior points (second order)
!
        do k=2,ndustspec-1
!
          rr1=dsize_loc(k-1)
          rr2=dsize_loc(k)
          rr3=dsize_loc(k+1)
!
          dff_dr(:,k) =  ff(:,k-1)*(rr2-rr3)/((rr1-rr2)*(rr1-rr3)) &
                        +ff(:,k  )*(2*rr2-rr1-rr3)/((rr2-rr1)*(rr2-rr3)) &
                        +ff(:,k+1)*(2*rr2-rr1-rr2)/((rr3-rr1)*(rr3-rr2))
        enddo
!
        dff_dr(:,ndustspec)=-ff(:,ii3)*(rr2-rr3)/((rr1-rr2)*(rr1-rr3)) &
                            +ff(:,ii2)*(rr1-rr3)/((rr1-rr2)*(rr2-rr3)) &
                            -ff(:,ii1)*(rr1-rr3+rr2-rr3)/((rr1-rr3)*(rr2-rr3))
!
      elseif (ndustspec==2) then
        dff_dr(:,1) = (ff(:,min(ndustspec,2)) - ff(:,min(ndustspec,1)))/(dsize_loc(min(ndustspec,2))-dsize_loc(min(ndustspec,1)))
        ndust_2nd_species = min(ndustspec,2)
        dff_dr(:,ndust_2nd_species) = dff_dr(:,1)
      else
        dff_dr(:,1) = 0.
      endif

    endsubroutine deriv_size
!***********************************************************************
    subroutine droplet_init(f)
!
!  Initialization of the dust spot positions and dust distribution
!
!  10-may-10/Natalia: coded
!
      use General, only: random_number_wrapper
!
      real, contiguous,dimension(:,:,:,:) :: f

      integer :: k, j, j1,j2,j3, iii
      real :: spot_size=1., RR
      real, dimension (3,spot_number) :: spot_posit
      logical :: spot_exist=.true.
!
      spot_posit(:,:)=0.0
!
      do j=1,spot_number
        spot_exist=.true.
        if (nxgrid/=1) then
          call random_number_wrapper(spot_posit(1,j))
          spot_posit(1,j)=spot_posit(1,j)*Lxyz(1)
          print*,'positx',spot_posit(1,j),xyz0(1),Lxyz(1)
          if ((spot_posit(1,j)-1.5*spot_size<xyz0(1)) .or. &
            (spot_posit(1,j)+1.5*spot_size>xyz0(1)+Lxyz(1)))  &
            spot_exist=.false.
        endif
        if (nygrid/=1) then
          call random_number_wrapper(spot_posit(2,j))
          spot_posit(2,j)=spot_posit(2,j)*Lxyz(2)
         print*,'posity',spot_posit(2,j),xyz0(2),Lxyz(2)
          if ((spot_posit(2,j)-1.5*spot_size<xyz0(2)) .or. &
           (spot_posit(2,j)+1.5*spot_size>xyz0(2)+Lxyz(2)))  &
           spot_exist=.false.
        endif
        if (nzgrid/=1) then
          call random_number_wrapper(spot_posit(3,j))
          spot_posit(3,j)=spot_posit(3,j)*Lxyz(3)
          if ((spot_posit(3,j)-1.5*spot_size<xyz0(3)) .or. &
           (spot_posit(3,j)+1.5*spot_size>xyz0(3)+Lxyz(3)))  &
           spot_exist=.false.
        endif
!   spot_posit=[0,0,0]
!
!spot_posit(1,1)=2.
!spot_posit(1,2)=4.
!spot_posit(1,3)=7.
!
      iii=1
      do k=1,ndustspec
        do j1=1,mx; do j2=1,my; do j3=1,mz
!
          RR=(  x(j1)-spot_posit(1,j))**2 &
              +(y(j2)-spot_posit(2,j))**2 &
              +(z(j3)-spot_posit(3,j))**2
          RR=sqrt(RR)
!
          if ((RR<spot_size) .and. (spot_exist)) then
            f(j1,j2,j3,ind(k)) = -(1e11-1e3)*(dsize(k)-0.5*(dsize(ndustspec)+dsize(iii)))**2/ &
                                  (dsize(iii)-0.5*(dsize(ndustspec)+dsize(iii)))**2+1e11
          endif
!
        enddo; enddo; enddo
      enddo
      enddo
!
    endsubroutine droplet_init
!***********************************************************************
    subroutine copy_bcs_dust_short
!
!  Copy boundary conditions on first dust species to all others
!
! made from copy_bcs_dust. It is used if nodustvelocity
!
    integer :: k
!
    if (ndustspec>1) then
!
      bcx(ind) =  bcx(ind(1))
      bcy(ind) =  bcy(ind(1))
      bcz(ind) =  bcz(ind(1))
!
      if (lmdvar) then
        bcx(imd) =  bcx(imd(1))
        bcy(imd) =  bcy(imd(1))
        bcz(imd) =  bcz(imd(1))
      endif
!
      do k=1,2
!
        bcx12(ind,k) = bcx12(ind(1),k)
        bcy12(ind,k) = bcy12(ind(1),k)
        bcz12(ind,k) = bcz12(ind(1),k)
!
        if (lmdvar) then
          bcx12(imd,k) = bcx12(imd(1),k)
          bcy12(imd,k) = bcy12(imd(1),k)
          bcz12(imd,k) = bcz12(imd(1),k)
        endif
      enddo
      if (lroot) print*, 'copy_bcs_dust: Copied bcs on first dust species to all others'
    endif
!
    endsubroutine copy_bcs_dust_short
!***********************************************************************
    subroutine impose_dustdensity_floor(f)
!
!  Impose a minimum density by setting all lower densities to the minimum
!  value (density_floor). Useful for debugging purposes.
!
      real, contiguous,dimension(:,:,:,:), intent(inout) :: f
!
!  Impose the density floor.
!
      if (dustdensity_floor>0.) then
        if (ldustdensity_log) then
          where (f(:,:,:,ilnnd)<dustdensity_floor_log) f(:,:,:,ilnnd)=dustdensity_floor_log
        else
          where (f(:,:,:,ind)<dustdensity_floor) f(:,:,:,ind)=dustdensity_floor
        endif
      endif
!
    endsubroutine impose_dustdensity_floor
!***********************************************************************
    subroutine initnd_lognormal(f,loverwrite)
!
!  lognormal initial condition. Now as subroutine, so it can also be
!  called for reinitialization without replicating code.
!
      real, contiguous,dimension(:,:,:,:), intent(inout) :: f
      logical :: loverwrite
!
      real :: fac
      integer :: k, pow
!
!  Impose the density floor.
!
      if (lroot) then
        print*, 'init_nd: lognormal distribution in particle radius'
        print*, 'init_nd: amplnd   =',amplnd
        print*, 'init_nd: a0, a1, sigmad=',a0, a1, sigmad
      endif
      !
      ! Set correct power
      !
      select case (dust_binning)
      case ('lin_radius')
         pow=1
      case ('log_radius')
         pow=0
      endselect
!
!  loop through the dust bins
!
      do k=1,ndustspec
        if (a1 == 0) then
          if (lradius_binning) then
            fac=1./(sqrt(twopi)*sigmad*ad(k)**pow)
          else
            fac=dlnad/(sqrt(twopi)*sigmad)
          endif
          if (loverwrite) then
            f(:,:,:,ind(k))= amplnd*exp(-0.5*(alog(ad(k))-alog(a0))**2/sigmad**2)*fac
          else
            f(:,:,:,ind(k))=f(:,:,:,ind(k))+amplnd*exp(-0.5*(alog(ad(k))-alog(a0))**2/sigmad**2)*fac
          endif
        else
          call fatal_error('initnd_lognormal','no lognormal with a1/=1')
        endif
      enddo
!
    endsubroutine initnd_lognormal
!***********************************************************************
    subroutine pushpars2c(p_par)

    use Syscalls, only: copy_addr
    use General , only: string_to_enum

    integer, parameter :: n_pars=200
    integer(KIND=ikind8), dimension(n_pars) :: p_par

      call copy_addr(diffnd_hyper3,p_par(1))
      call copy_addr(diffnd_hyper3_mesh,p_par(2))
      call copy_addr(diffnd_shock,p_par(3))
      call copy_addr(diffmd,p_par(4))
      call copy_addr(diffmi,p_par(5))
      call copy_addr(ndmin_for_mdvar,p_par(6))
      call copy_addr(dkern_cst,p_par(7))

      ! these are compile-time params now
      !call copy_addr(ul0,p_par(8))
      !call copy_addr(tl0,p_par(9))
      !call copy_addr(teta,p_par(10))
      !call copy_addr(ueta,p_par(11))

      call copy_addr(deltavd_imposed,p_par(12))
      call copy_addr(rho_w,p_par(13))
      call copy_addr(dwater,p_par(14))
      call copy_addr(deltavd_const,p_par(15))
      call copy_addr(rgas,p_par(16))
      call copy_addr(m_w,p_par(17))
      call copy_addr(aa,p_par(18))
      call copy_addr(dt_substep,p_par(19))
      call copy_addr(momcons_term_frac,p_par(20))
      call copy_addr(iglobal_nd,p_par(21)) ! int
      call copy_addr(ludstickmax,p_par(22)) ! bool
      call copy_addr(lno_deltavd,p_par(23)) ! bool
      call copy_addr(ldustnucleation,p_par(24)) ! bool
      call copy_addr(lcalcdkern,p_par(25)) ! bool
      call copy_addr(ldustcontinuity,p_par(26)) ! bool
      call copy_addr(ldeltavd_thermal,p_par(27)) ! bool
      call copy_addr(ldeltavd_turbulent,p_par(28)) ! bool
      call copy_addr(ldust_cdtc,p_par(29)) ! bool
      call copy_addr(ldiffd_simplified,p_par(30)) ! bool
      call copy_addr(ldiffd_dusttogasratio,p_par(31)) ! bool
      call copy_addr(ldiffd_hyper3,p_par(32)) ! bool
      call copy_addr(ldiffd_hyper3lnnd,p_par(33)) ! bool
      call copy_addr(ldiffd_hyper3_polar,p_par(34)) ! bool
      call copy_addr(ldiffd_shock,p_par(35)) ! bool
      call copy_addr(ldiffd_hyper3_mesh,p_par(36)) ! bool
      call copy_addr(ldiffd_simpl_anisotropic,p_par(37)) ! bool
      call copy_addr(latm_chemistry,p_par(38)) ! bool
      call copy_addr(lsubstep,p_par(39)) ! bool
      call copy_addr(lnoaerosol,p_par(40)) ! bool
      call copy_addr(lnocondens_term,p_par(41)) ! bool
      call copy_addr(ldustcondensation_simplified,p_par(42)) ! bool
      call copy_addr(lsemi_chemistry,p_par(43)) ! bool
      call copy_addr(lradius_binning,p_par(44)) ! bool
      call copy_addr(lzero_upper_kern,p_par(45)) ! bool
      call copy_addr(ldustcoagulation_simplified,p_par(46)) ! bool
      call copy_addr(lself_collisions,p_par(47)) ! bool
      call copy_addr(lmice,p_par(48)) ! bool
      call copy_addr(lmomcons,p_par(49)) ! bool
      call copy_addr(lmomconsb,p_par(50)) ! bool
      call copy_addr(lmomcons2,p_par(51)) ! bool
      call copy_addr(lmomcons3,p_par(52)) ! bool
      call copy_addr(lmomcons3b,p_par(53)) ! bool
      call copy_addr(lkernel_mean,p_par(54)) ! bool
      call copy_addr(lpiecewise_constant_kernel,p_par(55)) ! bool
      call copy_addr(lfree_molecule,p_par(56)) ! bool
      call copy_addr(iadvec_ddensity,p_par(57)) ! int
      call copy_addr(kern_max,p_par(58))
      call copy_addr(g_condensparam,p_par(59))
      call copy_addr(supsatratio_given,p_par(60))
      call copy_addr(supsatratio_omega,p_par(61))
      call copy_addr(self_collision_factor,p_par(62))
      call copy_addr(dlnmd,p_par(63))
      call copy_addr(dlnad,p_par(64))
      call copy_addr(gs_condensparam,p_par(65))
      call copy_addr(gs_condensparam0,p_par(66))
      call string_to_enum(enum_self_collisions,self_collisions)
      call copy_addr(enum_self_collisions,p_par(67)) ! int
      call string_to_enum(enum_bordernd,bordernd)
      call copy_addr(enum_bordernd,p_par(68)) ! int
      call copy_addr(dsize,p_par(69)) ! (ndustspec)
      call copy_addr(diffnd_ndustspec,p_par(70)) ! (ndustspec)
      call copy_addr(mi,p_par(71)) ! (ndustspec)
      call copy_addr(diffnd_anisotropic,p_par(72)) ! real3
      call copy_addr(kernel_mean,p_par(73)) ! (ndustspec) (ndustspec)
      call copy_addr(lcondensing_species,p_par(74)) ! bool
      call copy_addr(ldeltavd_turbulent_ormel,p_par(75)) ! bool
      call copy_addr(gamma,p_par(76))
      call copy_addr(alpha_turb,p_par(77)) ! real dconst
      call copy_addr(rhodust_floor,p_par(78)) ! real dconst

      call keep_compiler_quiet(supsatfac)
      call keep_compiler_quiet(lkeepinitnd)

    endsubroutine pushpars2c
!***********************************************************************
endmodule Dustdensity
