! $Id$
!
!  Injects a polydisperse spray by continuous insertion of parcels
!  (initxxp='special', linsert_particles_continuously=T, initvvp='nothing',
!  initap='nothing'; needs PARTICLES_RADIUS and PARTICLES_NUMBER) from one of
!  two sources: a table of an axisymmetric inlet as a phase-Doppler traverse
!  gives it, or (lspray_sheet=T) the sheet model of a pressure-swirl nozzle.
!  Axis at spray_center; parcels move in the direction spray_dir (+1 or -1)
!  along z.  spray_z0 is the inlet plane (table: parcels start in spray_z0 to
!  spray_z0+spray_dz) or the orifice plane (sheet model).
!  The module provides the insertion rate (special_particles_insert_rate), so
!  particles_insert_rate need not be set; with the table a value set in run.in
!  is checked against the total number flux (relative tolerance
!  spray_rate_tol, < 0: no check), with the sheet model it must not be set.
!
!  Table file (list-directed, code units):
!    nr nd
!    dedge(1:nd+1)                        diameter bin edges
!    then nr blocks of 6 lines:
!      rlo rhi ndot                       ring bounds, number flux through the ring
!      cdf(1:nd)                          cumulative number fraction at the upper bin edges
!      umean(1:nd)                        class mean axial speed into the domain (> 0)
!      urms(1:nd)                         class axial rms
!      vmean(1:nd)                        class mean radial velocity (> 0 outward)
!      vrms(1:nd)                         class radial rms; also used for the tangential rms
!  The ring is drawn by number flux, r uniformly in area, the class from the
!  ring's cdf; velocities are Gaussian with the class values (interpolated in
!  r between ring centres with lspray_table_interp), the axial one drawn again
!  while <= 0 or above spray_umax (if > 0).
!
!  Sheet model: Senecal et al. (Int. J. Multiphase Flow 25, 1073, 1999;
!  equation numbers) and Schmidt et al. (SAE Paper 1999-01-0496), long waves:
!    V   = k_v sqrt(2 dp/rho_l), k_v = max(sheet_kv, (45)) (44, 45), or sheet_speed
!    t0  film thickness at the orifice, from
!          mdot = pi rho_l V cos(theta) t0 (d0-t0) (47)
!    h   = J/t (t: time since the orifice), J = mdot/(4 pi rho_l V^2 sin(theta))
!    L   = V tau, tau = [3 ln(eta_b/eta_0)]^(2/3) [J sigma/(Q^2 V^4 rho_l)]^(1/3),
!          Q = rho_g/rho_l (37)
!    d_L = sqrt(8 h_b/K_s), K_s = rho_g V^2/(2 sigma), h_b = J/tau (38, 40)
!    d_D = 1.88 d_L (1+3 Oh)^(1/6) (43)
!  A parcel is one droplet at the distance L to L+spray_dz from the edge of
!  the orifice (radius r0 = (d0-t0)/2), with speed V at a polar angle uniform
!  in theta +- sheet_disp_angle, no swirl.  The model takes the gas at rest
!  (relative speed V); the short-wave regime (rho_g V^2 h0/sigma >= 27/16 at
!  the orifice) stops the run.  Diameters from sheet_dmin to sheet_dmax (or,
!  Rosin-Rammler only, the cut at the mass fraction sheet_mass_eps), drawn by
!  number, x = d/delta:
!    sheet_size_dist='rosin-rammler'  x^(q-4) exp(-x^q), q = sheet_rr_q
!                    'lognormal'      exp(-(ln x)^2/(2 s^2))/x, s = sheet_ln_s
!                    'gen-gamma'      x^p exp(-x^q), p = sheet_gg_p, q = sheet_rr_q
!  with delta such that d_D is the Sauter mean of the droplets drawn
!  (sheet_size_role='sauter') or the mode of the Rosin-Rammler mass
!  distribution ('mode').  Insertion rate mdot/(rho_l pi/6 <d^3>), which
!  depends on sheet_dmin; it is the mass flow mdot only with one droplet per
!  parcel, np_swarm0 = 1/(dx dy dz) (not checked).  Not part of the published
!  model: the size forms other than Rosin-Rammler, the factors
!  sheet_thick_fac, sheet_length_fac and sheet_size_fac (1 as published;
!  sheet_thick_fac=2/cos^2(theta) gives Eq. 11 of Schmidt et al.),
!  sheet_disp_shape='normal' (polar angle normal, drawn again outside its
!  interval) and sheet_disp_origin='sheet' (start on the nominal cone, only the
!  direction scattered).  sheet_rr_q is not given in the two papers.
!
!  26-oct-26/nils: coded as initxxp='spray-table' in particles_dust.f90
!  12-nov-26/nils: moved to this special module (hook special_insert_particles)
!  18-dec-26/nils: sheet model (lspray_sheet); insertion rate from this module
!  18-dec-26/nils: sheet_disp_shape, sheet_disp_origin
!  19-dec-26/nils: sheet_size_dist, sheet_ln_s, sheet_gg_p, sheet_dmax
!
!** AUTOMATIC CPARAM.INC GENERATION ****************************
! Declare (for generation of special_dummies.inc) the number of f array
! variables and auxiliary variables added by this module
!
! CPARAM logical, parameter :: lspecial = .true.
!
! MVAR CONTRIBUTION 0
! MAUX CONTRIBUTION 0
!
!***************************************************************
!
module Special
!
  use Cdata
  use Quiet
  use Messages, only: fatal_error
  use Particles_cdata, only: ixp, iyp, izp, ivpx, ivpy, ivpz, iap
!
  implicit none
!
  include '../special.h'
!
  character (len=fnlen) :: spray_table_file='spray_inlet.dat'
  real, dimension(2) :: spray_center=(/0.,0./)   ! x, y of the spray axis
  real :: spray_z0=impossible                    ! start of the insertion layer in z
  real :: spray_dz=0.0                           ! its thickness
  real :: spray_dir=1.0                          ! +1: parcels move towards +z, -1: towards -z
  logical :: lspray_table_interp=.false.         ! class values interpolated in r between ring centres
  real :: spray_umax=0.0                         ! > 0: axial velocity resampled above this
  real :: spray_rate_tol=1.0e-3                  ! >= 0: relative tolerance on particles_insert_rate against the table
  real :: spray_ndot_tot=0.0                     ! total number flux of the table
!
!  Sheet model (lspray_sheet=T), see the header.
!
  logical :: lspray_sheet=.false.                ! spray from the sheet model instead of the table file
  real :: sheet_d0=0.0                           ! orifice diameter
  real :: sheet_mdot=0.0                         ! liquid mass flow
  real :: sheet_dp=0.0                           ! pressure drop over the nozzle (used if sheet_speed=0)
  real :: sheet_speed=0.0                        ! > 0: sheet speed given directly
  real :: sheet_kv=0.7                           ! velocity coefficient, lower bound
  real :: sheet_half_angle=0.0                   ! half angle of the cone [degrees]
  real :: sheet_disp_angle=10.0                  ! dispersion [degrees]: half width or standard deviation
  character (len=labellen) :: sheet_disp_shape='uniform'   ! polar angle: 'uniform' or 'normal'
  character (len=labellen) :: sheet_disp_origin='orifice'  ! scatter at the 'orifice' or at the end of the 'sheet'
  real :: sheet_rho_gas=0.0                      ! gas density; 0: rho0 of the equation of state
  real :: sheet_sigma=0.0                        ! surface tension
  real :: sheet_mu_liq=0.0                       ! dynamic viscosity of the liquid
  real :: sheet_lnamp=12.0                       ! ln(eta_b/eta_0)
  real :: sheet_thick_fac=1.0                    ! factor on the half thickness of the mass balance
  real :: sheet_length_fac=1.0                   ! factor on the breakup time and length
  real :: sheet_size_fac=1.0                     ! factor on d_D
  character (len=labellen) :: sheet_size_role='sauter'   ! 'sauter' or 'mode'
  real :: sheet_rr_q=3.5                         ! Rosin-Rammler exponent
  real :: sheet_dmin=0.0                         ! smallest droplet diameter
  integer :: sheet_nd=400                        ! number of size classes
  real :: sheet_mass_eps=1.0e-6                  ! mass fraction above the largest diameter
  character (len=labellen) :: sheet_size_dist='rosin-rammler'  ! 'rosin-rammler', 'lognormal' or 'gen-gamma'
  real :: sheet_ln_s=0.0                         ! 'lognormal': standard deviation of ln(d)
  real :: sheet_gg_p=2.0                         ! 'gen-gamma': exponent p of x^p exp(-x^q), q=sheet_rr_q
  real :: sheet_dmax=0.0                         ! > 0: largest diameter; 0: from sheet_mass_eps
  integer :: isheet_dist=1                       ! result: 1 Rosin-Rammler, 2 log-normal, 3 generalised gamma
  real :: sheet_V=0.0, sheet_L=0.0, sheet_r0=0.0 ! results: speed, breakup length, film radius at the orifice
  real :: sheet_ndot=0.0                         ! result: droplet number flow
  logical :: lsheet_normal=.false.               ! result: polar angle normally distributed
  logical :: lsheet_origin_end=.false.           ! result: droplets appear at the end of the sheet
  real :: sheet_alpha_min=0.0                    ! result: lower bound of the polar angle [rad]
!
  integer :: nr_spray=0, nd_spray=0
  real, allocatable, dimension(:)   :: spray_rlo, spray_rhi, spray_rc, spray_cdf_ring, spray_dedge
  real, allocatable, dimension(:,:) :: spray_cdf_d, spray_umean, spray_urms, spray_vmean, spray_vrms
!
  namelist /special_run_pars/ &
      spray_table_file, spray_center, spray_z0, spray_dz, spray_dir, lspray_table_interp, spray_umax, &
      spray_rate_tol, &
      lspray_sheet, sheet_d0, sheet_mdot, sheet_dp, sheet_speed, sheet_kv, sheet_half_angle, &
      sheet_disp_angle, sheet_disp_shape, sheet_disp_origin, sheet_rho_gas, sheet_sigma, sheet_mu_liq, &
      sheet_lnamp, sheet_thick_fac, sheet_length_fac, sheet_size_fac, sheet_size_role, sheet_rr_q, &
      sheet_dmin, sheet_nd, sheet_mass_eps, sheet_size_dist, sheet_ln_s, sheet_gg_p, sheet_dmax
!
  contains
!***********************************************************************
    subroutine initialize_special(f)
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      if (lrun) then
        if (iap==0) call fatal_error('initialize_special', &
            'spray_table needs PARTICLES_RADIUS (the table sets the droplet radius)')
        if (ivpx==0) call fatal_error('initialize_special','spray_table needs particle velocities')
        if (spray_z0==impossible) call fatal_error('initialize_special','set spray_z0 (special_run_pars)')
        if (spray_dir/=1.0 .and. spray_dir/=-1.0) call fatal_error('initialize_special','spray_dir must be +1 or -1')
        if (lspray_sheet) then
          call sheet_model
        else
          call read_spray_table
        endif
      endif
!
      call keep_compiler_quiet(f)
!
    endsubroutine initialize_special
!***********************************************************************
    subroutine read_special_run_pars(iomsg)
!
      use File_io, only: parallel_unit
!
      character(len=*), intent(out) :: iomsg
      integer :: iostat
!
      read(parallel_unit, NML=special_run_pars, IOSTAT=iostat, IOMSG=iomsg)
      if (iostat==0) iomsg=""
!
    endsubroutine read_special_run_pars
!***********************************************************************
    subroutine write_special_run_pars(unit)
!
      integer, intent(in) :: unit
!
      write(unit, NML=special_run_pars)
!
    endsubroutine write_special_run_pars
!***********************************************************************
    subroutine read_spray_table
!
!  Read the table (format in the header) and prepare the ring cdf.
!
      use File_io, only: file_exists
!
      integer, parameter :: lun=93
      integer :: i
      real :: ndot, ndot_tot
!
      if (.not.file_exists(spray_table_file)) &
          call fatal_error('read_spray_table','no such file: '//trim(spray_table_file))
      open(lun,file=trim(spray_table_file),status='old',action='read')
      read(lun,*) nr_spray, nd_spray
      if (allocated(spray_rlo)) deallocate(spray_rlo,spray_rhi,spray_rc,spray_cdf_ring,spray_dedge, &
          spray_cdf_d,spray_umean,spray_urms,spray_vmean,spray_vrms)
      allocate(spray_rlo(nr_spray),spray_rhi(nr_spray),spray_rc(nr_spray),spray_cdf_ring(nr_spray))
      allocate(spray_dedge(nd_spray+1))
      allocate(spray_cdf_d(nr_spray,nd_spray),spray_umean(nr_spray,nd_spray), &
          spray_urms(nr_spray,nd_spray),spray_vmean(nr_spray,nd_spray),spray_vrms(nr_spray,nd_spray))
      read(lun,*) spray_dedge
      ndot_tot=0.0
      do i=1,nr_spray
        read(lun,*) spray_rlo(i), spray_rhi(i), ndot
        read(lun,*) spray_cdf_d(i,:)
        read(lun,*) spray_umean(i,:)
        read(lun,*) spray_urms(i,:)
        read(lun,*) spray_vmean(i,:)
        read(lun,*) spray_vrms(i,:)
        ndot_tot=ndot_tot+ndot
        spray_cdf_ring(i)=ndot_tot
!
!  Ring centre for the interpolation in r: a ring that starts on the axis counts as r = 0.
!
        if (spray_rlo(i)<=0.0) then
          spray_rc(i)=0.0
        else
          spray_rc(i)=0.5*(spray_rlo(i)+spray_rhi(i))
        endif
      enddo
      close(lun)
      spray_cdf_ring=spray_cdf_ring/ndot_tot
      spray_cdf_ring(nr_spray)=1.0
      spray_ndot_tot=ndot_tot
      if (lroot) print*, 'read_spray_table: nr, nd, total number flux = ', nr_spray, nd_spray, ndot_tot
      if (lroot) print*, 'read_spray_table: set particles_insert_rate = ', ndot_tot
      if (lroot .and. lspray_table_interp) print*, &
          'read_spray_table: class velocities interpolated in r between the ring centres'
      if (lroot .and. spray_umax>0.0) print*, &
          'read_spray_table: axial velocities resampled above spray_umax = ', spray_umax
!
    endsubroutine read_spray_table
!***********************************************************************
    subroutine sheet_model
!
!  Sheet model (see the header): sheet speed, breakup length, droplet size,
!  size table and droplet number flow.
!
!  18-dec-26/nils: coded
!  19-dec-26/nils: sheet_size_dist, sheet_dmax
!
      use EquationOfState, only: rho0
      use Particles_cdata, only: rhopmat
!
      real :: th, dth, rhol, rhog, kv, disc, t0, h0, weg, qq, jj, tau, hb, ks, dl, oh, dd
      real :: delta, d10, d32, m3, cosav
      integer :: itmax
      real :: amean, asd, arej, wtot, wsum, xx, aa, ww
      integer :: iter, ia
      integer, parameter :: nquad=16000
      character (len=12) :: aint
!
      th=sheet_half_angle*pi/180.0
      dth=sheet_disp_angle*pi/180.0
!
!  Polar angle: alpha < 0 (towards the axis) only for the normal shape at the
!  end of the sheet.
!
      select case (sheet_disp_shape)
      case ('uniform')
        lsheet_normal=.false.
      case ('normal')
        lsheet_normal=.true.
      case default
        call fatal_error('sheet_model','no such sheet_disp_shape: '//trim(sheet_disp_shape))
      endselect
      select case (sheet_disp_origin)
      case ('orifice')
        lsheet_origin_end=.false.
      case ('sheet')
        lsheet_origin_end=.true.
      case default
        call fatal_error('sheet_model','no such sheet_disp_origin: '//trim(sheet_disp_origin))
      endselect
      sheet_alpha_min=0.0
      aint='0-90'
      if (lsheet_origin_end .and. lsheet_normal) then
        sheet_alpha_min=-0.5*pi
        aint='-90 to 90'
      endif
      rhol=rhopmat
      rhog=sheet_rho_gas
      if (rhog<=0.0) rhog=rho0
!
      if (sheet_d0<=0.0 .or. sheet_mdot<=0.0 .or. sheet_sigma<=0.0 .or. sheet_dmin<=0.0) &
          call fatal_error('sheet_model','set sheet_d0, sheet_mdot, sheet_sigma and sheet_dmin (all > 0)')
      if (sheet_dp<=0.0 .and. sheet_speed<=0.0) &
          call fatal_error('sheet_model','set sheet_dp or sheet_speed (> 0)')
      if (rhol<=0.0 .or. rhog<=0.0) &
          call fatal_error('sheet_model','liquid density (rhopmat) and gas density must be positive')
      if (sheet_half_angle<=0.0 .or. sheet_half_angle>=90.0 .or. sheet_disp_angle<0.0) &
          call fatal_error('sheet_model','need 0 < sheet_half_angle < 90 degrees and sheet_disp_angle >= 0')
      if (.not.lsheet_normal .and. (sheet_half_angle-sheet_disp_angle<0.0 .or. &
          sheet_half_angle+sheet_disp_angle>=90.0)) &
          call fatal_error('sheet_model','need 0 <= sheet_half_angle -+ sheet_disp_angle < 90 degrees')
      if (sheet_rr_q<=0.0 .or. sheet_nd<2 .or. sheet_mass_eps<=0.0 .or. sheet_mass_eps>=1.0 .or. &
          sheet_lnamp<=0.0 .or. sheet_thick_fac<=0.0 .or. sheet_length_fac<=0.0 .or. sheet_size_fac<=0.0) &
          call fatal_error('sheet_model','sheet_rr_q, sheet_nd, sheet_mass_eps, sheet_lnamp or a factor out of range')
      select case (sheet_size_dist)
      case ('rosin-rammler')
        isheet_dist=1
      case ('lognormal')
        isheet_dist=2
        if (sheet_ln_s<=0.0) call fatal_error('sheet_model',"sheet_size_dist='lognormal' needs sheet_ln_s > 0")
      case ('gen-gamma')
        isheet_dist=3
      case default
        call fatal_error('sheet_model','no such sheet_size_dist: '//trim(sheet_size_dist))
      endselect
      if (sheet_dmax<0.0 .or. (sheet_dmax>0.0 .and. sheet_dmax<=sheet_dmin)) &
          call fatal_error('sheet_model','sheet_dmax must be 0 or above sheet_dmin')
      if (isheet_dist/=1 .and. sheet_dmax<=0.0) &
          call fatal_error('sheet_model','this sheet_size_dist needs sheet_dmax > 0')
      if (isheet_dist/=1 .and. sheet_size_role/='sauter') &
          call fatal_error('sheet_model',"sheet_size_role='mode' is for the Rosin-Rammler form only")
!
!  Sheet speed (44, 45) and film at the orifice (46, 47).
!
      if (sheet_speed>0.0) then
        sheet_V=sheet_speed
        kv=0.0
      else
        kv=max(sheet_kv,4.0*sheet_mdot/(pi*sheet_d0**2*rhol*cos(th))*sqrt(rhol/(2.0*sheet_dp)))
        sheet_V=kv*sqrt(2.0*sheet_dp/rhol)
      endif
      disc=sheet_d0**2-4.0*sheet_mdot/(pi*rhol*sheet_V*cos(th))
      if (disc<0.0) call fatal_error('sheet_model', &
          'the orifice is too small for this mass flow at this sheet speed')
      t0=0.5*(sheet_d0-sqrt(disc))
      sheet_r0=0.5*(sheet_d0-t0)
!
!  Half thickness from mdot = rho_l 2 pi r 2h V: h0 at the orifice, h = J/t
!  further out.  Regime from the gas Weber number at the orifice.
!
      h0=sheet_thick_fac*sheet_mdot/(4.0*pi*rhol*sheet_r0*sheet_V)
      jj=sheet_thick_fac*sheet_mdot/(4.0*pi*rhol*sheet_V**2*sin(th))
      weg=rhog*sheet_V**2*h0/sheet_sigma
      if (weg>=27.0/16.0) call fatal_error('sheet_model', &
          'gas Weber number of the sheet >= 27/16: short-wave regime, not implemented')
!
!  Breakup of the attenuating sheet by long waves (37), ligament (38, 40)
!  and droplet (43).
!
      qq=rhog/rhol
      tau=sheet_length_fac*(3.0*sheet_lnamp)**(2.0/3.0)*(jj*sheet_sigma/(qq**2*sheet_V**4*rhol))**(1.0/3.0)
      sheet_L=sheet_V*tau
      hb=jj/tau
      ks=rhog*sheet_V**2/(2.0*sheet_sigma)
      dl=sqrt(8.0*hb/ks)
      oh=sheet_mu_liq/sqrt(rhol*sheet_sigma*dl)
      dd=sheet_size_fac*1.88*dl*(1.0+3.0*oh)**(1.0/6.0)
      if (sheet_dmin>=dd) call fatal_error('sheet_model','sheet_dmin is not below the droplet size d_D')
      if (sheet_dmax>0.0 .and. sheet_dmax<=dd) &
          call fatal_error('sheet_model','sheet_dmax is not above the droplet size d_D')
      if (isheet_dist==3) then
        if (sheet_gg_p<=-3.0) call fatal_error('sheet_model',"sheet_size_dist='gen-gamma' needs sheet_gg_p > -3")
        if (dd>=(sheet_gg_p+3.0)/(sheet_gg_p+4.0)*sheet_dmax) call fatal_error('sheet_model', &
            "d_D is not below (p+3)/(p+4) sheet_dmax, the largest Sauter diameter of the 'gen-gamma' form")
      endif
!
!  Size table: one "ring" with sheet_nd classes.
!
      nr_spray=1
      nd_spray=sheet_nd
      if (allocated(spray_rlo)) deallocate(spray_rlo,spray_rhi,spray_rc,spray_cdf_ring,spray_dedge, &
          spray_cdf_d,spray_umean,spray_urms,spray_vmean,spray_vrms)
      allocate(spray_rlo(nr_spray),spray_rhi(nr_spray),spray_rc(nr_spray),spray_cdf_ring(nr_spray))
      allocate(spray_dedge(nd_spray+1))
      allocate(spray_cdf_d(nr_spray,nd_spray),spray_umean(nr_spray,nd_spray), &
          spray_urms(nr_spray,nd_spray),spray_vmean(nr_spray,nd_spray),spray_vrms(nr_spray,nd_spray))
!
      select case (sheet_size_role)
      case ('mode')
        iter=0
        if (sheet_rr_q<=1.0) call fatal_error('sheet_model',"sheet_size_role='mode' needs sheet_rr_q > 1")
        delta=dd/(1.0-1.0/sheet_rr_q)**(1.0/sheet_rr_q)
        call sheet_size_table(delta,d10,d32,m3)
      case ('sauter')
        itmax=50
        if (isheet_dist/=1) itmax=500
        delta=dd
        do iter=1,itmax
          call sheet_size_table(delta,d10,d32,m3)
          if (abs(d32/dd-1.0)<1.0e-8) exit
          delta=delta*dd/d32
        enddo
        if (.not.(abs(d32/dd-1.0)<1.0e-6)) then
          if (lroot) print*, 'sheet_model: d_D, sheet_dmax, Sauter diameter reached, iterations = ', &
              dd, sheet_dmax, d32, iter-1
          call fatal_error('sheet_model', &
              'no scale of the size distribution found for which the Sauter mean diameter is d_D')
        endif
      case default
        call fatal_error('sheet_model','no such sheet_size_role: '//trim(sheet_size_role))
      endselect
!
!  Droplet number flow: the insertion rate (special_particles_insert_rate).
!
      sheet_ndot=sheet_mdot/(rhol*pi/6.0*m3)
!
!  Mean cosine of the polar angle; for the normal shape also the share drawn
!  again, mean and standard deviation (midpoint rule over +-8 sigma).
!
      if (lsheet_normal) then
        wtot=0.0; wsum=0.0; amean=0.0; asd=0.0; cosav=0.0
        do ia=1,nquad
          xx=-8.0+(ia-0.5)*16.0/nquad
          aa=th+xx*dth
          ww=exp(-0.5*xx**2)
          wtot=wtot+ww
          if (aa>=sheet_alpha_min .and. aa<0.5*pi) then
            wsum=wsum+ww
            amean=amean+ww*xx
            asd=asd+ww*xx**2
            cosav=cosav+ww*cos(aa)
          endif
        enddo
        arej=1.0-wsum/wtot
        if (arej>0.2) call fatal_error('sheet_model', &
            'more than 20 % of the normal distribution of the polar angle lies outside '//trim(aint)//' degrees')
        amean=amean/wsum
        asd=dth*sqrt(max(asd/wsum-amean**2,0.0))
        amean=th+dth*amean
        cosav=cosav/wsum
      elseif (dth>0.0) then
        cosav=(sin(th+dth)-sin(th-dth))/(2.0*dth)
      else
        cosav=cos(th)
      endif
!
      if (lroot) then
        print*, 'sheet_model: sheet speed, velocity coefficient (0: speed given) = ', sheet_V, kv
        print*, 'sheet_model: film thickness and film radius at the orifice = ', t0, sheet_r0
        print*, 'sheet_model: half thickness at the orifice, gas Weber number (< 27/16) = ', h0, weg
        print*, 'sheet_model: breakup time, breakup length = ', tau, sheet_L
        print*, 'sheet_model: orifice plane z = spray_z0 = ', spray_z0
        if (lsheet_origin_end) print*, &
            'sheet_model: droplets appear at the end of the sheet: z from, to; radius from, to = ', &
            spray_z0+spray_dir*sheet_L*cos(th), spray_z0+spray_dir*(sheet_L+spray_dz)*cos(th), &
            sheet_r0+sheet_L*sin(th), sheet_r0+(sheet_L+spray_dz)*sin(th)
        if (lsheet_normal) then
          print*, 'sheet_model: polar angle normal: mean, standard deviation [degrees] = ', &
              sheet_half_angle, sheet_disp_angle
          print*, 'sheet_model: share redrawn (outside '//trim(aint)// &
              ' degrees); mean, standard deviation after that = ', arej, amean*180.0/pi, asd*180.0/pi
        elseif (lsheet_origin_end) then
          print*, 'sheet_model: flight direction uniform between [degrees] = ', &
              sheet_half_angle-sheet_disp_angle, sheet_half_angle+sheet_disp_angle
        endif
        if (.not.lsheet_origin_end) then
          if (lsheet_normal) then
            print*, 'sheet_model: droplets appear at the distance L from the orifice edge; '// &
                'at the mean angle z, radius = ', spray_z0+spray_dir*sheet_L*cos(th), sheet_r0+sheet_L*sin(th)
          else
            print*, 'sheet_model: droplets appear at z from, to = ', &
                spray_z0+spray_dir*sheet_L*cos(th+dth), spray_z0+spray_dir*(sheet_L+spray_dz)*cos(th-dth)
            print*, 'sheet_model: droplets appear at radius from, to = ', &
                sheet_r0+sheet_L*sin(th-dth), sheet_r0+(sheet_L+spray_dz)*sin(th+dth)
          endif
        endif
        print*, 'sheet_model: half thickness at breakup, wave number K_s = ', hb, ks
        print*, 'sheet_model: K_s h at breakup, rho_g/rho_l (should be much smaller) = ', ks*hb, qq
        print*, 'sheet_model: ligament diameter, Ohnesorge number, droplet size d_D = ', dl, oh, dd
        select case (isheet_dist)
        case (2)
          print*, 'sheet_model: log-normal number distribution: median (untruncated), standard deviation of ln d, '// &
              'iterations = ', &
              delta, sheet_ln_s, iter
        case (3)
          print*, 'sheet_model: generalised gamma number distribution: scale, p, q, iterations = ', &
              delta, sheet_gg_p, sheet_rr_q, iter
        case default
          print*, 'sheet_model: Rosin-Rammler scale and exponent, iterations = ', delta, sheet_rr_q, iter
        endselect
        print*, 'sheet_model: smallest and largest diameter, classes = ', &
            spray_dedge(1), spray_dedge(nd_spray+1), nd_spray
        print*, 'sheet_model: D10, D32, D30 of the droplets drawn = ', d10, d32, m3**(1.0/3.0)
        print*, 'sheet_model: droplet number flow = insertion rate = ', sheet_ndot
        print*, 'sheet_model: axial momentum flow of the liquid = ', sheet_mdot*sheet_V*cosav
      endif
!
    endsubroutine sheet_model
!***********************************************************************
    subroutine sheet_size_table(delta,d10,d32,m3)
!
!  Logarithmic size classes and their cumulative number fraction (Simpson's
!  rule per class); d10, d32 and m3 = <d^3> of the droplets as drawn.
!
!  18-dec-26/nils: coded
!  19-dec-26/nils: sheet_dmax
!
      real, intent(in) :: delta
      real, intent(out) :: d10, d32, m3
!
      real, dimension(nd_spray) :: w
      real :: dmax, lo, hi, mi, m1, m2, cum
      integer :: j
!
      if (sheet_dmax>0.0) then
        dmax=sheet_dmax
      else
        dmax=delta*(-log(sheet_mass_eps))**(1.0/sheet_rr_q)
      endif
      if (dmax<=sheet_dmin) call fatal_error('sheet_size_table','sheet_dmin is above the largest diameter')
      do j=1,nd_spray+1
        spray_dedge(j)=sheet_dmin*(dmax/sheet_dmin)**(real(j-1)/real(nd_spray))
      enddo
      do j=1,nd_spray
        lo=spray_dedge(j); hi=spray_dedge(j+1); mi=0.5*(lo+hi)
        w(j)=(hi-lo)/6.0*(sheet_number_density(lo/delta)+4.0*sheet_number_density(mi/delta)+ &
            sheet_number_density(hi/delta))
      enddo
      if (.not.(sum(w)>0.0)) call fatal_error('sheet_size_table', &
          'the size distribution has no weight between sheet_dmin and the largest diameter')
      w=w/sum(w)
      m1=0.0; m2=0.0; m3=0.0; cum=0.0
      do j=1,nd_spray
        lo=spray_dedge(j); hi=spray_dedge(j+1)
        m1=m1+w(j)*0.5*(lo+hi)
        m2=m2+w(j)*(hi**2+hi*lo+lo**2)/3.0
        m3=m3+w(j)*(hi+lo)*(hi**2+lo**2)/4.0
        cum=cum+w(j)
        spray_cdf_d(1,j)=cum
      enddo
      spray_cdf_d(1,nd_spray)=1.0
      d10=m1
      d32=m3/m2
!
    endsubroutine sheet_size_table
!***********************************************************************
    real function sheet_number_density(x)
!
!  Number density (not normalised) of sheet_size_dist, x = d/delta.
!
      real, intent(in) :: x
!
      select case (isheet_dist)
      case (2)
        sheet_number_density=exp(-0.5*(log(x)/sheet_ln_s)**2)/x
      case (3)
        sheet_number_density=exp(sheet_gg_p*log(x)-x**sheet_rr_q)
      case default
        sheet_number_density=sheet_number_density_rr(x)
      endselect
!
    endfunction sheet_number_density
!***********************************************************************
    real function sheet_number_density_rr(x)
!
!  Number density (not normalised) of the Rosin-Rammler form, x = d/delta.
!
      real, intent(in) :: x
!
      sheet_number_density_rr=x**(sheet_rr_q-4.0)*exp(-x**sheet_rr_q)
!
    endfunction sheet_number_density_rr
!***********************************************************************
    subroutine special_particles_insert_rate(rate_runin,rate)
!
!  Insertion rate: the droplet number flow of the sheet model, or the total
!  number flux of the table unless particles_insert_rate (rate_runin) is set;
!  then that is checked against the table.
!
!  18-dec-26/nils: coded
!
      real, intent(in) :: rate_runin
      real, intent(inout) :: rate
!
      if (lspray_sheet) then
        rate=sheet_ndot
      elseif (rate_runin==0.0) then
        rate=spray_ndot_tot
      elseif (spray_rate_tol>=0.0) then
        if (abs(rate_runin-spray_ndot_tot)>spray_rate_tol*spray_ndot_tot) then
          if (lroot) print*, 'special_particles_insert_rate: particles_insert_rate, number flux of the table = ', &
              rate_runin, spray_ndot_tot
          call fatal_error('special_particles_insert_rate','particles_insert_rate of run.in is not the '// &
              'total number flux of the table (tolerance spray_rate_tol; < 0: no check)')
        endif
      endif
!
    endsubroutine special_particles_insert_rate
!***********************************************************************
    subroutine special_insert_particles(fp,npar_low,npar_high)
!
!  Position, diameter and velocity of the parcels npar_low..npar_high.
!
      use General, only: random_number_wrapper, normal_deviate
!
      real, dimension(:,:) :: fp
      integer, intent(in) :: npar_low, npar_high
!
      integer :: k, i, j, itry, i1, i2
      real :: r1, r2, r3, rr, phi, dd, ua, ur, ut, g1, g2, g3
      real :: wr, um, urm, vm, vrm
      real :: alpha, ss, zz
!
      do k=npar_low,npar_high
!
        if (lspray_sheet) then
!
!  Sheet model: polar angle uniform or normal, azimuth uniform; position on
!  the parcel's ray from the orifice edge, or on the nominal cone.
!
          i=1
          if (lsheet_normal) then
            do itry=1,100
              call normal_deviate(g1)
              alpha=(sheet_half_angle+g1*sheet_disp_angle)*pi/180.0
              if (alpha>=sheet_alpha_min .and. alpha<0.5*pi) exit
            enddo
            if (.not.(alpha>=sheet_alpha_min .and. alpha<0.5*pi)) alpha=sheet_half_angle*pi/180.0
          else
            call random_number_wrapper(r1)
            alpha=(sheet_half_angle+(2.0*r1-1.0)*sheet_disp_angle)*pi/180.0
          endif
          call random_number_wrapper(r2)
          ss=sheet_L+r2*spray_dz
          call random_number_wrapper(r3)
          phi=2.0*pi*r3
          if (lsheet_origin_end) then
            rr=sheet_r0+ss*sin(sheet_half_angle*pi/180.0)
            zz=spray_z0+spray_dir*ss*cos(sheet_half_angle*pi/180.0)
          else
            rr=sheet_r0+ss*sin(alpha)
            zz=spray_z0+spray_dir*ss*cos(alpha)
          endif
          ua=sheet_V*cos(alpha)
          ur=sheet_V*sin(alpha)
          ut=0.0
        else
!
!  Ring, drawn with the number-flux weighting; radius uniform in area within the ring.
!
          call random_number_wrapper(r1)
          i=1
          do while (r1>spray_cdf_ring(i) .and. i<nr_spray)
            i=i+1
          enddo
          call random_number_wrapper(r2)
          rr=sqrt(spray_rlo(i)**2+r2*(spray_rhi(i)**2-spray_rlo(i)**2))
          call random_number_wrapper(r3)
          phi=2.0*pi*r3
        endif
!
!  Size class from the local number cdf, uniform within the bin.
!
        call random_number_wrapper(r1)
        j=1
        do while (r1>spray_cdf_d(i,j) .and. j<nd_spray)
          j=j+1
        enddo
        call random_number_wrapper(r2)
        dd=spray_dedge(j)+r2*(spray_dedge(j+1)-spray_dedge(j))
!
        if (.not.lspray_sheet) then
!
!  Class mean and rms velocities: those of the ring, or (lspray_table_interp)
!  interpolated linearly in r between the neighbouring ring centres.
!
          um=spray_umean(i,j); urm=spray_urms(i,j)
          vm=spray_vmean(i,j); vrm=spray_vrms(i,j)
          if (lspray_table_interp .and. nr_spray>1) then
            if (rr<=spray_rc(i)) then
              i1=max(i-1,1); i2=i
            else
              i1=i; i2=min(i+1,nr_spray)
            endif
            if (i2>i1 .and. spray_rc(i2)>spray_rc(i1)) then
              wr=min(max((rr-spray_rc(i1))/(spray_rc(i2)-spray_rc(i1)),0.0),1.0)
              um =(1.0-wr)*spray_umean(i1,j)+wr*spray_umean(i2,j)
              urm=(1.0-wr)*spray_urms(i1,j) +wr*spray_urms(i2,j)
              vm =(1.0-wr)*spray_vmean(i1,j)+wr*spray_vmean(i2,j)
              vrm=(1.0-wr)*spray_vrms(i1,j) +wr*spray_vrms(i2,j)
            endif
          endif
!
!  Velocities: resample the axial component while it would point out of the
!  domain or (spray_umax > 0) exceed spray_umax.
!
          do itry=1,20
            call normal_deviate(g1)
            ua=um+urm*g1
            if (ua>0.0 .and. (spray_umax<=0.0 .or. ua<=spray_umax)) exit
          enddo
          if (ua<=0.0) ua=0.1*um
          if (spray_umax>0.0 .and. ua>spray_umax) ua=spray_umax
          call normal_deviate(g2)
          call normal_deviate(g3)
          ur=vm+vrm*g2
          ut=vrm*g3
          call random_number_wrapper(r3)
          zz=spray_z0+r3*spray_dz
        endif
!
        fp(k,ixp)=spray_center(1)+rr*cos(phi)
        fp(k,iyp)=spray_center(2)+rr*sin(phi)
        fp(k,izp)=zz
        fp(k,ivpx)=ur*cos(phi)-ut*sin(phi)
        fp(k,ivpy)=ur*sin(phi)+ut*cos(phi)
        fp(k,ivpz)=spray_dir*ua
        fp(k,iap)=0.5*dd
      enddo
!
    endsubroutine special_insert_particles
!***********************************************************************
!************        DO NOT DELETE THE FOLLOWING       **************
!********************************************************************
!**  This is an automatically generated include file that creates  **
!**  copies dummy routines from nospecial.f90 for any Special      **
!**  routines not implemented in this file                         **
!**                                                                **
    include '../special_dummies.inc'
!********************************************************************
endmodule Special
