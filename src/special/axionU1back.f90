! $Id$
!
!  Solve axion-U(1) inflation model for many wavenumber values.
!  The different wavenumber correspond to 1D "meshpoints".
!
!  12-sep-25/ramkishor: adapted from axionSU2back.f90
!
!** AUTOMATIC CPARAM.INC GENERATION ****************************
! Declare (for generation of special_dummies.inc) the number of f array
! variables and auxiliary variables added by this module
!
! CPARAM logical, parameter :: lspecial = .true.
!
! MVAR CONTRIBUTION 8
! MAUX CONTRIBUTION 0
!
!***************************************************************
!
module Special
!
  use Cdata
  use Quiet
  use Messages
!
  implicit none
!
  include '../special.h'
  include '../record_types.h'
!
! Declare index of variables
!
  integer :: iaxi_AL=0, iaxi_ALdot=0, iaxi_AR=0, iaxi_ARdot=0
  integer :: iaxi_imAL=0, iaxi_imALdot=0, iaxi_imAR=0, iaxi_imARdot=0
  integer :: iaxi_lna=0, iaxi_phi=0, iaxi_phidot=0, Ndivt=40, ikdata=100
  integer :: iaxi_jL=0, iaxi_imjL=0, iaxi_jR=0, iaxi_imjR=0
!
  ! input parameters
  real :: a, k0=1.06e-4, dk=1.06e-4, ascale_ini=1.
  real :: alpf=50.
  real :: H=1.04e-6
  real :: H_init=1.04e-6
  real :: mpl2=1., Hdot=0.
  real :: m_phi=1.06e-6, phi_ini=0.7, dphi_ini=-1.687e-7
  real :: alpha=0.1, m_alpha=3.285e-11, n_alpha=1.5
  real :: phi_0=0.014, lambda_gmssm=1.0, alpha1_gmssm=6.5e-11, const_sigma=0.0
  real :: mass_e=0.511e-3, alpha_em=7.3e-3, ne=1.97e-47, nu_eff=8.9e-34
  real :: overdamp_factor=10.0, supp_factor=230., omega_pl2=1.17e-44
  real :: n_fsqr=2.0, sigma_zero=1.0, nend=40.0, a_term=0.0

  real :: lnkmin0=-1., lnkmin0_dummy, lnkmax0, dlnk, gammad
  real :: nmin0=-1., nmax0=3., horizon_factor=0., sgn=1., power_factor=1.
  real :: edotb_sum, rhob, rhoe, sigma
  real, dimension (nx) :: dt1_special, lnk, omega2L, omega2R, omega2
  real, dimension (nx) :: edotb, e2, b2
  real, dimension (nx) :: ARdoteff, imARdoteff, ALdoteff, imALdoteff
  logical :: lbackreact=.false., lhubble=.true., lquant_filter=.true., lrad_dom=.false.
  logical :: lcurrent=.false., llorentz_for_dom=.false., lcoll_dom=.false.
  logical :: ldo_adjust_krange=.false., lswap_sign=.false.
  logical :: lwrite_krange=.true., lwrite_backreact=.true.
  logical :: llnk_spacing_adjustable=.false., llnk_spacing=.false.
  logical :: lpre_recomb=.false., lschwinger=.false., loverdamp=.false.
  logical :: lf2FF=.false., lf_evolve=.false.
  character(len=50) :: init_axionU1back='standard'
  character (len=labellen) :: V_choice='quadratic'

! initial parameters
  namelist /special_init_pars/ &
    k0, dk, alpf, H, Ndivt, llnk_spacing_adjustable, llnk_spacing, &
    nmin0, nmax0, ldo_adjust_krange, lswap_sign, m_phi, &
    lhubble, V_choice, phi_ini, dphi_ini, alpha, m_alpha, n_alpha, mpl2, &
    const_sigma, phi_0, alpha1_gmssm, lambda_gmssm, lquant_filter, lrad_dom, &
    H_init, lcurrent

  ! run parameters
  namelist /special_run_pars/ &
    k0, dk, alpf, H, lbackreact, Ndivt, llnk_spacing_adjustable, llnk_spacing, &
    nmin0, nmax0, ldo_adjust_krange, lswap_sign, lwrite_krange, lwrite_backreact, &
    lhubble, ikdata, const_sigma, lquant_filter, lpre_recomb, lrad_dom, H_init, &
    lschwinger, mass_e, ne, supp_factor, overdamp_factor, loverdamp, lcurrent, power_factor, &
    nu_eff, lf2FF, n_fsqr, sigma_zero, nend, a_term, llorentz_for_dom, lcoll_dom, &
    lf_evolve
!
  ! k array
  real, dimension (nx) :: k
!
! other variables (needs to be consistent with reset list below)
!
  integer :: idiag_a =0 ! DIAG_DOC: $a$
  integer :: idiag_phi   =0 ! DIAG_DOC: $phi$
  integer :: idiag_phidot   =0 ! DIAG_DOC: $phidot$
  integer :: idiag_H =0 ! DIAG_DOC: $Hubble_parameter$
  integer :: idiag_AL =0 ! DIAG_DOC: $\dot\psi$
  integer :: idiag_ALdot=0 ! DIAG_DOC: $\ddot\psi$
  integer :: idiag_AR     =0 ! DIAG_DOC: $T_R$
  integer :: idiag_ARdot     =0 ! DIAG_DOC: $T_L$
  integer :: idiag_imAR=0 ! DIAG_DOC: $\Im T_R$
  integer :: idiag_imAL  =0 ! DIAG_DOC: $T_R^{\rm anal}$
  integer :: idiag_imARdot=0 ! DIAG_DOC: $\Im T_R$
  integer :: idiag_imALdot  =0
  integer :: idiag_k0=0   ! DIAG_DOC: $k0$
  integer :: idiag_dk=0   ! DIAG_DOC: $dk$
  integer :: idiag_rhoe     =0 ! DIAG_DOC: $rho_e$
  integer :: idiag_rhob     =0 ! DIAG_DOC: $rho_B$
  integer :: idiag_edotb     =0 ! DIAG_DOC: $edotb$
  integer :: idiag_sigma=0
  integer :: idiag_omega2=0
!  integer :: idiag_jj=0

!
! z averaged diagnostics given in zaver.in
!
  integer :: enum_v_choice = 0
  contains
!
!***********************************************************************
    subroutine register_special()
!
!  Configure pre-initialized (i.e. before parameter read) variables
!  which should be know to be able to evaluate
!
      use FArrayManager
      use SharedVariables, only: put_shared_variable
!
!  Identify CVS/SVN version information.
!
      call svn_id( &
           "$Id$")
!
!  Set iaxionU1back to consecutive numbers
!
      call farray_register_pde('axi_AR'   ,iaxi_AR)
      call farray_register_pde('axi_ARdot',iaxi_ARdot)
      call farray_register_pde('axi_AL'   ,iaxi_AL)
      call farray_register_pde('axi_ALdot',iaxi_ALdot)
!
!  Possibility to evolve the Hubble parameter (in cosmic time)
!
      if (lhubble) then
        call farray_register_ode('axi_lna'   ,iaxi_lna)
        call farray_register_ode('axi_phi'   ,iaxi_phi)
        call farray_register_ode('axi_phidot',iaxi_phidot)
      endif
      if (lcurrent) then
        call farray_register_pde('axi_jR'  ,iaxi_jR)
        call farray_register_pde('axi_imjR',iaxi_imjR)
        call farray_register_pde('axi_jL'  ,iaxi_jL)
        call farray_register_pde('axi_imjL',iaxi_imjL)
      endif
!
!  The imaginary parts.
!
      call farray_register_pde('axi_imAR'   ,iaxi_imAR)
      call farray_register_pde('axi_imARdot',iaxi_imARdot)
      call farray_register_pde('axi_imAL'   ,iaxi_imAL)
      call farray_register_pde('axi_imALdot',iaxi_imALdot)
!
    endsubroutine register_special
!***********************************************************************
    subroutine initialize_special(f)
!
!  called by run.f90 after reading parameters, but before the time loop
!
      real, contiguous, dimension(:,:,:,:) :: f
      real :: lnH, lna, a
      real :: kmax=2., lnkmax, lnk0=1.
      real :: phi, phidot, tmp
      real :: V, beta, alpha_gmssm
      integer :: ik
!
!  Initialize any module variables which are parameter dependent
!
!  Compute lnkmin0 and lnkmax0. Even for a linear k-range, dlnk
!  is needed to determine the output of k-range and grand etc.
!
      a=ascale_ini
      if (lhubble) then
        if (lrad_dom) then
          H=H_init
        else
          phidot=dphi_ini
          select case (V_choice)
            case ('alpha_attractors')
              beta=sqrt(2./(3.*alpha))
              V=alpha*m_alpha*(tanh(beta*phi_ini/2)**2)**n_alpha
            case ('quadratic') ; V=.5*(m_phi*phi_ini)**2
            case ('gmssm')
              tmp=phi_ini/phi_0
              alpha_gmssm=1-alpha1_gmssm
              V=lambda_gmssm**4*(0.5*tmp**2-(alpha_gmssm*onethird)*tmp**6+&
                (alpha_gmssm/10.)*tmp**10)
            case default
              call fatal_error("initialize_special: No such V_choice: ", trim(V_choice))
          endselect
          H=sqrt(8.*pi*onethird*(1/mpl2)*(.5*phidot**2+V))
        endif
      endif

      lna=alog(a)
      lnH=alog(H)
      if (lstart) then
        lnkmin0=nmin0+lnH+lna
        lnkmax0=nmax0+lnH+lna
      endif
      if (nxgrid==1) then
        dlnk=1.
      else
        dlnk=(nmax0-nmin0)/(nxgrid-1)
      endif
!
!  Initialize lnkmin0 and lnkmax0
!
      if (llnk_spacing_adjustable) then
        if (ldo_adjust_krange) then
          do ik=1,nx
            lnk(ik)=lnkmin0+dlnk*(ik-1+ipx*nx)
            k(ik)=exp(lnk(ik))
          enddo
        else
          do ik=1,nx
            lnk(ik)=nmin0+lnH+lna+dlnk*(ik-1+ipx*nx)
            k(ik)=exp(lnk(ik))
          enddo
          if (ip<10) print*,'iproc,lnk=',iproc,lnk
        endif
      elseif (llnk_spacing) then
        do ik=1,nx
          lnk(ik)=nmin0+lnH+lna+dlnk*(ik-1+ipx*nx)
          k(ik)=exp(lnk(ik))
        enddo
        lnkmin0_dummy=lnkmin0
        if (ip<10) print*,'iproc,lnk=',iproc,lnk
      else
        do ik=1,nx
          k(ik)=k0+dk*(ik-1+ipx*nx)
        enddo
        lnk=impossible
        lnkmin0_dummy=nmin0+lnH+lna
      endif
!
      call keep_compiler_quiet(f)
!
    endsubroutine initialize_special
!***********************************************************************
    subroutine init_special(f)
!
!  initialise special condition; called from start.f90
!
      use Sub
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension (nx) :: AL, ALdot, AR, ARdot
      real, dimension (nx) :: imAL, imALdot, imAR, imARdot
      real :: V, Vprime, lnt, lnH, lna, a, beta, alpha_gmssm, tmp
      real :: kmax=2., lnkmax, lnk0=1.
      integer :: ik
!
!  Initial condition; depends on k, which is here set to x.
!
      select case (init_axionU1back)
        case ('nothing'); if (lroot) print*,'nothing'
        case ('standard')
          a=ascale_ini
          if (lhubble) then
            f_ode(iaxi_lna)=alog(ascale_ini)
            f_ode(iaxi_phi)=phi_ini
            f_ode(iaxi_phidot)=dphi_ini
            if (lrad_dom) then
              H=H_init
              t=1/(2.*H)
            else
              select case (V_choice)
                case ('alpha_attractors')
                  beta=sqrt(2./(3.*alpha))
                  V=alpha*m_alpha*(tanh(beta*phi_ini/2)**2)**n_alpha
                case ('quadratic')
                  V=.5*(m_phi*phi_ini)**2
                  Vprime=m_phi**2*phi_ini
                case ('gmssm')
                  tmp=phi_ini/phi_0
                  alpha_gmssm=1-alpha1_gmssm
                  V=lambda_gmssm**4*(0.5*tmp**2-(alpha_gmssm*onethird)*tmp**6+&
                    (alpha_gmssm/10.)*tmp**10)
                case default
                  call fatal_error("init_special: No such V_choice: ", trim(V_choice))
              endselect
              H=sqrt(8.*pi*onethird*(1/mpl2)*(.5*f_ode(iaxi_phidot)**2+V))
            endif
          else
            a=exp(H_init*t)
          endif
!
!  need k
!
          AL=(ascale_ini/sqrt(2.*k))*cos(k/(ascale_ini*H))
          AR=(ascale_ini/sqrt(2.*k))*cos(k/(ascale_ini*H))
          ALdot=(k/sqrt(2.*k))*sin(k/(ascale_ini*H))
          ARdot=(k/sqrt(2.*k))*sin(k/(ascale_ini*H))
          imAL=(ascale_ini/sqrt(2.*k))*sin(k/(ascale_ini*H))
          imAR=(ascale_ini/sqrt(2.*k))*sin(k/(ascale_ini*H))
          imALdot=(-k/sqrt(2.*k))*cos(k/(ascale_ini*H))
          imARdot=(-k/sqrt(2.*k))*cos(k/(ascale_ini*H))
!
!  PDE variables
!
          do n=n1,n2
          do m=m1,m2
            f(l1:l2,m,n,iaxi_AL)=AL
            f(l1:l2,m,n,iaxi_ALdot)=ALdot
            f(l1:l2,m,n,iaxi_AR)=AR
            f(l1:l2,m,n,iaxi_ARdot)=ARdot
            f(l1:l2,m,n,iaxi_imAL)=imAL
            f(l1:l2,m,n,iaxi_imALdot)=imALdot
            f(l1:l2,m,n,iaxi_imAR)=imAR
            f(l1:l2,m,n,iaxi_imARdot)=imARdot
            if (lcurrent) then
              f(l1:l2,m,n,iaxi_jR)=0.
              f(l1:l2,m,n,iaxi_imjR)=0.
              f(l1:l2,m,n,iaxi_jL)=0.
              f(l1:l2,m,n,iaxi_imjL)=0.
            endif
          enddo
          enddo
        case default
          call fatal_error("init_special","no such init_axionU1back: "//trim(init_axionU1back))
      endselect
!
1000  format(a,2x,i3,1p,80e14.6)
    endsubroutine init_special
!***********************************************************************
    subroutine pencil_criteria_special()
!
 
!  All pencils that this special module depends on are specified here.
!
    endsubroutine pencil_criteria_special
!***********************************************************************
    subroutine pencil_interdep_special(lpencil_in)
!
!  Interdependency among pencils provided by this module are specified here.
!
      logical, dimension(npencils) :: lpencil_in
!
      call keep_compiler_quiet(lpencil_in)
!
    endsubroutine pencil_interdep_special
!***********************************************************************
    subroutine calc_pencils_special(f,p)
!
!  Most basic pencils should come first, as others may depend on them.
!
      real, contiguous, dimension(:,:,:,:) :: f
      type(pencil_case) :: p
!
!
      call keep_compiler_quiet(f)
      call keep_compiler_quiet(p)
!
    endsubroutine calc_pencils_special
!***********************************************************************
    subroutine get_Hubble_and_scale_factor(f_ode)

      real, dimension(n_odevars), intent(IN) :: f_ode
      real :: phi, phidot, V, beta, Vprime, phiddot, tmp, alpha_gmssm
!
      if (lhubble) then
        phi=f_ode(iaxi_phi)
        phidot=f_ode(iaxi_phidot)
        a=exp(f_ode(iaxi_lna))
        if (lrad_dom) then
          H=H_init*(ascale_ini/a)**2
        else
          select case (V_choice)
            case ('alpha_attractors')
              beta=sqrt(2./(3.*alpha))
              V=alpha*m_alpha*(tanh(beta*phi/2)**2)**n_alpha
              Vprime=alpha*m_alpha*n_alpha*beta*tanh(beta*phi/2)*(1./cosh(beta*phi/2)**2)
              case ('quadratic')
                V=.5*m_phi**2*phi**2
                Vprime=m_phi**2*phi
              case ('gmssm')
                tmp=phi/phi_0
                alpha_gmssm=1-alpha1_gmssm
                V=lambda_gmssm**4*(0.5*tmp**2-(alpha_gmssm*onethird)*tmp**6+&
                  (alpha_gmssm/10.)*tmp**10)
                Vprime=lambda_gmssm**4*(tmp-2*alpha_gmssm*tmp**5+&
                  alpha_gmssm*tmp**9)/phi_0
            case default
              call fatal_error("dspecial_dt: No such V_choice: ", trim(V_choice))
          endselect
          if (lbackreact) then
            H=sqrt(8.*pi*onethird*(1/mpl2)*(.5*phidot**2+V+rhoe+rhob))
          else
            H=sqrt(8.*pi*onethird*(1/mpl2)*(.5*phidot**2+V))
          endif
          phiddot=-3.*H*phidot-Vprime
        endif
        phiddot=-3.*H*phidot-Vprime
      else
        H=H_init
        a=1.0
      endif
    endsubroutine get_Hubble_and_scale_factor
!***********************************************************************
    subroutine dspecial_dt(f,df,p)
!
!  calculate right hand side of ONE OR MORE extra coupled PDEs
!  along the 'current' Pencil, i.e. f(l1:l2,m,n) where
!  m,n are global variables looped over in equ.f90
!
!  Due to the multi-step Runge Kutta timestepping used one MUST always
!  add to the present contents of the df array.  NEVER reset it to zero.
!
!  several precalculated Pencils of information are passed if for
!  efficiency.
!
      use Diagnostics
      use Sub
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type(pencil_case) :: p
      real, dimension (nx) :: AL, ALdot, AR, ARdot, ALddot, ARddot
      real, dimension (nx) :: imAL , imALdot, imAR, imARdot, imALddot, imARddot
      real, dimension (nx) :: jL, imjL, jR, imjR
      real :: phi, phidot, tmp, xsch, xEB, omega2L_max, omega2R_max, omega2_max
      real :: gauge_rate, phys_rate
      integer :: ik
!
      call keep_compiler_quiet(p)
!
!  identify module and boundary conditions
!
      if (headtt.or.ldebug) print*,'dspecial_dt: SOLVE dSPECIAL_dt'
!
!  Set the 8 variable
!
      AL=f(l1:l2,m,n,iaxi_AL)
      ALdot=f(l1:l2,m,n,iaxi_ALdot)
      AR=f(l1:l2,m,n,iaxi_AR)
      ARdot=f(l1:l2,m,n,iaxi_ARdot)
      imAL=f(l1:l2,m,n,iaxi_imAL)
      imALdot=f(l1:l2,m,n,iaxi_imALdot)
      imAR=f(l1:l2,m,n,iaxi_imAR)
      imARdot=f(l1:l2,m,n,iaxi_imARdot)
      if (lcurrent) then
        jL=f(l1:l2,m,n,iaxi_jL)
        imjL=f(l1:l2,m,n,iaxi_imjL)
        jR=f(l1:l2,m,n,iaxi_jR)
        imjR=f(l1:l2,m,n,iaxi_imjR)
      endif
!
      call get_Hubble_and_scale_factor(f_ode)
      phidot=f_ode(iaxi_phidot)
!
!  same with cosmic time; should also write in terms of psiddot and TRddot
!  But this is not currently done because of mixed terms.
!
      if (lcurrent .and. llorentz_for_dom) then
        omega_pl2=4*pi*alpha_em*ne/mass_e
        omega2=(k/a)*(k/a+abs(alpf*phidot))+omega_pl2
        omega2L = (k/a)*(k/a - alpf*phidot)+omega_pl2
        omega2R = (k/a)*(k/a + alpf*phidot)+omega_pl2
      elseif (lf2FF) then
        if (lf_evolve) then
          omega2L=(k/a)**2-n_fsqr*(n_fsqr+1.)*H**2
          omega2R=(k/a)**2-n_fsqr*(n_fsqr+1.)*H**2
        else
          omega2L=(k/a)**2-n_fsqr*(n_fsqr+1.)*H**2
          omega2R=(k/a)**2-n_fsqr*(n_fsqr+1.)*H**2
        endif
      else
        omega2=(k/a)*(k/a+abs(alpf*phidot))
        omega2L = (k/a)*(k/a - alpf*phidot)
        omega2R = (k/a)*(k/a + alpf*phidot)
      endif
      if (loverdamp) then
        sigma=const_sigma*a**(0.68)
        ALdot   = -omega2L/(sigma+H)*AL
        imALdot = -omega2L/(sigma+H)*imAL
        ALddot  = 0.0
        imALddot = 0.0
        ARdot   = -omega2R/(sigma+H)*AR
        imARdot = -omega2R/(sigma+H)*imAR
        ARddot  = 0.0
        imARddot = 0.0
      else
        if (lpre_recomb) then
          ALddot=-(const_sigma/a+H)*ALdot-omega2L*AL
          ARddot=-(const_sigma/a+H)*ARdot-omega2R*AR
          imALddot=-(const_sigma/a+H)*imALdot-omega2L*imAL
          imARddot=-(const_sigma/a+H)*imARdot-omega2R*imAR
        else
          if (lschwinger) then
            !XXX
            if (rhoe>0) then
              xsch = pi*mass_e**2 / sqrt(8*pi*alpha_em*rhoe)
            else
              xsch=999.
            endif
            if (lf2FF) then
              xEB  = pi*rhob/rhoe
            else
              xEB  = pi*abs(edotb_sum)/(2*rhoe)
            endif
       !     xEB  = pi*rhob/rhoe
            if (xsch > supp_factor) then
              sigma = 0.0
          !  elseif (xEB < 1.0e-12) then
          !    sigma = 0.0
            else
        !      sigma = (4*pi*alpha_em)**1.5/(6*pi**2) * &
        !              (abs(edotb_sum)/sqrt(2*rhoe))/(H*tanh(xEB)) * exp(-xsch)
              if (lf2FF) then
                sigma = sigma_zero*(exp(2*n_fsqr*nend)/a**(2*n_fsqr))*(4*pi*alpha_em)**1.5/(6*pi**2) * &
                      (4*rhoe*rhoe)**0.25/H
  !                    sqrt(2*rhoe)/(H*tanh(xEB)) * exp(-xsch)
       !         sigma=0.0
              else
                sigma = (4*pi*alpha_em)**1.5/(6*pi**2*a**4) * &
                      (abs(edotb_sum)/sqrt(2*rhoe))/(H*tanh(xEB)) * exp(-xsch)
        !        sigma = (4*pi*alpha_em)**1.5/(6*pi**2) * &
        !                sqrt(2*rhob)/(H*tanh(xEB)) * exp(-xsch)
              endif
            endif
            !XXX
!            if (sqrt(rhoe)<supp_factor*mass_e**2) then
             ! sigma=alpha_em**(1.5)/(2*pi**3)*sqrt(rhoe)/H
!              sigma=0.0
!            else
!              sigma=(4*pi*alpha_em)**(1.5)/(6*pi**2)*(abs(edotb_sum)/sqrt(2*rhoe))/(H*tanh(pi*sqrt(abs(edotb_sum)/rhoe)))*&
!                    exp(-(pi*mass_e**2)/(sqrt(8*pi*alpha_em*rhoe)))
!              sigma=(4*pi*alpha_em)**(1.5)/(6*pi**2)*sqrt(2*rhoe)/(H*tanh(pi*sqrt(abs(edotb_sum)/rhoe)))*&
!                    exp(-(pi*mass_e**2)/(sqrt(8*pi*alpha_em*rhoe)))
!            endif
          else
            sigma=const_sigma*a**(0.68)
          endif
          !XXX
          if (lcurrent) then
            if (lcoll_dom) then
              ALddot   = -(sigma+H)*ALdot - omega2L*AL
              imALddot = -(sigma+H)*imALdot - omega2L*imAL
            elseif (llorentz_for_dom) then
              ALddot   = -H*ALdot - omega2L*AL
              imALddot = -H*imALdot - omega2L*imAL
            else
              ALddot   = -H*ALdot -omega2L*AL + jL
              imALddot = -H*imALdot -omega2L*imAL + imjL
            endif
          elseif (lf2FF) then
            ALddot   = -(sigma+H)*ALdot - (omega2L-a_term*sigma*n_fsqr*H)*AL
            imALddot = -(sigma+H)*imALdot - (omega2L-a_term*sigma*n_fsqr*H)*imAL
          else
            where (lschwinger .and. (sigma+H) > overdamp_factor*sqrt(abs(omega2L(l1:l2))))
              ALdot   = -omega2L/(sigma+H)*AL
              imALdot = -omega2L/(sigma+H)*imAL
              ALddot  = 0.0
              imALddot = 0.0
            elsewhere
              ALddot   = -(sigma+H)*ALdot - omega2L*AL
              imALddot = -(sigma+H)*imALdot - omega2L*imAL
            endwhere
          endif
          if (lcurrent) then
            if (lcoll_dom) then
              ARddot   = -(sigma+H)*ARdot - omega2R*AR
              imARddot = -(sigma+H)*imARdot - omega2R*imAR
            elseif (llorentz_for_dom) then
              ARddot   = -H*ARdot - omega2R*AR
              imARddot = -H*imARdot - omega2R*imAR
            else
              ARddot   = -H*ARdot -omega2R*AR + jR
              imARddot = -H*imARdot -omega2R*imAR + imjR
            endif
          elseif (lf2FF) then
            ARddot   = -(sigma+H)*ARdot - (omega2R-a_term*sigma*n_fsqr*H)*AR
            imARddot = -(sigma+H)*imARdot - (omega2R-a_term*sigma*n_fsqr*H)*imAR
          else
            where (lschwinger .and. (sigma+H) > overdamp_factor*sqrt(abs(omega2R(l1:l2))))
              ARdot   = -omega2R/(sigma+H)*AR
              imARdot = -omega2R/(sigma+H)*imAR
              ARddot  = 0.0
              imARddot = 0.0
            elsewhere
              ARddot   = -(sigma+H)*ARdot - omega2R*AR
              imARddot = -(sigma+H)*imARdot - omega2R*imAR
            endwhere
          endif
          !XXX
  !        if (lschwinger .and. (sigma+H) > overdamp_factor*sqrt(maxval(omega2))) then
      !    if (lschwinger .and. (sigma+H) > overdamp_factor*alpf*H*sqrt(mpl2)) then
  !          ARdot   = -omega2R/(sigma+H)*AR
  !          ALdot   = -omega2L/(sigma+H)*AL
  !          imARdot = -omega2R/(sigma+H)*imAR
  !          imALdot = -omega2L/(sigma+H)*imAL
  !          ARddot   = 0.0
  !          imARddot = 0.0
  !          ALddot   = 0.0
  !          imALddot = 0.0
  !        else
  !          ALddot=-(sigma+H)*ALdot-omega2L*AL
  !          ARddot=-(sigma+H)*ARdot-omega2R*AR
  !          imALddot=-(sigma+H)*imALdot-omega2L*imAL
  !          imARddot=-(sigma+H)*imARdot-omega2R*imAR
  !        endif
        endif
      endif
      df(l1:l2,m,n,iaxi_AL)=df(l1:l2,m,n,iaxi_AL)+ALdot
      df(l1:l2,m,n,iaxi_AR )=df(l1:l2,m,n,iaxi_AR )+ARdot
      df(l1:l2,m,n,iaxi_ALdot)=df(l1:l2,m,n,iaxi_ALdot)+ALddot
      df(l1:l2,m,n,iaxi_ARdot)=df(l1:l2,m,n,iaxi_ARdot)+ARddot
      df(l1:l2,m,n,iaxi_imAL   )=df(l1:l2,m,n,iaxi_imAL   )+imALdot
      df(l1:l2,m,n,iaxi_imALdot)=df(l1:l2,m,n,iaxi_imALdot)+imALddot
      df(l1:l2,m,n,iaxi_imAR    )=df(l1:l2,m,n,iaxi_imAR    )+imARdot
      df(l1:l2,m,n,iaxi_imARdot )=df(l1:l2,m,n,iaxi_imARdot )+imARddot
      if (lcurrent) then
        omega_pl2=4*pi*alpha_em*ne/mass_e
        df(l1:l2,m,n,iaxi_jL)=df(l1:l2,m,n,iaxi_jL)-nu_eff*a**(-3.68)*&
                              jL-omega_pl2*a**(-3)*ALdoteff
        df(l1:l2,m,n,iaxi_imjL)=df(l1:l2,m,n,iaxi_imjL)-nu_eff*a**(-3.68)*&
                                imjL-omega_pl2*a**(-3)*imALdoteff
        df(l1:l2,m,n,iaxi_jR)=df(l1:l2,m,n,iaxi_jR)-nu_eff*a**(-3.68)*&
                              jR-omega_pl2*a**(-3)*ARdoteff
        df(l1:l2,m,n,iaxi_imjR)=df(l1:l2,m,n,iaxi_imjR)-nu_eff*a**(-3.68)*&
                                imjR-omega_pl2*a**(-3)*imARdoteff
      endif
!
!
!
      if (lfirst.and.ldt) then
        omega2L_max = maxval(abs(omega2L(l1:l2)))
        omega2R_max = maxval(abs(omega2R(l1:l2)))
        omega2_max = max(omega2L_max, omega2R_max)
        if (V_choice=='gmssm') then
          !XXX
          if ((sigma+H) > overdamp_factor*sqrt(omega2_max)) then
          ! Overdamped regime
            gauge_rate = omega2_max/(sigma+H)
          else
          ! Underdamped/tachyonic regime
            gauge_rate = sqrt(omega2_max)
          endif
          phys_rate = lambda_gmssm**2/phi_0
          dt1_special = Ndivt*max(gauge_rate, phys_rate)
          !XXX
!          if (lschwinger .and. sigma > H) then
!             if ((sigma+H) > overdamp_factor*sqrt(maxval(omega2))) then
          !   if ((sigma+H) > overdamp_factor*alpf*H*sqrt(mpl2)) then
!               dt1_special = Ndivt*max(maxval(abs(omega2))/sigma, max(lambda_gmssm**2/phi_0, maxval(k)/a))
!             else
!              dt1_special = Ndivt*max(sigma, max(lambda_gmssm**2/phi_0, maxval(k)/a))
!             endif
!          else
!            dt1_special = Ndivt*max(lambda_gmssm**2/phi_0, maxval(k)/a)
!          endif
        else
          if (loverdamp) then
            gauge_rate = omega2_max/(sigma+H)
            phys_rate = m_phi
            dt1_special = Ndivt*max(gauge_rate, phys_rate)
          else
!            if (const_sigma==0.) then
!              dt1_special = Ndivt*max(maxval(k)/a,max(m_phi,max(const_sigma/a, H)))
    !        dt1_special = Ndivt*max(maxval(k)/a,max(m_phi,max(sqrt(const_sigma*H), H)))
!            else
            if (lcurrent) then
              tmp=max(omega_pl2/nu_eff,sqrt(omega_pl2))
              dt1_special = Ndivt*max(maxval(k)/a,max(m_phi,max(tmp, H)))
            elseif (lf2FF) then
              tmp=sigma
              dt1_special = Ndivt*max(maxval(k)/a,max(m_phi,max(tmp, H)))
            elseif (const_sigma==0.) then
              dt1_special = Ndivt*max(maxval(k)/a,max(m_phi,max(const_sigma/a, H)))
            else
              tmp=(maxval(k)/a)*(maxval(k)/a+alpf*abs(phidot))
              dt1_special = Ndivt*max(maxval(k)/a,max(m_phi,max(tmp/const_sigma, H)))
            endif
          endif
        endif
        dt1_max=max(dt1_max,dt1_special)
      endif
!
!  diagnostics
!
      call calc_diagnostics_special(f,p)
!
    endsubroutine dspecial_dt
!***********************************************************************
    subroutine calc_diagnostics_special(f,p)
!
      use Diagnostics

      real, contiguous, dimension(:,:,:,:) :: f
      type(pencil_case) :: p
      real, dimension (nx) :: psi_anal, psidot_anal, TR_anal, TRdot_anal
      real, parameter :: fact=1.
!
      if (ldiagnos) then
        if (idiag_AL/=0)      call sum_mn_name(abs(f(l1:l2,m,n,iaxi_AL)),idiag_AL)
        if (idiag_ALdot/=0)   call sum_mn_name(abs(f(l1:l2,m,n,iaxi_ALdot)),idiag_ALdot)
        if (idiag_AR/=0)      call sum_mn_name(abs(f(l1:l2,m,n,iaxi_AR)),idiag_AR)
        if (idiag_ARdot/=0)   call sum_mn_name(abs(f(l1:l2,m,n,iaxi_ARdot)),idiag_ARdot)
        if (idiag_imAL/=0)    call sum_mn_name(abs(f(l1:l2,m,n,iaxi_imAL)),idiag_imAL)
        if (idiag_imAR/=0)    call sum_mn_name(abs(f(l1:l2,m,n,iaxi_imAR)),idiag_imAR)
        if (idiag_imALdot/=0) call sum_mn_name(abs(f(l1:l2,m,n,iaxi_imALdot)),idiag_imALdot)
        if (idiag_imARdot/=0) call sum_mn_name(abs(f(l1:l2,m,n,iaxi_imARdot)),idiag_imARdot)
        call save_name(k0,idiag_k0)
        call save_name(dk,idiag_dk)
        call save_name(rhoe, idiag_rhoe)
        call save_name(rhob, idiag_rhob)
        call save_name(edotb_sum, idiag_edotb)
        call save_name(sigma, idiag_sigma)
        call save_name(maxval(-omega2L), idiag_omega2)
      endif
!
    endsubroutine calc_diagnostics_special
!***********************************************************************
    subroutine calc_ode_dt(f_ode,phi,phidot,phiddot,H)
!
      use Mpicomm
      use Sub

      real, dimension(:), intent(IN) :: f_ode
      real, intent(OUT) :: phiddot, phidot, H, phi
      real :: beta, V, Vprime, alpha_gmssm, tmp
      real :: fact=1., sign_swap=1.
!
!  Set the all variable
!
      if (iaxi_phi > 0) phi = f_ode(iaxi_phi)
      if (iaxi_phidot > 0) phidot = f_ode(iaxi_phidot)
!
      call get_Hubble_and_scale_factor(f_ode)
      if (lhubble) then
        if (lrad_dom) then
          H=H_init*(ascale_ini/a)**2
          select case (V_choice)
            case ('alpha_attractors')
              beta=sqrt(2./(3.*alpha))
              V=alpha*m_alpha*(tanh(beta*phi/2)**2)**n_alpha
              Vprime=alpha*m_alpha*n_alpha*beta*tanh(beta*phi/2)*(1./cosh(beta*phi/2)**2)
            case ('quadratic')
              V=.5*m_phi**2*phi**2
              Vprime=m_phi**2*phi
            case ('gmssm')
              tmp=phi/phi_0
              alpha_gmssm=1-alpha1_gmssm
              V=lambda_gmssm**4*(0.5*tmp**2-(alpha_gmssm*onethird)*tmp**6+&
                (alpha_gmssm/10.)*tmp**10)
              Vprime=lambda_gmssm**4*(tmp-2*alpha_gmssm*tmp**5+&
                     alpha_gmssm*tmp**9)/phi_0
            case default
              call fatal_error("special_dspecial_dt_ode: No such V_choice: ", trim(V_choice))
          endselect
          phiddot=-3.*H*phidot-Vprime
        else
          select case (V_choice)
            case ('alpha_attractors')
              beta=sqrt(2./(3.*alpha))
              V=alpha*m_alpha*(tanh(beta*phi/2)**2)**n_alpha
              Vprime=alpha*m_alpha*n_alpha*beta*tanh(beta*phi/2)*(1./cosh(beta*phi/2)**2)
            case ('quadratic')
              V=.5*m_phi**2*phi**2
              Vprime=m_phi**2*phi
            case ('gmssm')
              tmp=phi/phi_0
              alpha_gmssm=1-alpha1_gmssm
              V=lambda_gmssm**4*(0.5*tmp**2-(alpha_gmssm*onethird)*tmp**6+&
                (alpha_gmssm/10.)*tmp**10)
              Vprime=lambda_gmssm**4*(tmp-2*alpha_gmssm*tmp**5+&
                     alpha_gmssm*tmp**9)/phi_0
            case default
              call fatal_error("special_dspecial_dt_ode: No such V_choice: ", trim(V_choice))
          endselect
          if (lbackreact) then
            H=sqrt(8.*pi*onethird*(1/mpl2)*(.5*phidot**2+V+rhoe+rhob))
          else
            H=sqrt(8.*pi*onethird*(1/mpl2)*(.5*phidot**2+V))
          endif
          phiddot=-3.*H*phidot-Vprime
        endif
      endif
      if (lbackreact) phiddot  =phiddot + alpf*edotb_sum/a**4

    endsubroutine calc_ode_dt
!***********************************************************************
    subroutine dspecial_dt_ode
!
!  Calculate right hand side(s) of one or more extra coupled ODEs.
!  Due to the multi-step Runge Kutta timestepping used one MUST always
!  add to the present contents of the df_ode array.  NEVER reset it to zero.
!
      real ::  phiddot, phidot
!
!  identify module and boundary conditions
!
      if (lgpu) then
        call read_sums_from_GPU
      endif
      if (headtt.or.ldebug) print*,'dspecial_dt: SOLVE dSPECIAL_dt'
!
      call calc_ode_dt(f_ode,phi,phidot,phiddot,H)
!
!  Choice whether or not we want to update the background
!
!  Possibility to evolve the Hubble parameter (in cosmic time)
!
      if (lhubble) then
        df_ode(iaxi_lna)=df_ode(iaxi_lna)+H
        df_ode(iaxi_phi)=df_ode(iaxi_phi)+phidot
        df_ode(iaxi_phidot)=df_ode(iaxi_phidot)+phiddot
      endif
!
!  diagnostics
!
      if (ldiagnos .and. .not. lgpu) then
        call calc_ode_diagnostics_special(f_ode)
      endif
!
    endsubroutine dspecial_dt_ode
!***********************************************************************
    subroutine  calc_ode_diagnostics_special(f_ode)
!
      use Diagnostics
      real, dimension(n_odevars) :: f_ode
      real :: phiddot

      if (lhubble) then
        call get_Hubble_and_scale_factor(f_ode)
        call save_name(a     ,idiag_a)
        call save_name(f_ode(iaxi_phi)   ,idiag_phi)
        call save_name(f_ode(iaxi_phidot),idiag_phidot)
        call save_name(H     ,idiag_H)
      endif

    endsubroutine  calc_ode_diagnostics_special 
!***********************************************************************
    subroutine read_special_init_pars(iomsg)
!
      use File_io, only: parallel_unit
!
      character(len=*), intent(out) :: iomsg
      integer :: iostat
!
      read(parallel_unit, NML=special_init_pars, IOSTAT=iostat, IOMSG=iomsg)
      if (iostat==0) iomsg=""
!
    endsubroutine read_special_init_pars
!***********************************************************************
    subroutine write_special_init_pars(unit)
!
      integer, intent(in) :: unit
!
      write(unit, NML=special_init_pars)
!
    endsubroutine write_special_init_pars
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
    subroutine input_persist_special_id(id,done)
!
      use IO, only: read_persist
!
      integer :: id
      logical :: done
!
!      print*,'ram_persist',id
      select case (id)
        case (id_record_SPECIAL_LNKMIN0)
          done=read_persist ('SPECIAL_LNKMIN0', lnkmin0)
          if (lroot .and. .not. done) print *, 'input_persist_special: ', lnkmin0
      endselect
!
    endsubroutine input_persist_special_id
!***********************************************************************
    subroutine input_persist_special
!
!  Read in the persistent special variables.
!
      use IO, only: read_persist
!
      logical :: error
!
      error = read_persist ('SPECIAL_LNKMIN0', lnkmin0)
      if (lroot .and. .not. error) print *, 'input_persist_special: lnkmin0: ', lnkmin0
!
    endsubroutine input_persist_special
!***********************************************************************
    logical function output_persistent_special()
!
      use IO, only: write_persist
!
      if (ip<=6.and.lroot .and. (lnkmin0>=0.)) print *,'output_persistent_special: ',lnkmin0
!
!  write details
!
      output_persistent_special = .true.
!
      if (write_persist ('SPECIAL_LNKMIN0', id_record_SPECIAL_LNKMIN0, lnkmin0)) return
!
      output_persistent_special = .false.
!
    endfunction output_persistent_special
!***********************************************************************
    subroutine special_before_boundary(f)
!
!  Possibility to modify the f array before the boundaries are
!  communicated.
!
!  Some precalculated pencils of data are passed in for efficiency
!  others may be calculated directly from the f array
!
      real, contiguous, dimension(:,:,:,:) :: f
      call keep_compiler_quiet(f)
!
    endsubroutine special_before_boundary
!***********************************************************************
    subroutine special_after_boundary(f)
!
!  Possibility to modify the f array after the boundaries are
!  communicated.
!  
    use Mpicomm, only: mpireduce_sum, mpibcast_real
    real, contiguous, dimension(:,:,:,:) :: f
!
    if (it == 1 .or. mod(it,ikdata)==0 .and. lfirst .and. llnk_spacing) then
      open (1, file=trim(directory_snap)//'/AR_and_AL.dat', form='formatted', position='append')
      write(1,*) t, lnk, f(l1:l2,m1,n1,iaxi_AR), f(l1:l2,m1,n1,iaxi_imAR), &
                               f(l1:l2,m1,n1,iaxi_AL), f(l1:l2,m1,n1,iaxi_imAL)
      close(1)
      open (1, file=trim(directory_snap)//'/ARdot_and_ALdot.dat', form='formatted', position='append')
      write(1,*) t, lnk, f(l1:l2,m1,n1,iaxi_ARdot), f(l1:l2,m1,n1,iaxi_imARdot), &
                               f(l1:l2,m1,n1,iaxi_ALdot), f(l1:l2,m1,n1,iaxi_imALdot)
      close(1)
      if (lcurrent) then
        open (1, file=trim(directory_snap)//'/jR_and_jL.dat', form='formatted', position='append')
        write(1,*) t, lnk, f(l1:l2,m1,n1,iaxi_jR), f(l1:l2,m1,n1,iaxi_imjR), &
                                 f(l1:l2,m1,n1,iaxi_jL), f(l1:l2,m1,n1,iaxi_imjL)
        close(1)
      endif
    endif
    n=n1
    m=m1
    call calc_integrand(f)
    call mpireduce_sum(sum(edotb),edotb_sum,1)
    call mpireduce_sum(sum(e2),rhoe,1)
    call mpireduce_sum(sum(b2),rhob,1)
    if (mod(it,ikdata)==0 .and. lfirst .and. llnk_spacing) then
      open (1, file=trim(directory_snap)//'/backreact.dat', form='formatted', position='append')
      write(1,*) t, lnk, edotb, e2, b2
      close(1)
    endif
    call mpibcast_real(rhob)
    call mpibcast_real(rhoe)
    call mpibcast_real(edotb_sum)
!            
    endsubroutine special_after_boundary
!***********************************************************************
    subroutine calc_integrand(f)
!
      real, dimension (mx,my,mz,mfarray), intent(IN) :: f
      real, dimension (nx) :: AR, ARdot, imAR, imARdot, AReff2, ARARdoteff, imARARdoteff
      real, dimension (nx) :: ARdoteff2, imAReff2, imARdoteff2
      real, dimension (nx) :: AL, ALdot, imAL, imALdot, ALALdoteff, imALALdoteff
      real, dimension (nx) :: ALeff2, imALeff2, ALdoteff2, imALdoteff2
      real, dimension (nx) :: psi, psidot, impsi , impsidot

      call get_Hubble_and_scale_factor(f_ode)
      AR   =f(l1:l2,m,n,iaxi_AR)
      ARdot=f(l1:l2,m,n,iaxi_ARdot)
      AL   =f(l1:l2,m,n,iaxi_AL)
      ALdot=f(l1:l2,m,n,iaxi_ALdot)
      imAR   =f(l1:l2,m,n,iaxi_imAR)
      imARdot=f(l1:l2,m,n,iaxi_imARdot)
      imAL   =f(l1:l2,m,n,iaxi_imAL)
      imALdot=f(l1:l2,m,n,iaxi_imALdot)
      if (lf2FF) then
        ARdoteff=ARdot-n_fsqr*H*AR
        imARdoteff=imARdot-n_fsqr*H*imAR
        ALdoteff=ALdot-n_fsqr*H*AL
        imALdoteff=imALdot-n_fsqr*H*imAL
      else
        ARdoteff=ARdot
        imARdoteff=imARdot
        ALdoteff=ALdot
        imALdoteff=imALdot
      endif
      AReff2=AR*AR
      ALeff2=AL*AL
      ARdoteff2=ARdot*ARdot
      ALdoteff2=ALdot*ALdot
      imAReff2=imAR*imAR
      imALeff2=imAL*imAL
      imARdoteff2=imARdot*imARdot
      imALdoteff2=imALdot*imALdot
      ARARdoteff=AR*ARdot
      imARARdoteff=imAR*imARdot
      ALALdoteff=AL*ALdot
      imALALdoteff=imAL*imALdot
      if (lquant_filter) then
        if (horizon_factor==0.) then
          if (headt.and.lfirst) print*,'horizon_factor=',horizon_factor
!          where (AReff2<1./(2.*a*H))
          where (AReff2<power_factor/(2.*k))
            ARdoteff=0.
            imARdoteff=0.
            ALdoteff=0.
            imALdoteff=0.
            AReff2=0.
            ALeff2=0.
            imAReff2=0.
            imALeff2=0.
            ALdoteff2=0.
            ARdoteff2=0.
            imARdoteff2=0.
            imALdoteff2=0.
            ARARdoteff=0.
            imARARdoteff=0.
            ALALdoteff=0.
            imALALdoteff=0.
          endwhere
        elseif (horizon_factor>0.) then
          where (k>(a*H*horizon_factor))
            AReff2=0.
            ALeff2=0.
            imAReff2=0.
            imALeff2=0.
            ALdoteff2=0.
            ARdoteff2=0.
            imARdoteff2=0.
            imALdoteff2=0.
            ARARdoteff=0.
            imARARdoteff=0.
            ALALdoteff=0.
            imALALdoteff=0.
          endwhere
        endif
      endif
      if (llnk_spacing_adjustable .or. llnk_spacing) then
        b2=0.5*(4.*pi*k**5*dlnk)*a**(-4)*(AReff2+imAReff2+ALeff2+imALeff2)/twopi**3
        if (lf2FF) then
          e2=0.5*(4.*pi*k**3*dlnk)*a**(-2)*(ARdoteff**2+imARdoteff**2+ALdoteff**2+imALdoteff**2)/twopi**3
!          e2=0.5*(4.*pi*k**3*dlnk)*a**(-2)/twopi**3*((ARdoteff2+imARdoteff2+ALdoteff2+imALdoteff2)&
!                                     +(n_fsqr*H)**2*(AReff2+imAReff2+ALeff2+imALeff2)&
!                                     -2*(n_fsqr*H)*(ARARdoteff+imARARdoteff+ALALdoteff+imALALdoteff))
        else
          e2=0.5*(4.*pi*k**3*dlnk)*a**(-2)*(ARdoteff2+imARdoteff2+ALdoteff2+imALdoteff2)/twopi**3
        endif
        edotb=(4.*pi*k**4*dlnk)*a*(ARARdoteff+imARARdoteff-ALALdoteff-imALALdoteff)/twopi**3
      else
        b2=0.5*(4.*pi*k**4*dk)*(AReff2+imAReff2+ALeff2+imALeff2)/twopi**3
        e2=0.5*(4.*pi*k**2*dk)*a**2*(ARdoteff2+imARdoteff2+ALdoteff2+imALdoteff2)/twopi**3
        edotb=(4.*pi*k**3*dk)*a*(ARARdoteff+imARARdoteff-ALALdoteff-imALALdoteff)/twopi**3
      endif
    endsubroutine calc_integrand
!***********************************************************************
    subroutine rprint_special(lreset,lwrite)
!
!  reads and registers print parameters relevant to special
!
      use Diagnostics
      use FArrayManager, only: farray_index_append
      use Sub
!
      logical :: lreset
      logical, optional :: lwrite
      integer :: iname, inamexy, inamexz
      logical :: lwr
!
      lwr = .false.
      if (present(lwrite)) lwr=lwrite
!
!  reset everything in case of reset
!  (this needs to be consistent with what is defined above!)
!
      if (lreset) then
        idiag_AL=0;      idiag_ALdot=0;   idiag_imAL=0
        idiag_AR=0;      idiag_ARdot=0;   idiag_imAR=0
        idiag_imARdot=0; idiag_imALdot=0; idiag_k0=0;   
        idiag_dk=0;      idiag_rhoe=0
        idiag_rhob=0;    idiag_edotb=0
        if (lhubble) then
          idiag_a=0; idiag_phi=0; idiag_phidot=0; idiag_H=0
        endif
!        if (lcurrent) idiag_jj=0
      endif
!
      do iname=1,nname
        call parse_name(iname,cname(iname),cform(iname),'AL' ,idiag_AL)
        call parse_name(iname,cname(iname),cform(iname),'ALdot',idiag_ALdot)
        call parse_name(iname,cname(iname),cform(iname),'imAL' ,idiag_imAL)
        call parse_name(iname,cname(iname),cform(iname),'AR' ,idiag_AR)
        call parse_name(iname,cname(iname),cform(iname),'ARdot' ,idiag_ARdot)
        call parse_name(iname,cname(iname),cform(iname),'imAR' ,idiag_imAR)
        call parse_name(iname,cname(iname),cform(iname),'imARdot' ,idiag_imARdot)
        call parse_name(iname,cname(iname),cform(iname),'imALdot' ,idiag_imALdot)
        call parse_name(iname,cname(iname),cform(iname),'k0' ,idiag_k0)
        call parse_name(iname,cname(iname),cform(iname),'dk' ,idiag_dk)
        call parse_name(iname,cname(iname),cform(iname),'rhoe' ,idiag_rhoe)
        call parse_name(iname,cname(iname),cform(iname),'rhob' ,idiag_rhob)
        call parse_name(iname,cname(iname),cform(iname),'edotb' ,idiag_edotb)
        call parse_name(iname,cname(iname),cform(iname),'sigma' ,idiag_sigma)
        call parse_name(iname,cname(iname),cform(iname),'omega2' ,idiag_omega2)
        if (lhubble) then
          call parse_name(iname,cname(iname),cform(iname),'a' ,idiag_a)
          call parse_name(iname,cname(iname),cform(iname),'phi' ,idiag_phi)
          call parse_name(iname,cname(iname),cform(iname),'phidot' ,idiag_phidot)
          call parse_name(iname,cname(iname),cform(iname),'H' ,idiag_H)
        endif
!        if (lcurrent) call parse_name(iname,cname(iname),cform(iname),'jj' ,idiag_jj)
      enddo
!
!  Check for those quantities for which we want z-averages.
!
    endsubroutine rprint_special
!***********************************************************************
! Subroutines below needed only for GPUs, if you do not care about GPUs don't worry about them
!***********************************************************************
    subroutine read_sums_from_GPU

      use GPU, only: get_gpu_reduced_vars,n_gpu_reduced_vars

      real, dimension(n_gpu_reduced_vars) :: tmp

      call get_gpu_reduced_vars(tmp)
      edotb_sum = tmp(1)
      rhoe      = tmp(2)
      rhob      = tmp(3)

    endsubroutine read_sums_from_GPU
!***********************************************************************
    subroutine pushpars2c(p_par)

    use Syscalls, only: copy_addr
    use General , only: string_to_enum

    integer, parameter :: n_pars=100
    integer(KIND=ikind8), dimension(n_pars) :: p_par

    call copy_addr(ndivt,p_par(5)) ! int
    call copy_addr(iaxi_al,p_par(6)) ! int
    call copy_addr(iaxi_aldot,p_par(7)) ! int
    call copy_addr(iaxi_imal,p_par(8)) ! int
    call copy_addr(iaxi_ar,p_par(9)) ! int
    call copy_addr(iaxi_ardot,p_par(10)) ! int
    call copy_addr(iaxi_imar,p_par(11)) ! int
    call copy_addr(iaxi_lna,p_par(12)) ! int
    call copy_addr(iaxi_phi,p_par(13)) ! int
    call copy_addr(iaxi_phidot,p_par(14)) ! int
    call copy_addr(iaxi_jl,p_par(15)) ! int
    call copy_addr(iaxi_imjl,p_par(16)) ! int
    call copy_addr(iaxi_jr,p_par(17)) ! int
    call copy_addr(iaxi_imjr,p_par(18)) ! int
    call copy_addr(alpf,p_par(19))
    call copy_addr(mpl2,p_par(20))
    call copy_addr(alpha,p_par(21))
    call copy_addr(m_alpha,p_par(22))
    call copy_addr(n_alpha,p_par(23))
    call copy_addr(lhubble,p_par(24)) ! bool
    call copy_addr(k,p_par(25)) ! (nx)
    call string_to_enum(enum_v_choice,v_choice)
    call copy_addr(enum_v_choice,p_par(26)) ! int
    call copy_addr(h_init,p_par(27))
    call copy_addr(llnk_spacing_adjustable,p_par(28)) ! bool
    call copy_addr(llnk_spacing,p_par(29)) ! bool
    call copy_addr(dlnk,p_par(30))
    call copy_addr(dk,p_par(31))
    call copy_addr(iaxi_imaldot,p_par(32)) ! int
    call copy_addr(iaxi_imardot,p_par(33)) ! int
    call copy_addr(m_phi,p_par(34))
    call copy_addr(phi_0,p_par(35))
    call copy_addr(lambda_gmssm,p_par(36))
    call copy_addr(alpha1_gmssm,p_par(37))
    call copy_addr(const_sigma,p_par(38))
    call copy_addr(lbackreact,p_par(39)) ! bool
    call copy_addr(lquant_filter,p_par(40)) ! bool
    call copy_addr(horizon_factor,p_par(41))
    call copy_addr(lschwinger,p_par(42)) ! bool
    call copy_addr(overdamp_factor,p_par(43))

    call copy_addr(ascale_ini,p_par(44))
    call copy_addr(mass_e,p_par(45))
    call copy_addr(alpha_em,p_par(46))
    call copy_addr(ne,p_par(47))
    call copy_addr(nu_eff,p_par(48))
    call copy_addr(supp_factor,p_par(49))
    call copy_addr(n_fsqr,p_par(50))
    call copy_addr(sigma_zero,p_par(51))
    call copy_addr(nend,p_par(52))
    call copy_addr(a_term,p_par(53))
    call copy_addr(lrad_dom,p_par(54)) ! bool
    call copy_addr(lcurrent,p_par(55)) ! bool
    call copy_addr(llorentz_for_dom,p_par(56)) ! bool
    call copy_addr(lcoll_dom,p_par(57)) ! bool
    call copy_addr(lpre_recomb,p_par(58)) ! bool
    call copy_addr(loverdamp,p_par(59)) ! bool
    call copy_addr(lf2ff,p_par(60)) ! bool
    call copy_addr(lf_evolve,p_par(61)) ! bool
    call copy_addr(ardoteff,p_par(62)) ! (nx)
    call copy_addr(imardoteff,p_par(63)) ! (nx)
    call copy_addr(aldoteff,p_par(64)) ! (nx)
    call copy_addr(imaldoteff,p_par(65)) ! (nx)
    endsubroutine pushpars2c
!***********************************************************************
!***********************************************************************
!
!********************************************************************
!************        DO NOT DELETE THE FOLLOWING       **************
!********************************************************************
!**  This is an automatically generated include file that creates  **
!**  copies dummy routines from nospecial.f90 for any Special      **
!**  routines not implemented in this file                         **
!**                                                                **
    include '../special_dummies.inc'
!********************************************************************
endmodule Special
