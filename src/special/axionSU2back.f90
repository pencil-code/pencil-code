! $Id$
!
!  Solve the lucky droplet model for many realizations.
!  The different realizations correspond to "meshpoints".
!  To add the contributions for each step, we use the usual
!  time step in the Pencil Code, so t is just the step, and
!  the accumulated collision times (after 125 steps or so)
!  for all realizations at the same time are the values in
!  the f-array.
!
!  16-apr-20/axel: adapted from nospecial.f90
!   5-jan-26/axel: added lalways_backreact_output to produce output independent of nswitch>0
!
!** AUTOMATIC CPARAM.INC GENERATION ****************************
! Declare (for generation of special_dummies.inc) the number of f array
! variables and auxiliary variables added by this module
!
! CPARAM logical, parameter :: lspecial = .true.
!
! MVAR CONTRIBUTION 4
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
  integer :: iaxi_Q=0, iaxi_Qdot=0, iaxi_chi=0, iaxi_chidot=0, Ndivt=100
  integer :: iaxi_psi=0, iaxi_psidot=0, iaxi_TR=0, iaxi_TRdot=0, iaxi_uR=0, iaxi_uRdot=0
  integer :: iaxi_psiL=0, iaxi_psiLdot=0, iaxi_TL=0, iaxi_TLdot=0, iaxi_uL=0, iaxi_uLdot=0
  integer :: iaxi_impsi=0, iaxi_impsidot=0, iaxi_imTR=0, iaxi_imTRdot=0, iaxi_imuR=0, iaxi_imuRdot=0
  integer :: iaxi_impsiL=0, iaxi_impsiLdot=0, iaxi_imTL=0, iaxi_imTLdot=0, iaxi_imuL=0, iaxi_imuLdot=0
  integer :: iaxi_lna=0, iaxi_phi=0, iaxi_phidot=0
!
  ! input parameters
  real :: a=0., k0=1e-2, dk=1e-2, ascale_ini=1.
  real :: fdecay=.003, g=1.11e-2, lam=500., mu=impossible
  real :: Q0=3e-4, Qdot0=0., chi_prefactor=.49, chidot0=impossible, H=1.04e-6
  real :: H_init
  real :: Mpl2=1., Hdot=0., lamf, Hscript
  real :: m_inflaton=1.275e-7, m_phi=1.275e-7, inflaton_ini=16., phi_ini=16.
  real :: alpha=0.1, m_alpha=3.285e-11, n_alpha=1.5
  real :: mscal=0., sgn_g=-1., mQ0=impossible
  real, dimension (nx) :: grand, grant, dgrant, rhoT, JJ_R, JJ_L
  real, dimension (nx) :: xmask_axion
  real, dimension (2) :: axion_sum_range=(/0.,1./)
  integer, dimension (nx) :: kindex_array
  real :: grand_sum, grant_sum, dgrant_sum, rhoT_sum
  real :: TRdoteff2km_sum, TRdoteff2m_sum, TReff2km_sum, TReff2m_sum, uReff2km_sum, uReff2m_sum, JJ_R_sum
  real :: TLdoteff2km_sum, TLdoteff2m_sum, TLeff2km_sum, TLeff2m_sum, uLeff2km_sum, uLeff2m_sum, JJ_L_sum
  real :: TRpsim_sum, TRpsikm_sum, TRpsidotm_sum, TRdotpsim_sum, JJ_sum

  real :: grand_sum_diagnos,dgrant_sum_diagnos
  real :: JJ_R_sum_diagnos, JJ_L_sum_diagnos, JJ_sum_diagnos
  real :: rhoT_sum_diagnos

  real :: sbackreact_Q=1., sbackreact_chi=1., sbackreact_JJ=1., tback=1e6, dtback=1e6
  real :: lnkmin0=-1., lnkmin0_dummy, lnkmax0, dlnk
  real :: nmin0=-1., nmax0=3., horizon_factor=0., sgn=1.
  real :: horizon_activator=100.
  real, dimension (nx) :: dt1_special, lnk
  logical :: lbackreact=.false., lwith_eps=.true., lupdate_background=.true.
  logical :: ldo_adjust_krange=.true., lswap_sign=.false.
  logical :: lwrite_krange=.true., lwrite_backreact=.true.
  logical :: lconf_time=.false., lanalytic=.false., lvariable_k=.false.
  logical :: llnk_spacing_adjustable=.false., llnk_spacing=.false.
  logical :: lim_psi_TR=.false., lleft_psiL_TL=.false., lkeep_mQ_const=.false.
  logical :: lhubble_var=.false., lhubble=.false., lSchwinger_scalar=.false.
  logical :: lmode_activator=.false.
  logical :: lalways_backreact_output=.false.
  character(len=50) :: init_axionSU2back='standard'
  character (len=labellen) :: V_choice='quadratic'
  character (len=labellen) :: alpha_attractors_choice='incorrect'
  namelist /special_init_pars/ &
    k0, dk, fdecay, g, lam, mu, Q0, Qdot0, chi_prefactor, chidot0, H, &
    lconf_time, Ndivt, lanalytic, lvariable_k, axion_sum_range, &
    llnk_spacing_adjustable, llnk_spacing, lim_psi_TR, lleft_psiL_TL, &
    nmin0, nmax0, ldo_adjust_krange, lswap_sign, sgn, m_inflaton, m_phi, &
    inflaton_ini, lhubble, V_choice, phi_ini, alpha, m_alpha, n_alpha, &
    alpha_attractors_choice, lSchwinger_scalar, mscal, sgn_g, mQ0, &
    lmode_activator, horizon_activator
!
  ! run parameters
  namelist /special_run_pars/ &
    k0, dk, fdecay, g, lam, mu, H, lwith_eps, lupdate_background, &
    lbackreact, sbackreact_Q, sbackreact_JJ, sbackreact_chi, tback, dtback, lconf_time, &
    Ndivt, lanalytic, lvariable_k, llnk_spacing_adjustable, llnk_spacing, &
    nmin0, nmax0, horizon_factor, axion_sum_range, lkeep_mQ_const, &
    ldo_adjust_krange, lswap_sign, lwrite_krange, lwrite_backreact, sgn, &
    lhubble_var, lhubble, mscal, sgn_g, lalways_backreact_output, &
    lmode_activator, horizon_activator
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
  integer :: idiag_Q   =0 ! DIAG_DOC: $Q$
  integer :: idiag_Qdot=0 ! DIAG_DOC: $\dot{Q}$
  integer :: idiag_Qddot=0! DIAG_DOC: $\ddot{Q}$
  integer :: idiag_chi =0 ! DIAG_DOC: $\chi$
  integer :: idiag_chidot =0 ! DIAG_DOC: $\dot{\chi}$
  integer :: idiag_chiddot =0 ! DIAG_DOC: $\ddot{\chi}$
  integer :: idiag_psi     =0 ! DIAG_DOC: $\psi$
  integer :: idiag_psiL    =0 ! DIAG_DOC: $\psi_L$
  integer :: idiag_psidot =0 ! DIAG_DOC: $\dot\psi$
  integer :: idiag_psiddot=0 ! DIAG_DOC: $\ddot\psi$
  integer :: idiag_TR     =0 ! DIAG_DOC: $T_R$
  integer :: idiag_TL     =0 ! DIAG_DOC: $T_L$
  integer :: idiag_uR     =0 ! DIAG_DOC: $u_R$
  integer :: idiag_uL     =0 ! DIAG_DOC: $u_L$
  integer :: idiag_TRdot =0 ! DIAG_DOC: $\dot T_R$
  integer :: idiag_TRddot=0 ! DIAG_DOC: $\ddot T_R$
  integer :: idiag_imTR=0 ! DIAG_DOC: $\Im T_R$
  integer :: idiag_psi_anal =0 ! DIAG_DOC: $\psi^{\rm anal}$
  integer :: idiag_TR_anal  =0 ! DIAG_DOC: $T_R^{\rm anal}$
  integer :: idiag_TReff2m  =0 ! DIAG_DOC: $|T_R|^2_{\rm eff}$
  integer :: idiag_TReff2km  =0 ! DIAG_DOC: $k|T_R|^2_{\rm eff}$
  integer :: idiag_TRdoteff2m  =0 ! DIAG_DOC: $|T_R\dot{T}_R|_{\rm eff}$
  integer :: idiag_TRdoteff2km  =0 ! DIAG_DOC: $k|T_R\dot{T}_R|_{\rm eff}$
  integer :: idiag_TRpsim  =0 ! DIAG_DOC: $\langle T_R^* \psi\rangle$
  integer :: idiag_TRpsikm  =0 ! DIAG_DOC: $\langle T_R^* \psi (k/a)\rangle$
  integer :: idiag_TRpsidotm  =0 ! DIAG_DOC: $\langle T_R^* \psi'\rangle$
  integer :: idiag_TRdotpsim  =0 ! DIAG_DOC: $\langle {T_R^*}' \psi\rangle$
  integer :: idiag_TLeff2m  =0 ! DIAG_DOC: $|T_L|^2_{\rm eff}$
  integer :: idiag_TLeff2km  =0 ! DIAG_DOC: $k|T_L|^2_{\rm eff}$
  integer :: idiag_uReff2m  =0 ! DIAG_DOC: $|u_R|^2_{\rm eff}$
  integer :: idiag_uReff2km  =0 ! DIAG_DOC: $k|u_R|^2_{\rm eff}$
  integer :: idiag_uLeff2m  =0 ! DIAG_DOC: $|u_L|^2_{\rm eff}$
  integer :: idiag_uLeff2km  =0 ! DIAG_DOC: $k|u_L|^2_{\rm eff}$
  integer :: idiag_TLdoteff2m  =0 ! DIAG_DOC: $|T_R\dot{T}_R|_{\rm eff}$
  integer :: idiag_TLdoteff2km  =0 ! DIAG_DOC: $k|T_R\dot{T}_R|_{\rm eff}$
  integer :: idiag_dgrant_up=0 ! DIAG_DOC: ${\cal T}^\chi$
  integer :: idiag_grand2=0 ! DIAG_DOC: ${\cal T}^Q$ (test)
  integer :: idiag_dgrant=0 ! DIAG_DOC: $\dot{\cal T}^\chi$
  integer :: idiag_rhoT=0 ! DIAG_DOC: $\rho_T$
  integer :: idiag_JJ_R=0 ! DIAG_DOC: $J_R$
  integer :: idiag_JJ_L=0 ! DIAG_DOC: $J_L$
  integer :: idiag_JJ=0   ! DIAG_DOC: $J$
  integer :: idiag_fact=0 ! DIAG_DOC: $\Theta(t)$
  integer :: idiag_k0=0   ! DIAG_DOC: $k0$
  integer :: idiag_dk=0   ! DIAG_DOC: $dk$
!
! z averaged diagnostics given in zaver.in
!
  integer :: idiag_grandxy=0      ! ZAVG_DOC: $\left< {\cal T}^Q\right>_{z}$
  integer :: idiag_grantxy=0      ! ZAVG_DOC: $\left< {\cal T}^\chi\right>_{z}$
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
!  19-feb-2019/axel: coded
!
      use FArrayManager
      use SharedVariables, only: put_shared_variable
!
!  Identify CVS/SVN version information.
!
      call svn_id( &
           "$Id$")
!
!  Set iaxionSU2back to consecutive numbers
!
      call farray_register_ode('axi_Q'     ,iaxi_Q)
      call farray_register_ode('axi_Qdot'  ,iaxi_Qdot)
      call farray_register_ode('axi_chi'   ,iaxi_chi)
      call farray_register_ode('axi_chidot',iaxi_chidot)
!
!  Possibility to evolve the Hubble parameter (in cosmic time)
!
      if (lhubble) then
        call farray_register_ode('axi_lna'   ,iaxi_lna)
        call farray_register_ode('axi_phi'   ,iaxi_phi)
        call farray_register_ode('axi_phidot',iaxi_phidot)
      endif
!
      call farray_register_pde('axi_psi'   ,iaxi_psi)
      call farray_register_pde('axi_psidot',iaxi_psidot)
      call farray_register_pde('axi_TR'    ,iaxi_TR)
      call farray_register_pde('axi_TRdot' ,iaxi_TRdot)
!
!  Possibility of including the imaginary parts.
!
      if (lim_psi_TR) then
        call farray_register_pde('axi_impsi'   ,iaxi_impsi)
        call farray_register_pde('axi_impsidot',iaxi_impsidot)
        call farray_register_pde('axi_imTR'    ,iaxi_imTR)
        call farray_register_pde('axi_imTRdot' ,iaxi_imTRdot)
      endif
!
!  Possibility of including left-handed modes.
!
      if (lleft_psiL_TL) then
        call farray_register_pde('axi_psiL'   ,iaxi_psiL)
        call farray_register_pde('axi_psiLdot',iaxi_psiLdot)
        call farray_register_pde('axi_TL'     ,iaxi_TL)
        call farray_register_pde('axi_TLdot'  ,iaxi_TLdot)
        call farray_register_pde('axi_impsiL'   ,iaxi_impsiL)
        call farray_register_pde('axi_impsiLdot',iaxi_impsiLdot)
        call farray_register_pde('axi_imTL'     ,iaxi_imTL)
        call farray_register_pde('axi_imTLdot'  ,iaxi_imTLdot)
      endif
!
!  Possibility of scalar Schwinger current
!
      if (lSchwinger_scalar) then
        call farray_register_pde('axi_uR'     ,iaxi_uR)
        call farray_register_pde('axi_uRdot'  ,iaxi_uRdot)
        call farray_register_pde('axi_imuR'   ,iaxi_imuR)
        call farray_register_pde('axi_imuRdot',iaxi_imuRdot)
        call farray_register_pde('axi_uL'     ,iaxi_uL)
        call farray_register_pde('axi_uLdot'  ,iaxi_uLdot)
        call farray_register_pde('axi_imuL'   ,iaxi_imuL)
        call farray_register_pde('axi_imuLdot',iaxi_imuLdot)
      endif
!
    endsubroutine register_special
!***********************************************************************
    subroutine initialize_special(f)
!
!  called by run.f90 after reading parameters, but before the time loop
!
!  19-feb-2019/axel: coded
!
!
      real, contiguous, dimension(:,:,:,:) :: f
      real :: lnH, lna, a
      real :: phidot
      real :: V, beta
      integer :: ik
!
!  Initialize any module variables which are parameter dependent
!
      lamf=lam/fdecay
!
      if (lconf_time .and. lhubble) then
          call fatal_error("initialize_special","with lconf_time, lhubble not yet implemented")
      endif
!
!  Compute lnkmin0 and lnkmax0. Even for a linear k-range, dlnk
!  is needed to determine the output of k-range and grand etc.
!  Possibility to evolve the Hubble parameter (in cosmic time)
!
      a=ascale_ini
      if (lhubble) then
        phidot=0.
        select case (V_choice)
          case ('alpha_attractors')
            beta=sqrt(2./(3.*alpha))
            V=alpha*m_alpha*(tanh(beta*phi_ini/2)**2)**n_alpha
          case ('quadratic') ; V=.5*(m_phi*phi_ini)**2
          case default
            call fatal_error("initialize_special: No such V_choice: ", trim(V_choice))
        endselect
        H=sqrt(onethird*(.5*phidot**2+V))
      endif

      lna=log(a)
      lnH=log(H)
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
          kindex_array=nint((lnk-lnkmin0)/dlnk)
        endif
      elseif (llnk_spacing) then
        do ik=1,nx
          lnk(ik)=nmin0+lnH+lna+dlnk*(ik-1+ipx*nx)
          k(ik)=exp(lnk(ik))
        enddo
        lnkmin0_dummy=lnkmin0
        if (ip<10) print*,'iproc,lnk=',iproc,lnk
        kindex_array=nint((lnk-lnkmin0)/dlnk)
      else
        do ik=1,nx
          k(ik)=k0+dk*(ik-1+ipx*nx)
        enddo
        lnk=impossible
        lnkmin0_dummy=nmin0+lnH+lna
        kindex_array=nint((k-k0)/dk)
      endif
!
!  Compute mask for error diagnostics
!
      if (l1 == l2) then
        xmask_axion = 1.
      else
        where (      kindex_array >= nint(mx*axion_sum_range(1)-1) &
               .and. kindex_array <= nint(mx*axion_sum_range(2)-1))
          xmask_axion = 1.
        elsewhere
          xmask_axion = 0.
        endwhere
      endif
 !
      call keep_compiler_quiet(f)
      H_init = H
!
    endsubroutine initialize_special
!***********************************************************************
    subroutine init_special(f)
!
!  initialise special condition; called from start.f90
!   2-dec-2022/axel: coded
!
      use Sub
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension (nx) :: psi, psidot, TR, TRdot, uR, uRdot
      real, dimension (nx) :: impsi, impsidot, imTR, imTRdot, imuR, imuRdot
      real :: chi0, V, Uprime0, beta, fourier_factor
      real :: a, xi0
!
!
!  Initial condition; depends on k, which is here set to x.
!
      select case (init_axionSU2back)
        case ('nothing'); if (lroot) print*,'nothing'
        case ('standard')
          chi0=chi_prefactor*pi*fdecay
          Uprime0=-mu**4/fdecay*sin(chi0/fdecay)
          a=ascale_ini
          if (lconf_time) then
            tstart=-1/(a*H)
            t=tstart
            if (ip<10) print*,'k=',k
            if (lhubble) then
              call fatal_error("init_special","with lconf_time, lhubble not yet implemented")
            endif
            psi=(1./sqrt(2.*k))*cos(-k*t)
            psidot=(k/sqrt(2.*k))*sin(-k*t)
            TR=(1./sqrt(2.*k))*cos(-k*t)
            TRdot=(k/sqrt(2.*k))*sin(-k*t)
            if (lim_psi_TR) then
              impsi=(1./sqrt(2.*k))*sin(-k*t)
              impsidot=(-k/sqrt(2.*k))*cos(-k*t)
              imTR=(1./sqrt(2.*k))*sin(-k*t)
              imTRdot=(-k/sqrt(2.*k))*cos(-k*t)
            endif
          else
            if (ip<10) print*,'k=',k
            if (lhubble) then
              f_ode(iaxi_lna)=log(ascale_ini)
              f_ode(iaxi_phi)=phi_ini
              f_ode(iaxi_phidot)=0.
              select case (V_choice)
                case ('alpha_attractors')
                  beta=sqrt(2./(3.*alpha))
                  V=alpha*m_alpha*(tanh(beta*phi_ini/2)**2)**n_alpha
                case ('quadratic') ; V=.5*(m_phi*phi_ini)**2
                case default
                  call fatal_error("init_special: No such V_choice: ", trim(V_choice))
              endselect
              H=sqrt(onethird*(.5*f_ode(iaxi_phidot)**2+V))
!
!  Compute Q0 either based on a given value of mu (if given)
!  or based on Q0, so mQ0=g*Q0/H.
!  case1: no mu, no mQ0: not possible
!  case2: no mu, mQ0 given: xi0=mQ0+1./mQ0 --> mu, Uprime0
!  case3: mu given, no mQ0 
!  case4: mu given, mQ0 given: not possible

              if (mu==impossible) then
                if (mQ0==impossible) then
                  call fatal_error("init_special","either mQ0 must be given if no mu is given")
                else
                  xi0=mQ0+1./mQ0
                  Q0=mQ0*H/g
                  mu=(fdecay/sin(chi0/fdecay)*(6.*xi0*H**2/lamf+3.*lamf*H**4*mQ0**3/g**2))**.25
  !mu=   5.6150519586053321E-004
                  Uprime0=-mu**4/fdecay*sin(chi0/fdecay)
                  if (lroot) print*,'mQ0 is given: mQ0,xi0=',mQ0,xi0
                endif
                if (lroot) print*,'mu is given: mu=',mu
              else
!
!  the expression for Q0 is correct only for chi0=0
!
                if (mQ0==impossible) then
                  if (lroot) print*,'Uprime0 is already computed: Uprime0=',Uprime0
                  Q0=(-Uprime0/(3.*g*lamf*H))**onethird
                  xi0=g*Q0/H+H/(g*Q0)
                  mQ0=g*Q0/H
                else
                  call fatal_error("init_special","giving both mQ0 and mu is impossible")
                endif
                if (lroot) print*,'mQ0 is given: mQ0,xi0=',mQ0,xi0
                if (lroot) print*,'mu is given: mu=',mu
              endif
              if (lroot) print*,'Uprime0 is already computed: Uprime0=',Uprime0
              if (lroot) print*,'(a) Q0=',Q0
!
!  In all 4 cases, chidot0 has to be compute
!
              if (chidot0==impossible) chidot0=2.*H*xi0/lamf
            else
              a=exp(H*t)
            endif
!
!  need k
!
            if (lmode_activator) then
              psi=0.; psidot=0.; TR=0.; TRdot=0.
              if (lim_psi_TR) then
                impsi=0.; impsidot=0.; imTR=0.; imTRdot=0.
              endif
            else
              psi=(ascale_ini/sqrt(2.*k))*cos(k/(ascale_ini*H))
              psidot=(k/sqrt(2.*k))*sin(k/(ascale_ini*H))
              TR=(ascale_ini/sqrt(2.*k))*cos(k/(ascale_ini*H))
              TRdot=(k/sqrt(2.*k))*sin(k/(ascale_ini*H))
              if (lim_psi_TR) then
                impsi=(ascale_ini/sqrt(2.*k))*sin(k/(ascale_ini*H))
                impsidot=(-k/sqrt(2.*k))*cos(k/(ascale_ini*H))
                imTR=(ascale_ini/sqrt(2.*k))*sin(k/(ascale_ini*H))
                imTRdot=(-k/sqrt(2.*k))*cos(k/(ascale_ini*H))
              endif
            endif
!
            if (lSchwinger_scalar) then
              if (lmode_activator) then
                uR=0.; uRdot=0.; imuR=0.; imuRdot=0.
              else
                fourier_factor=1./twopi**1.5
                uR=fourier_factor*(ascale_ini/sqrt(2.*k))*cos(k/(ascale_ini*H))
                uRdot=fourier_factor*(k/sqrt(2.*k))*sin(k/(ascale_ini*H))
                imuR=fourier_factor*(ascale_ini/sqrt(2.*k))*sin(k/(ascale_ini*H))
                imuRdot=fourier_factor*(-k/sqrt(2.*k))*cos(k/(ascale_ini*H))
              endif
            endif
!
          endif
!
!  ODE variables (exist only on root processor)
!
          if (lroot) then
            f_ode(iaxi_Q)=Q0
            f_ode(iaxi_Qdot)=Qdot0
            f_ode(iaxi_chi)=chi0
            f_ode(iaxi_chidot)=chidot0
!
!  Possibility to evolve the Hubble parameter (in cosmic time)
!
            if (lhubble) then
            endif
          endif
!
!  PDE variables
!
          do n=n1,n2
          do m=m1,m2
            f(l1:l2,m,n,iaxi_psi)=psi
            f(l1:l2,m,n,iaxi_psidot)=psidot
            f(l1:l2,m,n,iaxi_TR)=TR
            f(l1:l2,m,n,iaxi_TRdot)=TRdot
            if (lim_psi_TR) then
              f(l1:l2,m,n,iaxi_impsi)=impsi
              f(l1:l2,m,n,iaxi_impsidot)=impsidot
              f(l1:l2,m,n,iaxi_imTR)=imTR
              f(l1:l2,m,n,iaxi_imTRdot)=imTRdot
            endif
            if (lleft_psiL_TL) then
              f(l1:l2,m,n,iaxi_psiL     )=psi
              f(l1:l2,m,n,iaxi_psiLdot  )=psidot
              f(l1:l2,m,n,iaxi_TL       )=TR
              f(l1:l2,m,n,iaxi_TLdot    )=TRdot
              f(l1:l2,m,n,iaxi_impsiL   )=impsi
              f(l1:l2,m,n,iaxi_impsiLdot)=impsidot
              f(l1:l2,m,n,iaxi_imTL     )=imTR
              f(l1:l2,m,n,iaxi_imTLdot  )=imTRdot
              if (lSchwinger_scalar) then
                f(l1:l2,m,n,iaxi_uR)=uR
                f(l1:l2,m,n,iaxi_uRdot)=uRdot
                f(l1:l2,m,n,iaxi_imuR)=imuR
                f(l1:l2,m,n,iaxi_imuRdot)=imuRdot
                f(l1:l2,m,n,iaxi_uL       )=uR
                f(l1:l2,m,n,iaxi_uLdot    )=uRdot
                f(l1:l2,m,n,iaxi_imuL     )=imuR
                f(l1:l2,m,n,iaxi_imuLdot  )=imuRdot
              endif
            endif
          enddo
          enddo
          !write(6,1000) 'iproc,TR=',iproc,TR
!
        case default
          call fatal_error("init_special","no such init_axionSU2back: "//trim(init_axionSU2back))
      endselect
!
1000  format(a,2x,i3,1p,80e14.6)
    endsubroutine init_special
!***********************************************************************
    subroutine pencil_criteria_special()
!
!  All pencils that this special module depends on are specified here.
!
!  18-07-06/tony: coded
!
    endsubroutine pencil_criteria_special
!***********************************************************************
    subroutine pencil_interdep_special(lpencil_in)
!
!  Interdependency among pencils provided by this module are specified here.
!
!  18-07-06/tony: coded
!
      logical, dimension(npencils) :: lpencil_in
!
      call keep_compiler_quiet(lpencil_in)
!
    endsubroutine pencil_interdep_special
!***********************************************************************
    subroutine calc_pencils_special(f,p)
!
!  Calculate Hydro pencils.
!  Most basic pencils should come first, as others may depend on them.
!
!   24-nov-04/tony: coded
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
    subroutine get_Hubble
!
    real :: phi,phidot,U,V,beta,chi,chidot,Q,Qdot
!
!  29-jul-25/TP: carved from dspecial_dt/dt_ode
!
!  Possibility to evolve the Hubble parameter (in cosmic time)
!
      if (lhubble) then
        chi=f_ode(iaxi_chi)
        chidot=f_ode(iaxi_chidot)
        Qdot = f_ode(iaxi_Qdot)
        Q    = f_ode(iaxi_Q)
        phi=f_ode(iaxi_phi)
        phidot=f_ode(iaxi_phidot)
        U=mu**4*(1.+cos(chi/fdecay))
        select case (V_choice)
          case ('alpha_attractors')
            beta=sqrt(2./(3.*alpha))
            V=alpha*m_alpha*(tanh(beta*phi/2)**2)**n_alpha
          case ('quadratic') ; V=.5*(m_phi*phi)**2
          case default
            call fatal_error("dspecial_dt: No such V_choice: ", trim(V_choice))
        endselect
        a=exp(f_ode(iaxi_lna))
        H=sqrt(onethird*(.5*phidot**2+V+.5*chidot**2+U+1.5*(Qdot+H*Q)**2+1.5*g**2*Q**4))
      else if (lgpu) then
        H=H_init
      endif
!
    endsubroutine get_Hubble
!***********************************************************************
    subroutine get_analytical_solution(psi_anal,psidot_anal,TR_anal,TRdot_anal)
!
      real, dimension(nx), intent(OUT) :: psi_anal,psidot_anal,TR_anal,TRdot_anal
      if (lconf_time) then
        psi_anal=(1./sqrt(2.*k))*cos(-k*t)
        psidot_anal=(k/sqrt(2.*k))*sin(-k*t)
        TR_anal=(1./sqrt(2.*k))*cos(-k*t)
        TRdot_anal=(k/sqrt(2.*k))*sin(-k*t)
      else
        psi_anal=(1./sqrt(2.*k))*cos(k/(a*H))
        psidot_anal=(k/sqrt(2.*k))*sin(k/(a*H))
        TR_anal=(1./sqrt(2.*k))*cos(k/(a*H))
        TRdot_anal=(k/sqrt(2.*k))*sin(k/(a*H))
      endif
!
    endsubroutine get_analytical_solution
!***********************************************************************
    real function get_a_current() result(a_current)
!
!  Determine a_current from the correct source for each Hubble path
!
        if (lhubble) then
          a_current = a
        else if (lconf_time) then
          a_current = -1./(H*t)
        else
          a_current = exp(H*t)
        endif
    endfunction get_a_current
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
!   2-dec-2022/axel: coded
!   1-sep-2023/axel: implemented lwith_eps with conformal time.
!
      use Diagnostics
      use Sub
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type(pencil_case) :: p
      real, dimension (nx) :: psi , psidot , psiddot , TR, TRdot, TRddot, uR, uRdot, uRddot
      real, dimension (nx) :: psiL, psiLdot, psiLddot, TL, TLdot, TLddot, uL, uLdot, uLddot
      real, dimension (nx) :: psi_anal, psidot_anal, TR_anal, TRdot_anal
      real, dimension (nx) :: impsi , impsidot , impsiddot , imTR, imTRdot, imTRddot, imuR, imuRdot, imuRddot
      real, dimension (nx) :: impsiL, impsiLdot, impsiLddot, imTL, imTLdot, imTLddot, imuL, imuLdot, imuLddot
      real, dimension (nx) :: epsQE, epsQB
      real :: Q, Qdot, chi, chidot, adot, addot
      real :: Uprime, mQ, xi
      real :: sign_swap=1.
      real, parameter :: fact=1.
      real :: epsilon_sr,inflaton
      real :: a_current
!
      call keep_compiler_quiet(p)
!
!  identify module and boundary conditions
!
      if (headtt.or.ldebug) print*,'dspecial_dt: SOLVE dSPECIAL_dt'
!
!  Set the 8 variable
!
      if (.not. lmode_activator) then
        psi=f(l1:l2,m,n,iaxi_psi)
        psidot=f(l1:l2,m,n,iaxi_psidot)
        TR=f(l1:l2,m,n,iaxi_TR)
        TRdot=f(l1:l2,m,n,iaxi_TRdot)
      else
        psi=0.; psidot=0.; TR=0.; TRdot=0.
      endif
!
      if (lim_psi_TR .and. .not. lmode_activator) then
        impsi=f(l1:l2,m,n,iaxi_impsi)
        impsidot=f(l1:l2,m,n,iaxi_impsidot)
        imTR=f(l1:l2,m,n,iaxi_imTR)
        imTRdot=f(l1:l2,m,n,iaxi_imTRdot)
      else if (lim_psi_TR) then
        impsi=0.; impsidot=0.; imTR=0.; imTRdot=0.
      endif
!
      if (lleft_psiL_TL .and. .not. lmode_activator) then
        psiL     =f(l1:l2,m,n,iaxi_psiL)
        psiLdot  =f(l1:l2,m,n,iaxi_psiLdot)
        TL       =f(l1:l2,m,n,iaxi_TL)
        TLdot    =f(l1:l2,m,n,iaxi_TLdot)
        impsiL   =f(l1:l2,m,n,iaxi_impsiL)
        impsiLdot=f(l1:l2,m,n,iaxi_impsiLdot)
        imTL     =f(l1:l2,m,n,iaxi_imTL)
        imTLdot  =f(l1:l2,m,n,iaxi_imTLdot)
      else if (lleft_psiL_TL) then
        psiL=0.; psiLdot=0.; TL=0.; TLdot=0.
        impsiL=0.; impsiLdot=0.; imTL=0.; imTLdot=0.
      endif
!
      if (lSchwinger_scalar .and. .not. lmode_activator) then
        uR     =f(l1:l2,m,n,iaxi_uR)
        uRdot  =f(l1:l2,m,n,iaxi_uRdot)
        imuR   =f(l1:l2,m,n,iaxi_imuR)
        imuRdot=f(l1:l2,m,n,iaxi_imuRdot)
        uL     =f(l1:l2,m,n,iaxi_uL)
        uLdot  =f(l1:l2,m,n,iaxi_uLdot)
        imuL   =f(l1:l2,m,n,iaxi_imuL)
        imuLdot=f(l1:l2,m,n,iaxi_imuLdot)
      else
        uR=0.; uRdot=0.; imuR=0.; imuRdot=0.
        uL=0.; uLdot=0.; imuL=0.; imuLdot=0.
      endif
!
!  make ODE variables available (should exist on all processors)
!
      Q=f_ode(iaxi_Q)
      Qdot=f_ode(iaxi_Qdot)
      chi=f_ode(iaxi_chi)
      chidot=f_ode(iaxi_chidot)
      call get_Hubble
!
!  Mode activator: birth BD IC when k/(aH)=100 is first crossed.
!  Covers psiR, TR, psiL, TL (tensor) and uR, uL (Schwinger scalar).
!  Replace 100.0 by horizon_activator=100 (by default)
!
      if (lmode_activator) then
        a_current = get_a_current()
!
!  Activate psiR and TR
!
        where (k <= a_current*H*horizon_activator .and. abs(f(l1:l2,m,n,iaxi_TR)) < 1e-50)
          f(l1:l2,m,n,iaxi_psi)    = (1./sqrt(2.*k))*cos(k/(a_current*H))
          f(l1:l2,m,n,iaxi_psidot) = (k/(a_current*sqrt(2.*k)))*sin(k/(a_current*H))
          f(l1:l2,m,n,iaxi_TR)     = (1./sqrt(2.*k))*cos(k/(a_current*H))
          f(l1:l2,m,n,iaxi_TRdot)  = (k/(a_current*sqrt(2.*k)))*sin(k/(a_current*H))
        endwhere
        if (lim_psi_TR) then
          where (k <= a_current*H*horizon_activator .and. abs(f(l1:l2,m,n,iaxi_imTR)) < 1e-50)
            f(l1:l2,m,n,iaxi_impsi)    = (1./sqrt(2.*k))*sin(k/(a_current*H))
            f(l1:l2,m,n,iaxi_impsidot) = -(k/(a_current*sqrt(2.*k)))*cos(k/(a_current*H))
            f(l1:l2,m,n,iaxi_imTR)     = (1./sqrt(2.*k))*sin(k/(a_current*H))
            f(l1:l2,m,n,iaxi_imTRdot)  = -(k/(a_current*sqrt(2.*k)))*cos(k/(a_current*H))
          endwhere
        endif
!
!  Activate psiL and TL
!
        if (lleft_psiL_TL) then
          where (k <= a_current*H*horizon_activator .and. abs(f(l1:l2,m,n,iaxi_TL)) < 1e-50)
            f(l1:l2,m,n,iaxi_psiL)     = (1./sqrt(2.*k))*cos(k/(a_current*H))
            f(l1:l2,m,n,iaxi_psiLdot)  = (k/(a_current*sqrt(2.*k)))*sin(k/(a_current*H))
            f(l1:l2,m,n,iaxi_TL)       = (1./sqrt(2.*k))*cos(k/(a_current*H))
            f(l1:l2,m,n,iaxi_TLdot)    = (k/(a_current*sqrt(2.*k)))*sin(k/(a_current*H))
            f(l1:l2,m,n,iaxi_impsiL)   = (1./sqrt(2.*k))*sin(k/(a_current*H))
            f(l1:l2,m,n,iaxi_impsiLdot)= -(k/(a_current*sqrt(2.*k)))*cos(k/(a_current*H))
            f(l1:l2,m,n,iaxi_imTL)     = (1./sqrt(2.*k))*sin(k/(a_current*H))
            f(l1:l2,m,n,iaxi_imTLdot)  = -(k/(a_current*sqrt(2.*k)))*cos(k/(a_current*H))
          endwhere
        endif
!
!  Load tensor/psi from (possibly just modified) f
!
        psi    =f(l1:l2,m,n,iaxi_psi)
        psidot =f(l1:l2,m,n,iaxi_psidot)
        TR     =f(l1:l2,m,n,iaxi_TR)
        TRdot  =f(l1:l2,m,n,iaxi_TRdot)
        if (lim_psi_TR) then
          impsi    =f(l1:l2,m,n,iaxi_impsi)
          impsidot =f(l1:l2,m,n,iaxi_impsidot)
          imTR     =f(l1:l2,m,n,iaxi_imTR)
          imTRdot  =f(l1:l2,m,n,iaxi_imTRdot)
        endif
        if (lleft_psiL_TL) then
          psiL     =f(l1:l2,m,n,iaxi_psiL)
          psiLdot  =f(l1:l2,m,n,iaxi_psiLdot)
          TL       =f(l1:l2,m,n,iaxi_TL)
          TLdot    =f(l1:l2,m,n,iaxi_TLdot)
          impsiL   =f(l1:l2,m,n,iaxi_impsiL)
          impsiLdot=f(l1:l2,m,n,iaxi_impsiLdot)
          imTL     =f(l1:l2,m,n,iaxi_imTL)
          imTLdot  =f(l1:l2,m,n,iaxi_imTLdot)
        endif
!
!  Activate uR and uL (Schwinger scalar)
!
        if (lSchwinger_scalar) then
          where (k <= a_current*H*horizon_activator .and. &
                 abs(f(l1:l2,m,n,iaxi_uR))   < 1e-50 .and. &
                 abs(f(l1:l2,m,n,iaxi_imuR)) < 1e-50)
            f(l1:l2,m,n,iaxi_uR)      =  (1./twopi**1.5)*(1./sqrt(2.*k))*cos(k/(a_current*H))
            f(l1:l2,m,n,iaxi_imuR)    =  (1./twopi**1.5)*(1./sqrt(2.*k))*sin(k/(a_current*H))
            f(l1:l2,m,n,iaxi_uRdot)   =  (1./twopi**1.5)*(k/(a_current*sqrt(2.*k)))*sin(k/(a_current*H))
            f(l1:l2,m,n,iaxi_imuRdot) = -(1./twopi**1.5)*(k/(a_current*sqrt(2.*k)))*cos(k/(a_current*H))
          endwhere
          where (k <= a_current*H*horizon_activator .and. &
                 abs(f(l1:l2,m,n,iaxi_uL))   < 1e-50 .and. &
                 abs(f(l1:l2,m,n,iaxi_imuL)) < 1e-50)
            f(l1:l2,m,n,iaxi_uL)      =  (1./twopi**1.5)*(1./sqrt(2.*k))*cos(k/(a_current*H))
            f(l1:l2,m,n,iaxi_imuL)    =  (1./twopi**1.5)*(1./sqrt(2.*k))*sin(k/(a_current*H))
            f(l1:l2,m,n,iaxi_uLdot)   =  (1./twopi**1.5)*(k/(a_current*sqrt(2.*k)))*sin(k/(a_current*H))
            f(l1:l2,m,n,iaxi_imuLdot) = -(1./twopi**1.5)*(k/(a_current*sqrt(2.*k)))*cos(k/(a_current*H))
          endwhere
          uR     =f(l1:l2,m,n,iaxi_uR)
          uRdot  =f(l1:l2,m,n,iaxi_uRdot)
          imuR   =f(l1:l2,m,n,iaxi_imuR)
          imuRdot=f(l1:l2,m,n,iaxi_imuRdot)
          uL     =f(l1:l2,m,n,iaxi_uL)
          uLdot  =f(l1:l2,m,n,iaxi_uLdot)
          imuL   =f(l1:l2,m,n,iaxi_imuL)
          imuLdot=f(l1:l2,m,n,iaxi_imuLdot)
        endif
!
      endif  ! lmode_activator
!
!  Possibility of keeping mQ constant, i,e., we keep mQ=g*Q0/H
!  Need to have Q on all processors.
!
      if (lkeep_mQ_const) then
        mQ=g*Q0/H
        xi=mQ+1./mQ
        epsQE=(mQ*H/g)**2
        epsQB=epsQE*mQ**2
        if (headt) print*,'AXEL: mQ, xi, epsQE, epsQB=', mQ, xi, epsQE, epsQB
      else
        mQ=g*Q/H
      endif
!
!  Set other parameters
!
      Uprime=-mu**4/fdecay*sin(chi/fdecay)
      if (lconf_time) then
        if (lhubble_var) then
          epsilon_sr=0.8*(1+tanh(0.3*(log(-1/(H*t))-18)))*0.5
          a=-1./(H*t*(1-epsilon_sr))
          Hscript=a*H
          if (.not.lkeep_mQ_const) then
            xi=lamf*chidot*(0.5/Hscript)
            epsQE=(Qdot/a+H*Q)**2/(Mpl2*H**2)
          endif
        else
          a=-1./(H*t)
          Hscript=a*H
          if (.not.lkeep_mQ_const) then
            xi=lamf*chidot*(-0.5*t)
            epsQE=(Qdot/a+H*Q)**2/(Mpl2*H**2)
          endif
        endif
      elseif (lhubble_var) then
        inflaton=inflaton_ini-sqrt(2./3.)*m_inflaton*t
        a=exp((inflaton_ini**2-inflaton**2)*0.25)
        H=0.41*m_inflaton*inflaton
        if (.not.lkeep_mQ_const) then
          xi=lamf*chidot/(2.*H)
          epsQE=(Qdot+H*Q)**2/(Mpl2*H**2)
        endif
      else
        if (.not.lhubble) a=exp(H*t)
        if (.not.lkeep_mQ_const) then
          xi=lamf*chidot/(2.*H)
          epsQE=(Qdot+H*Q)**2/(Mpl2*H**2)
        endif
      endif
      if (.not.lkeep_mQ_const) then
        epsQB=g**2*Q**4/(Mpl2*H**2)
      endif
!
!  analytical solution
!
      call get_analytical_solution(psi_anal,psidot_anal,TR_anal,TRdot_anal)
!
!  perturbation: when lwith_eps=T, we replace Q -> sqrt(epsQE)
!  and mQ*Q -> sqrt(epsQB).
!
      if (lconf_time) then
        if (lwith_eps) then
          psiddot=-(k**2-2./t**2)*psi &
           !+(2.*sqrt(epsQE)/t)*TRdot+((2.*sqrt(epsQB)*(mQ+sgn*k*t))/t**2)*TR
            +2.*sqrt(epsQE)/t*TRdot+2.*sqrt(epsQB)*(mQ+sgn*k*t)/t**2*TR
         !TRddot=-(k**2+(2.*(mQ*xi+sgn*k*t*(mQ+xi)))/t**2)*TR-(2.*sqrt(epsQE))/t*psidot &
          TRddot=-(k**2+2.*(mQ*xi+sgn*k*t*(mQ+xi))/t**2)*TR-2.*sqrt(epsQE)/t*psidot &
           !+(2.*sqrt(epsQE))/t**2*psi+(2.*sqrt(epsQB))/t**2*(mQ+sgn*k*t)*psi
            +2./t**2*(sqrt(epsQB)*(mQ+sgn*k*t)+sqrt(epsQE))*psi
          if (lim_psi_TR) then
            impsiddot=-(k**2-2./t**2)*impsi &
             !+(2.*sqrt(epsQE)/t)*imTRdot+((2.*sqrt(epsQB)*(mQ+sgn*k*t))/t**2)*imTR
              +2.*sqrt(epsQE)/t*imTRdot+2.*sqrt(epsQB)*(mQ+sgn*k*t)/t**2*imTR
           !imTRddot=-(k**2+(2.*(mQ*xi+sgn*k*t*(mQ+xi)))/t**2)*imTR-(2.*sqrt(epsQE))/t*impsidot &
            imTRddot=-(k**2+2.*(mQ*xi+sgn*k*t*(mQ+xi))/t**2)*imTR-2.*sqrt(epsQE)/t*impsidot &
             !+(2.*sqrt(epsQE))/t**2*impsi+(2.*sqrt(epsQB))/t**2*(mQ+sgn*k*t)*impsi
              +2./t**2*(sqrt(epsQB)*(mQ+sgn*k*t)+sqrt(epsQE))*impsi
          endif
!
!  Left-handed modes (conformal, with epsilon formulation)
!
          if (lleft_psiL_TL) then
            psiLddot=-(k**2-2./t**2)*psiL &
              +(2.*sqrt(epsQE)/t)*TLdot+((2.*sqrt(epsQB)*(mQ-sgn*k*t))/t**2)*TL
            TLddot=-(k**2+(2.*(mQ*xi-sgn*k*t*(mQ+xi)))/t**2)*TL-(2.*sqrt(epsQE))/t*psiLdot &
              +(2.*sqrt(epsQE))/t**2*psiL+(2.*sqrt(epsQB))/t**2*(mQ-sgn*k*t)*psiL
            impsiLddot=-(k**2-2./t**2)*impsiL &
              +(2.*sqrt(epsQE)/t)*imTLdot+((2.*sqrt(epsQB)*(mQ-sgn*k*t))/t**2)*imTL
            imTLddot=-(k**2+(2.*(mQ*xi-sgn*k*t*(mQ+xi)))/t**2)*imTL-(2.*sqrt(epsQE))/t*impsiLdot &
              +(2.*sqrt(epsQE))/t**2*impsiL+(2.*sqrt(epsQB))/t**2*(mQ-sgn*k*t)*impsiL
          endif
        else
          if (lswap_sign) then
            sign_swap=-1.
          else
            sign_swap=+1.
          endif
          psiddot=-(k**2-2.*(1.-Q**2*(mQ**2-1.))/t**2)*psi &
            +sign_swap*(2.*Q/t)*TRdot+((2.*mQ*Q*(mQ+sgn*k*t))/t**2)*TR
          TRddot=-(k**2+(2.*(mQ*xi+sgn*k*t*(mQ+xi)))/t**2)*TR-sign_swap*(2.*Q)/t*psidot &
            +sign_swap*(2.*Q)/t**2*psi+(2.*mQ*Q)/t**2*(mQ+sgn*k*t)*psi
          if (lim_psi_TR) then
            impsiddot=-(k**2-2.*(1-Q**2*(mQ**2-1.))/t**2)*impsi &
              +sign_swap*(2.*Q/t)*imTRdot+((2.*mQ*Q*(mQ+sgn*k*t))/t**2)*imTR
            imTRddot=-(k**2+(2.*(mQ*xi+sgn*k*t*(mQ+xi)))/t**2)*imTR-sign_swap*(2.*Q)/t*impsidot &
              +sign_swap*(2.*Q)/t**2*impsi+(2.*mQ*Q)/t**2*(mQ+sgn*k*t)*impsi
          endif
!
!  Left-handed modes
!
          if (lleft_psiL_TL) then
            psiLddot=-(k**2-2.*(1.-Q**2*(mQ**2-1.))/t**2)*psiL &
              +(2.*Q/t)*TLdot+((2.*mQ*Q*(mQ-sgn*k*t))/t**2)*TL
            TLddot=-(k**2+(2.*(mQ*xi-sgn*k*t*(mQ+xi)))/t**2)*TL-(2.*Q)/t*psiLdot &
              +(2.*Q)/t**2*psiL+(2.*mQ*Q)/t**2*(mQ-sgn*k*t)*psiL
            impsiLddot=-(k**2-2.*(1-Q**2*(mQ**2-1.))/t**2)*impsiL &
              +(2.*Q/t)*imTLdot+((2.*mQ*Q*(mQ-sgn*k*t))/t**2)*imTL
            imTLddot=-(k**2+(2.*(mQ*xi-sgn*k*t*(mQ+xi)))/t**2)*imTL-(2.*Q)/t*impsiLdot &
              +(2.*Q)/t**2*impsiL+(2.*mQ*Q)/t**2*(mQ-sgn*k*t)*impsiL
          endif
        endif
!
!  When lanalytic, overwrite corresponding points with zero.
!
        if (lanalytic) then
!          where (k>(a*H*4.5))
          where (k>(a*H*20.0))
            df(l1:l2,m,n,iaxi_psi)=0.
            df(l1:l2,m,n,iaxi_psidot)=0.
            df(l1:l2,m,n,iaxi_TR)=0.
            df(l1:l2,m,n,iaxi_TRdot)=0.
            f(l1:l2,m,n,iaxi_psi)=psi_anal
            f(l1:l2,m,n,iaxi_psidot)=psidot_anal
            f(l1:l2,m,n,iaxi_TR)=TR_anal
            f(l1:l2,m,n,iaxi_TRdot)=TRdot_anal
          elsewhere
            df(l1:l2,m,n,iaxi_psi)=df(l1:l2,m,n,iaxi_psi)+psidot
            df(l1:l2,m,n,iaxi_psidot)=df(l1:l2,m,n,iaxi_psidot)+psiddot
            df(l1:l2,m,n,iaxi_TR)=df(l1:l2,m,n,iaxi_TR)+TRdot
            df(l1:l2,m,n,iaxi_TRdot)=df(l1:l2,m,n,iaxi_TRdot)+TRddot
          endwhere
        else
          df(l1:l2,m,n,iaxi_psi   )=df(l1:l2,m,n,iaxi_psi   )+psidot
          df(l1:l2,m,n,iaxi_psidot)=df(l1:l2,m,n,iaxi_psidot)+psiddot
          df(l1:l2,m,n,iaxi_TR    )=df(l1:l2,m,n,iaxi_TR    )+TRdot
          df(l1:l2,m,n,iaxi_TRdot )=df(l1:l2,m,n,iaxi_TRdot )+TRddot
          if (lim_psi_TR) then
            df(l1:l2,m,n,iaxi_impsi   )=df(l1:l2,m,n,iaxi_impsi   )+impsidot
            df(l1:l2,m,n,iaxi_impsidot)=df(l1:l2,m,n,iaxi_impsidot)+impsiddot
            df(l1:l2,m,n,iaxi_imTR    )=df(l1:l2,m,n,iaxi_imTR    )+imTRdot
            df(l1:l2,m,n,iaxi_imTRdot )=df(l1:l2,m,n,iaxi_imTRdot )+imTRddot
          endif
!
!  left-handed modes (to be checked, not finalized)
!
          if (lleft_psiL_TL) then
            df(l1:l2,m,n,iaxi_psiL     )=df(l1:l2,m,n,iaxi_psiL     )+psiLdot
            df(l1:l2,m,n,iaxi_psiLdot  )=df(l1:l2,m,n,iaxi_psiLdot  )+psiLddot
            df(l1:l2,m,n,iaxi_TL       )=df(l1:l2,m,n,iaxi_TL       )+TLdot
            df(l1:l2,m,n,iaxi_TLdot    )=df(l1:l2,m,n,iaxi_TLdot    )+TLddot
            df(l1:l2,m,n,iaxi_impsiL   )=df(l1:l2,m,n,iaxi_impsiL   )+impsiLdot
            df(l1:l2,m,n,iaxi_impsiLdot)=df(l1:l2,m,n,iaxi_impsiLdot)+impsiLddot
            df(l1:l2,m,n,iaxi_imTL     )=df(l1:l2,m,n,iaxi_imTL     )+imTLdot
            df(l1:l2,m,n,iaxi_imTLdot  )=df(l1:l2,m,n,iaxi_imTLdot  )+imTLddot
          endif
        endif
      else
!
!  same with cosmic time; should also write in terms of psiddot and TRddot
!  But this is not currently done because of mixed terms.
!
        if (lanalytic) then
!          where (k>(a*H*4.5))
          where (k>(a*H*20.0))
            df(l1:l2,m,n,iaxi_psi)=0.
            df(l1:l2,m,n,iaxi_psidot)=0.
            df(l1:l2,m,n,iaxi_TR)=0.
            df(l1:l2,m,n,iaxi_TRdot)=0.
            f(l1:l2,m,n,iaxi_psi)=psi_anal
            f(l1:l2,m,n,iaxi_psidot)=psidot_anal
            f(l1:l2,m,n,iaxi_TR)=TR_anal
            f(l1:l2,m,n,iaxi_TRdot)=TRdot_anal
          elsewhere
            df(l1:l2,m,n,iaxi_psi   )=df(l1:l2,m,n,iaxi_psi   )+psidot
            df(l1:l2,m,n,iaxi_psidot)=df(l1:l2,m,n,iaxi_psidot) &
              -H*psidot-(k**2/a**2-2.*H**2+2.*Q**2*H**2*(mQ**2-1.))*psi &
              -2.*H*Q*TRdot+2.*mQ*Q*H**2*(mQ-k/(a*H))*TR
            df(l1:l2,m,n,iaxi_TR)=df(l1:l2,m,n,iaxi_TR)+TRdot
            df(l1:l2,m,n,iaxi_TRdot)=df(l1:l2,m,n,iaxi_TRdot) &
              -H*TRdot-(k**2/a**2+2.*H**2*(mQ*xi-k/(a*H)*(mQ+xi)))*TR+2.*H*Q*psidot &
              +2.*Q*H**2*psi+2.*mQ*Q*H**2*(mQ-k/(a*H))*psi
          endwhere
        else
          if (lwith_eps) then
            psiddot=-H*psidot-(k**2/a**2-2.*H**2)*psi-2.*H*sqrt(epsQE)*TRdot &
              +2.*H**2*sqrt(epsQB)*(mQ-sgn*k/(a*H))*TR
            TRddot=-H*TRdot-(k**2/a**2+2.*H**2*(mQ*xi-sgn*k/(a*H)*(mQ+xi)))*TR &
              +2.*H*sqrt(epsQE)*psidot &
              +2.*H**2*(sqrt(epsQB)*(mQ-sgn*k/(a*H))+sqrt(epsQE))*psi
            if (lim_psi_TR) then
              impsiddot=-H*impsidot-(k**2/a**2-2.*H**2)*impsi-2.*H*sqrt(epsQE)*imTRdot &
                +2.*H**2*sqrt(epsQB)*(mQ-sgn*k/(a*H))*imTR
              imTRddot=-H*imTRdot-(k**2/a**2+2.*H**2*(mQ*xi-sgn*k/(a*H)*(mQ+xi)))*imTR &
                +2.*H*sqrt(epsQE)*impsidot &
                +2.*H**2*(sqrt(epsQB)*(mQ-sgn*k/(a*H))+sqrt(epsQE))*impsi
            endif
            if (lleft_psiL_TL) then
              psiLddot=-H*psiLdot-(k**2/a**2-2.*H**2)*psiL-2.*H*sqrt(epsQE)*TLdot &
                +2.*H**2*sqrt(epsQB)*(mQ+sgn*k/(a*H))*TL
              TLddot=-H*TLdot-(k**2/a**2+2.*H**2*(mQ*xi+sgn*k/(a*H)*(mQ+xi)))*TL &
                +2.*H*sqrt(epsQE)*psiLdot &
                +2.*H**2*(sqrt(epsQB)*(mQ+sgn*k/(a*H))+sqrt(epsQE))*psiL
              impsiLddot=-H*impsiLdot-(k**2/a**2-2.*H**2)*impsiL-2.*H*sqrt(epsQE)*imTLdot &
                +2.*H**2*sqrt(epsQB)*(mQ+sgn*k/(a*H))*imTL
              imTLddot=-H*imTLdot-(k**2/a**2+2.*H**2*(mQ*xi+sgn*k/(a*H)*(mQ+xi)))*imTL &
                +2.*H*sqrt(epsQE)*impsiLdot &
                +2.*H**2*(sqrt(epsQB)*(mQ+sgn*k/(a*H))+sqrt(epsQE))*impsiL
            endif
!
!  Schwinger. But it is not clear whether this applies to the current time or the updated one for Hdot.
!  Currently only for cosmic time.
!
            if (lSchwinger_scalar) then
              adot=a*H
              addot=adot*H+Hdot*a
              uRddot=-H*uRdot-(k**2/a**2-sgn_g*k*H*mQ/a+(.75*H**2*mQ**2+mscal**2-(addot+H*adot)/a))*uR
              uLddot=-H*uLdot-(k**2/a**2+sgn_g*k*H*mQ/a+(.75*H**2*mQ**2+mscal**2-(addot+H*adot)/a))*uL
              imuRddot=-H*imuRdot-(k**2/a**2-sgn_g*k*H*mQ/a+(.75*H**2*mQ**2+mscal**2-(addot+H*adot)/a))*imuR
              imuLddot=-H*imuLdot-(k**2/a**2+sgn_g*k*H*mQ/a+(.75*H**2*mQ**2+mscal**2-(addot+H*adot)/a))*imuL
            endif
          else
!
!  when lwith_eps=F (but not happening now)
!
            psiddot=-H*psidot-(k**2/a**2-2.*H**2+2.*Q**2*H**2*(mQ**2-1.))*psi &
              -2.*H*Q*TRdot+2.*mQ*Q*H**2*(mQ-sgn*k/(a*H))*TR
            TRddot=-H*TRdot-(k**2/a**2+2.*H**2*(mQ*xi-sgn*k/(a*H)*(mQ+xi)))*TR+2.*H*Q*psidot &
              +2.*Q*H**2*psi+2.*mQ*Q*H**2*(mQ-sgn*k/(a*H))*psi
            if (lim_psi_TR) then
              impsiddot=-H*impsidot-(k**2/a**2-2.*H**2+2.*Q**2*H**2*(mQ**2-1.))*impsi &
                -2.*H*Q*imTRdot+2.*mQ*Q*H**2*(mQ-sgn*k/(a*H))*imTR
              imTRddot=-H*imTRdot-(k**2/a**2+2.*H**2*(mQ*xi-sgn*k/(a*H)*(mQ+xi)))*imTR+2.*H*Q*impsidot &
                +2.*Q*H**2*impsi+2.*mQ*Q*H**2*(mQ-sgn*k/(a*H))*impsi
            endif
            if (lleft_psiL_TL) then
              psiLddot=-H*psiLdot-(k**2/a**2-2.*H**2+2.*Q**2*H**2*(mQ**2-1.))*psiL &
                -2.*H*Q*TLdot+2.*mQ*Q*H**2*(mQ+sgn*k/(a*H))*TL
              TLddot=-H*TLdot-(k**2/a**2+2.*H**2*(mQ*xi+sgn*k/(a*H)*(mQ+xi)))*TL+2.*H*Q*psiLdot &
                +2.*Q*H**2*psiL+2.*mQ*Q*H**2*(mQ+sgn*k/(a*H))*psiL
              impsiLddot=-H*impsiLdot-(k**2/a**2-2.*H**2+2.*Q**2*H**2*(mQ**2-1.))*impsiL &
                -2.*H*Q*imTLdot+2.*mQ*Q*H**2*(mQ+sgn*k/(a*H))*imTL
              imTLddot=-H*imTLdot-(k**2/a**2+2.*H**2*(mQ*xi+sgn*k/(a*H)*(mQ+xi)))*imTL+2.*H*Q*impsiLdot &
                +2.*Q*H**2*impsiL+2.*mQ*Q*H**2*(mQ+sgn*k/(a*H))*impsiL
            endif
          endif
          df(l1:l2,m,n,iaxi_psi)=df(l1:l2,m,n,iaxi_psi)+psidot
          df(l1:l2,m,n,iaxi_TR )=df(l1:l2,m,n,iaxi_TR )+TRdot
          df(l1:l2,m,n,iaxi_psidot)=df(l1:l2,m,n,iaxi_psidot)+psiddot
          df(l1:l2,m,n,iaxi_TRdot)=df(l1:l2,m,n,iaxi_TRdot)+TRddot
          if (lim_psi_TR) then
            df(l1:l2,m,n,iaxi_impsi   )=df(l1:l2,m,n,iaxi_impsi   )+impsidot
            df(l1:l2,m,n,iaxi_impsidot)=df(l1:l2,m,n,iaxi_impsidot)+impsiddot
            df(l1:l2,m,n,iaxi_imTR    )=df(l1:l2,m,n,iaxi_imTR    )+imTRdot
            df(l1:l2,m,n,iaxi_imTRdot )=df(l1:l2,m,n,iaxi_imTRdot )+imTRddot
          endif
!
!  left-handed modes (to be checked, not finalized)
!
          if (lleft_psiL_TL) then
            df(l1:l2,m,n,iaxi_psiL     )=df(l1:l2,m,n,iaxi_psiL     )+psiLdot
            df(l1:l2,m,n,iaxi_psiLdot  )=df(l1:l2,m,n,iaxi_psiLdot  )+psiLddot
            df(l1:l2,m,n,iaxi_TL       )=df(l1:l2,m,n,iaxi_TL       )+TLdot
            df(l1:l2,m,n,iaxi_TLdot    )=df(l1:l2,m,n,iaxi_TLdot    )+TLddot
            df(l1:l2,m,n,iaxi_impsiL   )=df(l1:l2,m,n,iaxi_impsiL   )+impsiLdot
            df(l1:l2,m,n,iaxi_impsiLdot)=df(l1:l2,m,n,iaxi_impsiLdot)+impsiLddot
            df(l1:l2,m,n,iaxi_imTL     )=df(l1:l2,m,n,iaxi_imTL     )+imTLdot
            df(l1:l2,m,n,iaxi_imTLdot  )=df(l1:l2,m,n,iaxi_imTLdot  )+imTLddot
          endif
!
          if (lSchwinger_scalar) then
            df(l1:l2,m,n,iaxi_uR     )=df(l1:l2,m,n,iaxi_uR     )+uRdot
            df(l1:l2,m,n,iaxi_uRdot  )=df(l1:l2,m,n,iaxi_uRdot  )+uRddot
            df(l1:l2,m,n,iaxi_imuR   )=df(l1:l2,m,n,iaxi_imuR   )+imuRdot
            df(l1:l2,m,n,iaxi_imuRdot)=df(l1:l2,m,n,iaxi_imuRdot)+imuRddot
            df(l1:l2,m,n,iaxi_uL     )=df(l1:l2,m,n,iaxi_uL     )+uLdot
            df(l1:l2,m,n,iaxi_uLdot  )=df(l1:l2,m,n,iaxi_uLdot  )+uLddot
            df(l1:l2,m,n,iaxi_imuL   )=df(l1:l2,m,n,iaxi_imuL   )+imuLdot
            df(l1:l2,m,n,iaxi_imuLdot)=df(l1:l2,m,n,iaxi_imuLdot)+imuLddot
          endif
        endif
      endif
!
      if (lupdate_courant_dt) then
        if (lconf_time) then
          dt1_special = Ndivt*abs(Hscript)
        else
          dt1_special = Ndivt*abs(H)
        endif
        dt1_max=max(dt1_max,dt1_special)
      endif
!
!  diagnostics
!
      call calc_diagnostics_special(f,p)
      if (ldiagnos) then
        !TP: these are here for now since would have to refactor more to get them out of the RHS
        call sum_mn_name(psiddot,idiag_psiddot)
        call sum_mn_name(TRddot,idiag_TRddot)
      endif

    endsubroutine dspecial_dt
!***********************************************************************
    subroutine calc_diagnostics_special(f,p)
!
!  29-jul-25/TP: carved from dspecial_dt
!
      use Diagnostics
      use Mpicomm, only: mpiallreduce_sum, mpibcast

      real, contiguous, dimension(:,:,:,:) :: f
      type(pencil_case) :: p
      real, dimension (nx) :: psi_anal, psidot_anal, TR_anal, TRdot_anal
      real, parameter :: fact=1.
      integer :: n_active_TR_loc, n_active_uR_loc
      real    :: r_active_TR, r_active_uR
      real :: a_current

      call keep_compiler_quiet(p)

      if (ldiagnos) then

        call get_analytical_solution(psi_anal,psidot_anal,TR_anal,TRdot_anal)

        call sum_mn_name(psi_anal,idiag_psi_anal)
        call sum_mn_name(TR_anal,idiag_TR_anal)
        call sum_mn_name(f(l1:l2,m,n,iaxi_psi),idiag_psi)
        call sum_mn_name(f(l1:l2,m,n,iaxi_psiL),idiag_psiL)
        call sum_mn_name(f(l1:l2,m,n,iaxi_psidot),idiag_psidot)
        call sum_mn_name(f(l1:l2,m,n,iaxi_TR),idiag_TR)
        ! if statements below prevent out-of-bounds access in f-array.
        if (idiag_TL/=0) call sum_mn_name(f(l1:l2,m,n,iaxi_TL),idiag_TL)
        if (idiag_uR/=0) call sum_mn_name(f(l1:l2,m,n,iaxi_uR),idiag_uR)
        if (idiag_uL/=0) call sum_mn_name(f(l1:l2,m,n,iaxi_uL),idiag_uL)
        if (idiag_TRdot/=0) call sum_mn_name(f(l1:l2,m,n,iaxi_TRdot),idiag_TRdot)
        if (idiag_imTR/=0) call sum_mn_name(f(l1:l2,m,n,iaxi_imTR),idiag_imTR)
        call save_name(TReff2m_sum,idiag_TReff2m)
        call save_name(TReff2km_sum,idiag_TReff2km)
        call save_name(TRdoteff2m_sum,idiag_TRdoteff2m)
        call save_name(TRdoteff2km_sum,idiag_TRdoteff2km)
        call save_name(TRpsim_sum,idiag_TRpsim)
        call save_name(TRpsikm_sum,idiag_TRpsikm)
        call save_name(TRpsidotm_sum,idiag_TRpsidotm)
        call save_name(TRdotpsim_sum,idiag_TRdotpsim)
        call save_name(TLeff2m_sum,idiag_TLeff2m)
        call save_name(TLeff2km_sum,idiag_TLeff2km)
        call save_name(TLdoteff2m_sum,idiag_TLdoteff2m)
        call save_name(TLdoteff2km_sum,idiag_TLdoteff2km)
        call save_name(grand_sum_diagnos,idiag_grand2)
        call save_name(dgrant_sum_diagnos,idiag_dgrant)
        call save_name(rhoT_sum_diagnos,idiag_rhoT)
        call save_name(uReff2m_sum,idiag_uReff2m)
        call save_name(uReff2km_sum,idiag_uReff2km)
        call save_name(uLeff2m_sum,idiag_uLeff2m)
        call save_name(uLeff2km_sum,idiag_uLeff2km)
        !call save_name(JJ_R_sum_diagnos,idiag_JJ_R)
        !call save_name(JJ_L_sum_diagnos,idiag_JJ_L)
        call save_name(JJ_R_sum,idiag_JJ_R)
        call save_name(JJ_L_sum,idiag_JJ_L)
        call save_name(JJ_sum,idiag_JJ)
        if (idiag_dgrant_up/=0) call sum_mn_name(dgrant*xmask_axion,idiag_dgrant_up,lplain=.true.)
        call save_name(fact,idiag_fact)
        call save_name(k0,idiag_k0)
        call save_name(dk,idiag_dk)
        if(lmode_activator) then
!
!  Diagnostic: count total active modes at output times
!
          n_active_TR_loc = count(abs(f(l1:l2,m,n,iaxi_TR)) >= 1e-50)
          if (lSchwinger_scalar) then
            n_active_uR_loc = count(abs(f(l1:l2,m,n,iaxi_uR)) >= 1e-50)
          else
            n_active_uR_loc = 0
          endif
          call mpiallreduce_sum(real(n_active_TR_loc), r_active_TR)
          call mpiallreduce_sum(real(n_active_uR_loc), r_active_uR)
          a_current = get_a_current()
          if (lroot) &
            write(*,'(a,f8.3,2(a,i5))') &
              'mode_activator: N=', log(a_current), &
              '  active TR/psi=', nint(r_active_TR), &
              '  active uR/uL=',  nint(r_active_uR)
        endif
      endif
!
      if (l2davgfirst) then
        call zsum_mn_name_xy(grand,idiag_grandxy)
        call zsum_mn_name_xy(grant,idiag_grantxy)
      endif
!
    endsubroutine calc_diagnostics_special
!***********************************************************************
    function get_mQ(Q)
!
!  29-jul-25/TP: carved from dspecial_dt_ode
!
      real, intent(IN) :: Q
      real :: get_mQ
!
!  Possibility of keeping mQ constant, i,e., we keep mQ=g*Q0/H
!
      if (lkeep_mQ_const) then
        get_mQ=g*Q0/H
      else
        get_mQ=g*Q/H
      endif
!
    endfunction get_mQ
!***********************************************************************
    subroutine calc_ode_dt(f_ode,Qddot,chiddot,phiddot,grant_sum,dgrant_sum,JJ_sum)
!
!  29-jul-25/TP: carved from dspecial_dt_ode
!
      use Mpicomm
      use Sub

      real, dimension(:), intent(IN) :: f_ode
      real, intent(OUT) :: Qddot,chiddot,phiddot
      real, intent(IN) :: grant_sum, dgrant_sum, JJ_sum
      real :: Q, Qdot, chi, chidot, phi, phidot
      real :: Uprime, mQ, xi, Vprime, beta
      !real :: U, Uprime, mQ, xi, V, Vprime
      real :: fact=1.
      real :: epsilon_sr,inflaton

      call keep_compiler_quiet(grant_sum)
!
!  Set the all variable
!
      Q=f_ode(iaxi_Q)
      Qdot=f_ode(iaxi_Qdot)
      chi=f_ode(iaxi_chi)
      chidot=f_ode(iaxi_chidot)
      if (iaxi_phi > 0) phi = f_ode(iaxi_phi)
      if (iaxi_phidot > 0) phidot = f_ode(iaxi_phidot)

      if (lhubble) then
        Hdot=-.5*phidot**2-.5*chidot**2-((Qdot+H*Q)**2+g**2*Q**4)
      endif

      mQ=get_mQ(Q)
!
!  Set other parameters
!
      Uprime=-mu**4/fdecay*sin(chi/fdecay)
      if (lconf_time) then
        if (lhubble_var) then
          epsilon_sr=0.8*(1+tanh(0.3*(log(-1/(H*t))-18)))*0.5
          a=-1./(H*t*(1-epsilon_sr))
          Hscript=a*H
          xi=lamf*chidot*(0.5/Hscript)
          Hdot=-epsilon_sr*H**2
        else
          a=-1./(H*t)
          Hscript=a*H
          xi=lamf*chidot*(-0.5*t)
        endif
      elseif (lhubble_var) then
        inflaton=inflaton_ini-sqrt(2./3.)*m_inflaton*t
        a=exp((inflaton_ini**2-inflaton**2)*0.25)
        H=0.41*m_inflaton*inflaton
        xi=lamf*chidot/(2.*H)
        Hdot=-(2/inflaton**2)*H**2
      else
        if (.not.lhubble) then
          a=exp(H*t)
        endif
        xi=lamf*chidot/(2.*H)
      endif
!
!  background
!
      if (lconf_time) then
        Qddot=g*lamf*a*chidot*Q**2-2.*Hscript*Qdot-(Hdot*a**2+2*Hscript**2)*Q-2.*g**2*a**2*Q**3
        chiddot=-3.*g*lamf*a*Q**2*(Qdot+Hscript*Q)-2.*Hscript*chidot-a**2*Uprime
      else
        Qddot=g*lamf*chidot*Q**2-3.*H*Qdot-(Hdot+2*H**2)*Q-2.*g**2*Q**3
        chiddot=-3.*g*lamf*Q**2*(Qdot+H*Q)-3.*H*chidot-Uprime
!
!  Possibility to evolve the Hubble parameter (in cosmic time)
!
        if (lhubble) then
        select case (V_choice)
!
!  sech = 1/cosh
!
          case ('alpha_attractors')
            beta=sqrt(2./(3.*alpha))
            select case (alpha_attractors_choice)
              case ('incorrect')
                Vprime=alpha*m_alpha*n_alpha*beta*tanh(beta*phi/2)*(1./cosh(beta*phi/2)**2)
              case ('corrected')
                beta=sqrt(2./(3.*alpha))
                Vprime=2*alpha*m_alpha*n_alpha*beta*tanh(beta*abs(phi)/2)/sinh(beta*phi/2)
              case ('corrected_noabs')
                Vprime=alpha*m_alpha*n_alpha*beta*tanh(beta*phi/2.) &
                                               *((tanh(beta*phi/2.))**2)**(-1.+n_alpha) &
                                               *(1./cosh(beta*phi/2)**2)
            endselect
          case ('quadratic') ; Vprime=m_phi**2*phi
          case default
            call fatal_error("calc_ode_dt", "no such V_choice: "//trim(V_choice))
        endselect
          phiddot=-3.*H*phidot-Vprime
        endif

      endif
!
!  Optionally, include backreaction
!
      if (lbackreact) then
!
!  compute factor to switch on bachreaction gradually:
!
        if (tback/=0.) then
          fact=cubic_step(real(t),tback,dtback)
        else
          fact=1.
        endif
!
!  apply factor to switch on backreaction gradually:
!  Schwinger again only for cosmic time.
!
        if (lconf_time) then
          Qddot  =Qddot  -sbackreact_Q  *fact*a**2 *grand_sum
          chiddot=chiddot-sbackreact_chi*fact*a**2*dgrant_sum
        else
!
!  At the moment, JJ_sum is not defined after the first 3 substeps
!  when Schwinger is not used, so need to avoid using it.
!
          !Qddot  =Qddot  -sbackreact_Q  *fact *grand_sum-sbackreact_JJ*JJ_sum
          if (lSchwinger_scalar) then
!print*,'AXEL2: Qddot, sbackreact_Q, fact, grand_sum, sbackreact_JJ, JJ_sum='
!print*,'AXEL2: Qddot=',Qddot
!print*,'AXEL2: sbackreact_Q=',sbackreact_Q
!print*,'AXEL2: fact=',fact
!print*,'AXEL2: grand_sum=',grand_sum
!print*,'AXEL2: sbackreact_JJ=',sbackreact_JJ
!print*,'AXEL2?: t=',t
!print*,'AXEL2?: JJ_sum=',JJ_sum
!print*,'AXEL3: Qddot, sbackreact_Q, fact, grand_sum, sbackreact_JJ, JJ_sum='
            Qddot  =Qddot  -sbackreact_Q  *fact *grand_sum-sbackreact_JJ*JJ_sum
          else
            Qddot  =Qddot  -sbackreact_Q  *fact *grand_sum
          endif
          chiddot=chiddot-sbackreact_chi*fact*dgrant_sum
        endif
      endif

    endsubroutine calc_ode_dt
!***********************************************************************
    subroutine dspecial_dt_ode
!
!  Calculate right hand side(s) of one or more extra coupled ODEs.
!  Due to the multi-step Runge Kutta timestepping used one MUST always
!  add to the present contents of the df_ode array.  NEVER reset it to zero.
!
!   2-dec-2022/axel: coded
!   1-sep-2023/axel: implemented lwith_eps with conformal time.
!
      real :: Qddot, chiddot, phiddot
!
!  identify module and boundary conditions
!
      if (lgpu) then
        call read_sums_from_GPU
      endif
      if (headtt.or.ldebug) print*,'dspecial_dt: SOLVE dSPECIAL_dt'
!
!  Set the all variable
!
      call get_Hubble
      call calc_ode_dt(f_ode,Qddot,chiddot,phiddot,grand_sum,dgrant_sum,JJ_sum)
!
!  Choice whether or not we want to update the background
!
      if (lupdate_background) then
        df_ode(iaxi_Q)     =df_ode(iaxi_Q     )+f_ode(iaxi_Qdot)
        df_ode(iaxi_chi)   =df_ode(iaxi_chi   )+f_ode(iaxi_chidot)
        df_ode(iaxi_Qdot)  =df_ode(iaxi_Qdot  )+Qddot
        df_ode(iaxi_chidot)=df_ode(iaxi_chidot)+chiddot
!
!  Possibility to evolve the Hubble parameter (in cosmic time)
!
        if (lhubble) then
          df_ode(iaxi_lna)=df_ode(iaxi_lna)+H
          df_ode(iaxi_phi)=df_ode(iaxi_phi)+f_ode(iaxi_phidot)
          df_ode(iaxi_phidot)=df_ode(iaxi_phidot)+phiddot
        endif
      endif
!
!  diagnostics
!
      if (ldiagnos .and. .not. lgpu) call calc_ode_diagnostics_special(f_ode)
!
    endsubroutine dspecial_dt_ode
!***********************************************************************
    subroutine calc_ode_diagnostics_special(f_ode)
!
!  29-jul-25/TP: carved from dspecial_dt_ode
!
      use Diagnostics

      real, dimension(n_odevars) :: f_ode
      real :: Qddot,chiddot,phiddot
!
!  Call calc_ode_dt for dianostics at each step, but this happens even if there is no diagnostics.
!
      call calc_ode_dt(f_ode,Qddot,chiddot,phiddot,grand_sum_diagnos,dgrant_sum_diagnos,JJ_sum_diagnos)

      call save_name(f_ode(iaxi_Q)      ,idiag_Q)
      call save_name(f_ode(iaxi_Qdot)   ,idiag_Qdot)
      call save_name(Qddot   ,idiag_Qddot)
      call save_name(f_ode(iaxi_chi)     ,idiag_chi)
      call save_name(f_ode(iaxi_chidot)  ,idiag_chidot)
      call save_name(chiddot ,idiag_chiddot)
      if (lhubble) then
        call save_name(a     ,idiag_a)
        call save_name(f_ode(iaxi_phi)   ,idiag_phi)
        call save_name(f_ode(iaxi_phidot),idiag_phidot)
        call save_name(H     ,idiag_H)
      endif

    endsubroutine calc_ode_diagnostics_special 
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
      !call keep_compiler_quiet(f)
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
      print*,'ram_persist',id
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
!  13-may-18/axel: added remove_mean_value for hij and gij
!
      real, contiguous, dimension(:,:,:,:) :: f
      call keep_compiler_quiet(f)
!
    endsubroutine special_before_boundary
!***********************************************************************
    subroutine move_f_array(f,nswitch)
!
!  29-jul-25/TP: carved from special_after_boundary
!
      real, dimension (mx,my,mz,mfarray), intent(inout) :: f
      integer, intent(IN) :: nswitch
      real, dimension (mx,my,mz,mfarray) :: tmp
      real, dimension (nx) :: tmp_psi , tmp_psidot , tmp_TR, tmp_TRdot
      real, dimension (nx) :: tmp_psiL, tmp_psiLdot, tmp_TL, tmp_TLdot
      real, dimension (nx) :: tmp_impsi, tmp_impsidot, tmp_imTR, tmp_imTRdot
      real, dimension (nx) :: tmp_impsiL, tmp_impsiLdot, tmp_imTL, tmp_imTLdot
!
!  move f array. Compute new initial point for the last entry.
!
            tmp(l1:l2,:,:,iaxi_psi:iaxi_TRdot)=f(l1+nswitch:l2+nswitch,:,:,iaxi_psi:iaxi_TRdot)
            f(l1:l2,:,:,iaxi_psi:iaxi_TRdot)=tmp(l1:l2,:,:,iaxi_psi:iaxi_TRdot)
!
            if (lim_psi_TR) then
              tmp(l1:l2,:,:,iaxi_impsi:iaxi_imTRdot)=f(l1+nswitch:l2+nswitch,:,:,iaxi_impsi:iaxi_imTRdot)
              f(l1:l2,:,:,iaxi_impsi:iaxi_imTRdot)=tmp(l1:l2,:,:,iaxi_impsi:iaxi_imTRdot)
            endif
!
!  move f array. Compute new initial point for the last entry.
!  Compute still for the full array (but only on the last processor),
!  but only use the last point below. (TR is therefore no longer ok after this.)
!
            if (llast_proc_x) then
              tmp_psi   =(1./sqrt(2.*k))*cos(-k*t)
              tmp_psidot= (k/sqrt(2.*k))*sin(-k*t)
              tmp_TR    =(1./sqrt(2.*k))*cos(-k*t)
              tmp_TRdot = (k/sqrt(2.*k))*sin(-k*t)
              n=n1
              m=m1
              f(l2,m,n,iaxi_psi)   =tmp_psi(nx)
              f(l2,m,n,iaxi_psidot)=tmp_psidot(nx)
              f(l2,m,n,iaxi_TR)    =tmp_TR(nx)
              f(l2,m,n,iaxi_TRdot) =tmp_TRdot(nx)
              if (lim_psi_TR) then
                tmp_impsi=(1./sqrt(2.*k))*sin(-k*t)
                tmp_impsidot=(-k/sqrt(2.*k))*cos(-k*t)
                tmp_imTR=(1./sqrt(2.*k))*sin(-k*t)
                tmp_imTRdot=(-k/sqrt(2.*k))*cos(-k*t)
                f(l2,m,n,iaxi_impsi)   =tmp_impsi(nx)
                f(l2,m,n,iaxi_impsidot)=tmp_impsidot(nx)
                f(l2,m,n,iaxi_imTR)    =tmp_imTR(nx)
                f(l2,m,n,iaxi_imTRdot) =tmp_imTRdot(nx)
              endif
!
!  Same for left-handed modes
!
              if (lleft_psiL_TL) then
                tmp_psiL   =(1./sqrt(2.*k))*cos(-k*t)
                tmp_psiLdot= (k/sqrt(2.*k))*sin(-k*t)
                tmp_TL    =(1./sqrt(2.*k))*cos(-k*t)
                tmp_TLdot = (k/sqrt(2.*k))*sin(-k*t)
                n=n1
                m=m1
                f(l2,m,n,iaxi_psiL)   =tmp_psiL(nx)
                f(l2,m,n,iaxi_psiLdot)=tmp_psiLdot(nx)
                f(l2,m,n,iaxi_TL)    =tmp_TL(nx)
                f(l2,m,n,iaxi_TLdot) =tmp_TLdot(nx)
                tmp_impsiL=(1./sqrt(2.*k))*sin(-k*t)
                tmp_impsiLdot=(-k/sqrt(2.*k))*cos(-k*t)
                tmp_imTL=(1./sqrt(2.*k))*sin(-k*t)
                tmp_imTLdot=(-k/sqrt(2.*k))*cos(-k*t)
                f(l2,m,n,iaxi_impsiL)   =tmp_impsiL(nx)
                f(l2,m,n,iaxi_impsiLdot)=tmp_impsiLdot(nx)
                f(l2,m,n,iaxi_imTL)    =tmp_imTL(nx)
                f(l2,m,n,iaxi_imTLdot) =tmp_imTLdot(nx)
              endif
            endif
    endsubroutine move_f_array
!***********************************************************************
    subroutine write_backreact(grand,dgrant,nswitch)
!
!  29-jul-25/TP: carved from special_after_boundary
!
      real, dimension(nx), intent(IN) :: grand, dgrant
      integer, intent(IN) :: nswitch
      if (lwrite_backreact) then
        if ((llnk_spacing_adjustable.or.llnk_spacing) .and. lfirst) then
          if (nswitch>0 .or. (lalways_backreact_output .and. lout)) then
            open (1, file=trim(directory_snap)//'/backreact.dat', form='formatted', position='append')
!print*,'AXEL1: '
!print*,'AXEL1: t=',t
!print*,'AXEL1: lnk(1)=',lnk(1)
!print*,'AXEL1: grand(1), dgrant(1)=',grand(1), dgrant(1)
!print*,'AXEL1: a=',a
!print*,'AXEL1: lnk(1), grand(1), dgrant(1), a=',lnk(1), grand(1), dgrant(1), a
!print*,'AXEL1: H=',H
            write(1,*) t, lnk, grand, dgrant, a, H
            close(1)
            if (lSchwinger_scalar) then
              open (1, file=trim(directory_snap)//'/schwinger.dat', form='formatted', position='append')
              write(1,*) t, lnk, JJ_R, JJ_L, a, H
              close(1)
            endif
          endif
        elseif (lfirst) then
          if (nswitch>0) then
            open (1, file=trim(directory_snap)//'/backreact.dat', form='formatted', position='append')
            write(1,*) t, k, grand, dgrant
            close(1)
          endif
        endif
      endif

    endsubroutine write_backreact
!***********************************************************************
    function get_a() result(a)
!
!  29-jul-25/TP: carved from special_after_boundary
!
      real :: a
      real :: epsilon_sr,inflaton
      if (lconf_time) then
        if (lhubble_var) then
          epsilon_sr=0.8*(1+tanh(0.3*(log(-1/(H*t))-18)))*0.5
          a=-1./(H*t*(1-epsilon_sr))
        else
          a=-1./(H*t)
        endif
      elseif (lhubble_var) then
        inflaton=inflaton_ini-sqrt(2./3.)*m_inflaton*t
        a=exp((inflaton_ini**2-inflaton**2)*0.25)
      else
        if (lhubble) then
          a = exp(f_ode(iaxi_lna))
        else
          a = exp(H*t)
        endif
      endif

    endfunction get_a
!***********************************************************************
    subroutine calc_integrand(f,TRpsim,TRpsikm,TRpsidotm,TRdotpsim, &
                              TRdoteff2km,TRdoteff2m,TReff2km,TReff2m, &
                              TLdoteff2km,TLdoteff2m,TLeff2km,TLeff2m, &
                              uReff2km,uReff2m, &
                              uLeff2km,uLeff2m)
!
!  29-jul-25/TP: carved from special_after_boundary
!
      real, dimension (mx,my,mz,mfarray), intent(IN) :: f
      real, dimension(nx) ,intent(OUT)  :: TRpsim, TRpsikm, TRpsidotm, TRdotpsim
      real, dimension(nx) ,intent(OUT)  :: TRdoteff2km, TRdoteff2m, TReff2km, TReff2m
      real, dimension(nx) ,intent(OUT)  :: TLdoteff2km, TLdoteff2m, TLeff2km, TLeff2m

      real, dimension (nx) :: TR, TRdot, imTR, imTRdot, TReff2, TRdoteff2
      real, dimension (nx) :: TL, TLdot, imTL, imTLdot, TLeff2, TLdoteff2
      real, dimension (nx) :: uR, imuR, uReff2, uReff2m, uReff2km
      real, dimension (nx) :: uL, imuL, uLeff2, uLeff2m, uLeff2km
      real, dimension (nx) :: psi, psidot, impsi , impsidot
      real, dimension (nx) :: TRpsi , TRpsidot , TRdotpsi
      real, dimension (nx) :: TRdot_abs2, TLdot_abs2, TReff2k2m, TLeff2k2m
      real :: xi,chidot,mQ,Qdot
      real :: a
!
!  Now set TR, TRdot, and imaginary parts, after they have been updated.
!
      if (lgpu .and. .not. lhubble) H = H_init
      a = get_a()
      chidot=f_ode(iaxi_chidot)
      Qdot  =f_ode(iaxi_Qdot)
      if (lconf_time) then
        if (lhubble_var) then
          xi=lamf*chidot*(0.5/(a*H))
        else
          xi=lamf*chidot*(-0.5*t)
        endif
      else
        xi=lamf*chidot/(2.*H)
      endif

      mQ = get_mQ(f_ode(iaxi_Q))

      psi   =f(l1:l2,m,n,iaxi_psi)
      psidot=f(l1:l2,m,n,iaxi_psidot)
      TR   =f(l1:l2,m,n,iaxi_TR)
      TRdot=f(l1:l2,m,n,iaxi_TRdot)
      if (lim_psi_TR) then
        impsi   =f(l1:l2,m,n,iaxi_impsi)
        impsidot=f(l1:l2,m,n,iaxi_impsidot)
        imTR   =f(l1:l2,m,n,iaxi_imTR)
        imTRdot=f(l1:l2,m,n,iaxi_imTRdot)
      endif
!
!  Here, "eff" refers to either just the real part squared, or the modulus
!
      TReff2=TR**2
      TRdoteff2=TR*TRdot
      TRpsi=TR*psi
      TRpsidot=TR*psidot
      TRdotpsi=TRdot*psi
      TRdot_abs2=TRdot**2
      if (lim_psi_TR) then
        !TReff2=TR**2+imTR**2
        !TRdoteff2=TR*TRdot+imTR*imTRdot
        TReff2=TReff2+imTR**2
        TRdoteff2=TRdoteff2+imTR*imTRdot
        TRpsi=TRpsi+imTR*impsi
        TRpsidot=TRpsidot+imTR*impsidot
        TRdotpsi=TRdotpsi+imTRdot*impsi
        TRdot_abs2=TRdot_abs2+imTRdot**2
      endif
!
!  Schwinger
!
      if (lSchwinger_scalar) then
        uR  =f(l1:l2,m,n,iaxi_uR)
        imuR=f(l1:l2,m,n,iaxi_imuR)
        uL  =f(l1:l2,m,n,iaxi_uL)
        imuL=f(l1:l2,m,n,iaxi_imuL)
      endif
!
!  Apply horizon factor
!
      if (horizon_factor==0.) then
        if (headt.and.lfirst) print*,'horizon_factor=',horizon_factor
        where (TReff2<1./(2.*a*H))
          TReff2=0.
          TRdoteff2=0.
!         TReff=(1./sqrt(2.*k))*cos(-k*t)
!         TRdoteff=(k/sqrt(2.*k))*sin(-k*t)
          TRpsi=0.
          TRpsidot=0.
          TRdotpsi=0.
          TRdot_abs2=0.
        endwhere
      elseif (horizon_factor>0.) then
        where (k>(a*H*horizon_factor))
          TReff2=0.
          TRdoteff2=0.
          TRpsi=0.
          TRpsidot=0.
          TRdotpsi=0.
          TRdot_abs2=0.
        endwhere
      endif
!
!  Same for left-handed modes
!
      if (lleft_psiL_TL) then
        TL   =f(l1:l2,m,n,iaxi_TL)
        TLdot=f(l1:l2,m,n,iaxi_TLdot)
        imTL   =f(l1:l2,m,n,iaxi_imTL)
        imTLdot=f(l1:l2,m,n,iaxi_imTLdot)
        TLeff2=TL**2
        TLdoteff2=TL*TLdot
        TLeff2=TLeff2+imTL**2
        TLdoteff2=TLdoteff2+imTL*imTLdot
        TLdot_abs2=TLdot**2+imTLdot**2
        if (horizon_factor==0.) then
          if (headt.and.lfirst) print*,'horizon_factor=',horizon_factor
          where (TLeff2<1./(2.*a*H))
            TLeff2=0.
            TLdoteff2=0.
            TLdot_abs2=0.
          endwhere
        elseif (horizon_factor>0.) then
          where (k>(a*H*horizon_factor))
            TLeff2=0.
            TLdoteff2=0.
            TLdot_abs2=0.
          endwhere
        endif
      endif
!
!  Calculation of grand and grant is different for logarithmic and
!  uniform spacings. Currently, "left" is only implemented for llnk_spacing_adjustable.
!
      if (llnk_spacing_adjustable .or. llnk_spacing) then
        TRpsim=(4.*pi*k**3*dlnk)*TRpsi
        TRpsikm=(4.*pi*k**3*dlnk)*TRpsi*(k/a)
        TRpsidotm=(4.*pi*k**3*dlnk)*TRpsidot
        TRdotpsim=(4.*pi*k**3*dlnk)*TRdotpsi
        TRdoteff2km=(4.*pi*k**3*dlnk)*TRdoteff2*(k/a)
        TRdoteff2m=(4.*pi*k**3*dlnk)*TRdoteff2
        TReff2k2m=(4.*pi*k**3*dlnk)*TReff2*(k/a)**2
        TReff2km=(4.*pi*k**3*dlnk)*TReff2*(k/a)
        TReff2m=(4.*pi*k**3*dlnk)*TReff2
        grand=(4.*pi*k**3*dlnk)*(xi*H-k/a)*TReff2*(+   g/(3.*a**2))/twopi**3
        grant=(4.*pi*k**3*dlnk)*(mQ*H-k/a)*TReff2*(-lamf/(2.*a**2))/twopi**3
        rhoT=(4.*pi*k**3*dlnk)*(TRdot_abs2+((k/a)**2-2.*mQ*H*k/a)*TReff2)/(2.*a**2)
        if (lleft_psiL_TL) then
          TLdoteff2km=(4.*pi*k**3*dlnk)*TLdoteff2*(k/a)
          TLdoteff2m=(4.*pi*k**3*dlnk)*TLdoteff2
          TLeff2k2m=(4.*pi*k**3*dlnk)*TLeff2*(k/a)**2
          TLeff2km=(4.*pi*k**3*dlnk)*TLeff2*(k/a)
          TLeff2m=(4.*pi*k**3*dlnk)*TLeff2
          !grand=grand+(4.*pi*k**3*dlnk)*(xi*H-k/a)*TLeff2*(+   g/(3.*a**2))/twopi**3
!AB: here, for TL, we use the opposite sign in front of the k/a terms.
          grand=grand+(4.*pi*k**3*dlnk)*(xi*H+k/a)*TLeff2*(+   g/(3.*a**2))/twopi**3
          grant=grant+(4.*pi*k**3*dlnk)*(mQ*H+k/a)*TLeff2*(-lamf/(2.*a**2))/twopi**3
          rhoT=rhoT+(4.*pi*k**3*dlnk)*(TLdot_abs2+((k/a)**2+2.*mQ*H*k/a)*TLeff2)/(2.*a**2)
        endif
!
!  Schwinger, currently only for cosmic time.
!
        if (lSchwinger_scalar) then
          uReff2=uR**2+imuR**2
          uLeff2=uL**2+imuL**2
!
!  Apply horizon factor
!
          if (horizon_factor==0.) then
            if (headt.and.lfirst) print*,'horizon_factor=',horizon_factor
!OLD-2026-10-28 where (uReff2<1./(2.*a*H))
            where (uReff2<1./((twopi**3)*2.*a*H))
              uReff2=0.
            endwhere
          elseif (horizon_factor>0.) then
            where (k>(a*H*horizon_factor))
              uReff2=0.
            endwhere
          endif
!
!  same for left
!
          if (horizon_factor==0.) then
            if (headt.and.lfirst) print*,'horizon_factor=',horizon_factor
!OLD-2026-10-28 where (uLeff2<1./(2.*a*H))
            where (uLeff2<1./((twopi**3)*2.*a*H))
              uLeff2=0.
            endwhere
          elseif (horizon_factor>0.) then
            where (k>(a*H*horizon_factor))
              uLeff2=0.
            endwhere
          endif
!
!  Secondary terms:
!
          uReff2km=(4.*pi*k**3*dlnk)*uReff2*(k/a)
          uReff2m=(4.*pi*k**3*dlnk)*uReff2
          uLeff2km=(4.*pi*k**3*dlnk)*uLeff2*(k/a)
          uLeff2m=(4.*pi*k**3*dlnk)*uLeff2
!
!  Actual integral:
!
          JJ_R=(4.*pi*k**3*dlnk)*(.5*sgn_g*mQ*H-onethird*k/a)*uReff2*sgn_g*g/a**2
          JJ_L=(4.*pi*k**3*dlnk)*(.5*sgn_g*mQ*H+onethird*k/a)*uLeff2*sgn_g*g/a**2
        endif
!
        if (lconf_time) then
          dgrant=(4.*pi*k**3*dlnk)*(-lamf/(2.*a**3))*( &
          (a*mQ*H**2+g*Qdot)*TReff2+(mQ*H-k/a)*2*TRdoteff2 &
          )/twopi**3
          if (lleft_psiL_TL) then
            dgrant=dgrant+(4.*pi*k**3*dlnk)*(-lamf/(2.*a**3))*( &
            !(a*mQ*H**2+g*Qdot)*TLeff2+(mQ*H-k/a)*2*TLdoteff2 &
            (a*mQ*H**2+g*Qdot)*TLeff2+(mQ*H+k/a)*2*TLdoteff2 &
            )/twopi**3
          endif
        else
          dgrant=(4.*pi*k**3*dlnk)*(-lamf/(2.*a**3))*( &
          (a*mQ*H**2+a*g*Qdot)*TReff2+(a*mQ*H-k)*2*TRdoteff2 &
          )/twopi**3
!  corrected -k sign: TL needs +k (parity k -> -k), as in grand, grant and conformal-time dgrant
          if (lleft_psiL_TL) then
            dgrant=dgrant+(4.*pi*k**3*dlnk)*(-lamf/(2.*a**3))*( &
            !(a*mQ*H**2+a*g*Qdot)*TLeff2+(a*mQ*H-k)*2*TLdoteff2 &
            (a*mQ*H**2+a*g*Qdot)*TLeff2+(a*mQ*H+k)*2*TLdoteff2 &
            )/twopi**3
          endif
        endif
      else
        TRpsidotm=(4.*pi*k**2*dk)*TRpsidot
        TRdotpsim=(4.*pi*k**2*dk)*TRdotpsi
        TRdoteff2km=(4.*pi*k**2*dk)*TRdoteff2*(k/a)
        TRdoteff2m=(4.*pi*k**2*dk)*TRdoteff2
        TReff2km=(4.*pi*k**2*dk)*TReff2*(k/a)
        TReff2m=(4.*pi*k**2*dk)*TReff2
        grand=(4.*pi*k**2*dk)*(xi*H-k/a)*TReff2*(+   g/(3.*a**2))/twopi**3
        grant=(4.*pi*k**2*dk)*(mQ*H-k/a)*TReff2*(-lamf/(2.*a**2))/twopi**3
        if (lconf_time) then
          dgrant=(4.*pi*k**2*dk)*(-lamf/(2.*a**3))*( &
          (a*mQ*H**2+g*Qdot)*TReff2+(mQ*H-k/a)*2*TRdoteff2 &
          )/twopi**3
        else 
          dgrant=(4.*pi*k**2*dk)*(-lamf/(2.*a**3))*( &
          (a*mQ*H**2+a*g*Qdot)*TReff2+(a*mQ*H-k)*2*TRdoteff2 &
          )/twopi**3
        endif
      endif

    endsubroutine calc_integrand
!***********************************************************************
    subroutine special_after_boundary(f)
!
!  Possibility to modify the f array after the boundaries are
!  communicated.
!
!  07-aug-17/axel: coded

      use Mpicomm, only: mpiallreduce_sum, mpibcast

!
      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension(nx) :: TRpsim, TRpsikm, TRpsidotm, TRdotpsim
      real, dimension(nx) :: TRdoteff2km, TRdoteff2m, TReff2km, TReff2m
      real, dimension(nx) :: TLdoteff2km, TLdoteff2m, TLeff2km, TLeff2m
      real, dimension(nx) :: uReff2km, uReff2m
      real, dimension(nx) :: uLeff2km, uLeff2m
      real :: Q, Qdot, chi, chidot, phi, phidot
      real :: U, V, beta
      real :: lnH, lna, a, lnkmin, lnkmax
      integer :: ik, nswitch
      real :: inflaton
!
!  make ODE variables available (should exist on all processors)
!
      Q=f_ode(iaxi_Q)
      Qdot=f_ode(iaxi_Qdot)
      chi=f_ode(iaxi_chi)
      chidot=f_ode(iaxi_chidot)
!
!  Possibility to evolve the Hubble parameter (in cosmic time)
!
      if (lhubble) then
        phi=f_ode(iaxi_phi)
        phidot=f_ode(iaxi_phidot)
        U=mu**4*(1.+cos(chi/fdecay))
        select case (V_choice)
          case ('alpha_attractors')
            beta=sqrt(2./(3.*alpha))
            V=alpha*m_alpha*(tanh(beta*phi/2)**2)**n_alpha
          case ('quadratic') ; V=.5*(m_phi*phi)**2
          case default
            call fatal_error("special_after_boundary: No such V_choice: ", trim(V_choice))
        endselect
    !   H=sqrt(onethird*(.5*phidot**2+V+.5*chidot**2+U+1.5*(Qdot+H*Q)**2+1.5*g**2*Q**4))

        H=((-Q*Qdot)-sqrt((-Q*Qdot)**2+4.*(1.-.5*Q**2)*(.5*g**2*Q**4+onethird*(U+V) &
          +.5*Qdot**2+onesixth*(phidot**2+chidot**2))))/(-2.+Q**2)
        Hdot=-.5*phidot**2-.5*chidot**2-((Qdot+H*Q)**2+g**2*Q**4)
      endif
!
!  For conformal time, there is a 1/a factor in Qdot/a+H
!
      if (.not. lconf_time .and. lhubble_var) then
        inflaton=inflaton_ini-sqrt(2./3.)*m_inflaton*t
        H=0.41*m_inflaton*inflaton
      endif

      a = get_a()
!
!  decide about revising the k array
!  a=exp(N), N=H*t (=lna).
!  Ignore the "nswitch must not exceed 1" error message when lalways_backreact_output=T.
!
      if (llnk_spacing_adjustable .and. lfirst) then
        lna=log(a)
        lnH=log(H)
        lnkmin=nmin0+lnH+lna
        lnkmax=nmax0+lnH+lna
        if (lnkmin >= (lnkmin0+dlnk)) then
          nswitch=int((lnkmin-lnkmin0)/dlnk)
          if (ip<10) print*,'nswitch: ',a, lnkmin0, nswitch
          if (nswitch==0) call fatal_error('special_after_boundary','nswitch must not be zero')
          if (.not. lalways_backreact_output) then
            if (nswitch>1) call fatal_error('special_after_boundary','(i) nswitch must not exceed 1')
          endif
!
!  calculate new k array (because nswitch=1)
!
          if (ldo_adjust_krange) then
            do ik=1,nx
              lnk(ik)=lnkmin0+dlnk*(ik-1+ipx*nx+nswitch)
              k(ik)=exp(lnk(ik))
            enddo
            kindex_array=nint((lnk-lnkmin0)/dlnk)

            call move_f_array(f,nswitch)
          endif
!
!  output
!
          if (lwrite_krange) then
            open (1, file=trim(directory_snap)//'/krange.dat', form='formatted', position='append')
            write(1,*) t, lnk, f(l1:l2,m1,n1,iaxi_psi), f(l1:l2,m1,n1,iaxi_impsi), &
                               f(l1:l2,m1,n1,iaxi_TR), f(l1:l2,m1,n1,iaxi_imTR)
            close(1)
            open (1, file=trim(directory_snap)//'/krange_deriv.dat', form='formatted', position='append')
            write(1,*) t, lnk, f(l1:l2,m1,n1,iaxi_psidot), f(l1:l2,m1,n1,iaxi_impsidot), &
                               f(l1:l2,m1,n1,iaxi_TRdot), f(l1:l2,m1,n1,iaxi_imTRdot)
            close(1)
!
!  output for left-handed modes
!
            if (lleft_psiL_TL) then
              open (1, file=trim(directory_snap)//'/krange_left.dat', form='formatted', position='append')
              write(1,*) t, lnk, f(l1:l2,m1,n1,iaxi_psiL), f(l1:l2,m1,n1,iaxi_impsiL), &
                                 f(l1:l2,m1,n1,iaxi_TL),   f(l1:l2,m1,n1,iaxi_imTL)
              close(1)
              open (1, file=trim(directory_snap)//'/krange_deriv_left.dat', form='formatted', position='append')
              write(1,*) t, lnk, f(l1:l2,m1,n1,iaxi_psiLdot), f(l1:l2,m1,n1,iaxi_impsiLdot), &
                                 f(l1:l2,m1,n1,iaxi_TLdot),   f(l1:l2,m1,n1,iaxi_imTLdot)
              close(1)
            endif
          endif
!
!  reset lnkmin0
!
          lnkmin0=lnkmin0+dlnk
        else
          nswitch=0
        endif
!
!  for llnk_spacing=T, we still want output at the same times as in
!  the adjustable case, so then nswitch means just "output", but no switch
!  Ignore the "nswitch must not exceed 1" error message when lalways_backreact_output=T.
!
      elseif (lfirst) then
        lna=log(a)
        lnH=log(H)
        lnkmin=nmin0+lnH+lna
        if (lnkmin >= (lnkmin0_dummy+dlnk)) then
          nswitch=int((lnkmin-lnkmin0_dummy)/dlnk)
          if (nswitch==0) call fatal_error('special_after_boundary','nswitch must not be zero')
          if (.not. lalways_backreact_output) then
            if (nswitch>1) call fatal_error('special_after_boundary','(ii) nswitch must not exceed 1')
          endif
          open (1, file=trim(directory_snap)//'/krange.dat', form='formatted', position='append')
          write(1,*) t, lnk, f(l1:l2,m1,n1,iaxi_psi)
          close(1)
!
!  reset lnkmin0_dummy (but now it is a dummy)
!
          lnkmin0_dummy=lnkmin0_dummy+dlnk
        else
          nswitch=0
        endif
      endif
!
!  integrand (for diagnostics)
!
      n=n1
      m=m1
      call calc_integrand(f,TRpsim,TRpsikm,TRpsidotm,TRdotpsim, &
                            TRdoteff2km,TRdoteff2m,TReff2km,TReff2m, &
                            TLdoteff2km,TLdoteff2m,TLeff2km,TLeff2m, &
                            uReff2km,uReff2m, &
                            uLeff2km,uLeff2m)
!
!  output of integrand
!
      call write_backreact(grand,dgrant,nswitch)
!
!  Compute the sum over all processors.
!  But result is only needed on root processor.
!
      call mpiallreduce_sum(sum(grand),grand_sum,1)
      call mpiallreduce_sum(sum(grant),grant_sum,1)
      call mpiallreduce_sum(sum(dgrant),dgrant_sum,1)
      call mpiallreduce_sum(sum(rhoT),rhoT_sum,1)
      if (lSchwinger_scalar) then
        call mpiallreduce_sum(sum(uReff2km),uReff2km_sum,1)
        call mpiallreduce_sum(sum(uReff2m),uReff2m_sum,1)
        call mpiallreduce_sum(sum(uLeff2km),uLeff2km_sum,1)
        call mpiallreduce_sum(sum(uLeff2m),uLeff2m_sum,1)
        call mpiallreduce_sum(sum(JJ_R),JJ_R_sum,1)
        call mpiallreduce_sum(sum(JJ_L),JJ_L_sum,1)
        JJ_sum=JJ_R_sum+JJ_L_sum
      else
        JJ_R_sum=0.
        JJ_L_sum=0.
        JJ_sum=0.
      endif
      if (.not. lmultithread) then
        grand_sum_diagnos  = grand_sum
        dgrant_sum_diagnos = dgrant_sum
        rhoT_sum_diagnos = rhoT_sum
      endif
!
!  These 8 lines are only needed for diagnostics and could be escaped.
!
      call mpiallreduce_sum(sum(TRpsim),TRpsim_sum,1)
      call mpiallreduce_sum(sum(TRpsikm),TRpsikm_sum,1)
      call mpiallreduce_sum(sum(TRpsidotm),TRpsidotm_sum,1)
      call mpiallreduce_sum(sum(TRdotpsim),TRdotpsim_sum,1)
!
      call mpiallreduce_sum(sum(TRdoteff2km),TRdoteff2km_sum,1)
      call mpiallreduce_sum(sum(TRdoteff2m),TRdoteff2m_sum,1)
      call mpiallreduce_sum(sum(TReff2km),TReff2km_sum,1)
      call mpiallreduce_sum(sum(TReff2m),TReff2m_sum,1)
!
!  Same for left-handed modes
!
      call mpiallreduce_sum(sum(TLdoteff2km),TLdoteff2km_sum,1)
      call mpiallreduce_sum(sum(TLdoteff2m),TLdoteff2m_sum,1)
      call mpiallreduce_sum(sum(TLeff2km),TLeff2km_sum,1)
      call mpiallreduce_sum(sum(TLeff2m),TLeff2m_sum,1)
!
    endsubroutine special_after_boundary
!***********************************************************************
    subroutine rprint_special(lreset,lwrite)
!
!  reads and registers print parameters relevant to special
!
!  19-feb-2019/axel: coded
!
      use Diagnostics
      use FArrayManager, only: farray_index_append
      use Sub
!
!   SAMPLE IMPLEMENTATION
!
      logical :: lreset
      logical, optional :: lwrite
      integer :: iname, inamexy
      logical :: lwr
!
      lwr = .false.
      if (present(lwrite)) lwr=lwrite
!
!  reset everything in case of reset
!  (this needs to be consistent with what is defined above!)
!
      if (lreset) then
        idiag_Q=0; idiag_Qdot=0; idiag_Qddot=0; idiag_chi=0; idiag_chidot=0; idiag_chiddot=0
        idiag_psi=0; idiag_psiL=0; idiag_psidot=0; idiag_psiddot=0
        idiag_TR=0; idiag_TL=0; idiag_uR=0; idiag_uL=0; idiag_TRdot=0; idiag_TRddot=0; idiag_psi_anal=0; idiag_TR_anal=0
        idiag_TReff2m=0; idiag_TReff2km=0; idiag_TRdoteff2m=0; idiag_TRdoteff2km=0
        idiag_TRpsim=0; idiag_TRpsikm=0; idiag_TRpsidotm=0; idiag_TRdotpsim=0
        idiag_TLeff2m=0; idiag_TLeff2km=0; idiag_TLdoteff2m=0; idiag_TLdoteff2km=0
        idiag_grand2=0; idiag_dgrant=0; idiag_rhoT=0; idiag_dgrant_up=0; idiag_fact=0
        idiag_grandxy=0; idiag_grantxy=0; idiag_k0=0; idiag_dk=0
        idiag_JJ_R=0; idiag_JJ_L=0; idiag_JJ=0
        idiag_uReff2m=0; idiag_uReff2km=0
        idiag_uLeff2m=0; idiag_uLeff2km=0
        if (lhubble) then
          idiag_a=0; idiag_phi=0; idiag_phidot=0; idiag_H=0
        endif
      endif
!
      do iname=1,nname
        call parse_name(iname,cname(iname),cform(iname),'Q' ,idiag_Q)
        call parse_name(iname,cname(iname),cform(iname),'Qdot' ,idiag_Qdot)
        call parse_name(iname,cname(iname),cform(iname),'Qddot' ,idiag_Qddot)
        call parse_name(iname,cname(iname),cform(iname),'chi' ,idiag_chi)
        call parse_name(iname,cname(iname),cform(iname),'chidot' ,idiag_chidot)
        call parse_name(iname,cname(iname),cform(iname),'chiddot' ,idiag_chiddot)
        call parse_name(iname,cname(iname),cform(iname),'psi' ,idiag_psi)
        call parse_name(iname,cname(iname),cform(iname),'psiL',idiag_psiL)
        call parse_name(iname,cname(iname),cform(iname),'psidot' ,idiag_psidot)
        call parse_name(iname,cname(iname),cform(iname),'psiddot' ,idiag_psiddot)
        call parse_name(iname,cname(iname),cform(iname),'TR' ,idiag_TR)
        call parse_name(iname,cname(iname),cform(iname),'TL' ,idiag_TL)
        call parse_name(iname,cname(iname),cform(iname),'uR' ,idiag_uR)
        call parse_name(iname,cname(iname),cform(iname),'uL' ,idiag_uL)
        call parse_name(iname,cname(iname),cform(iname),'TRdot' ,idiag_TRdot)
        call parse_name(iname,cname(iname),cform(iname),'TRddot' ,idiag_TRddot)
        call parse_name(iname,cname(iname),cform(iname),'imTR' ,idiag_imTR)
        call parse_name(iname,cname(iname),cform(iname),'psi_anal' ,idiag_psi_anal)
        call parse_name(iname,cname(iname),cform(iname),'TR_anal' ,idiag_TR_anal)
        call parse_name(iname,cname(iname),cform(iname),'TReff2m' ,idiag_TReff2m)
        call parse_name(iname,cname(iname),cform(iname),'TReff2km' ,idiag_TReff2km)
        call parse_name(iname,cname(iname),cform(iname),'TRdoteff2m' ,idiag_TRdoteff2m)
        call parse_name(iname,cname(iname),cform(iname),'TRdoteff2km' ,idiag_TRdoteff2km)
        call parse_name(iname,cname(iname),cform(iname),'TRpsim' ,idiag_TRpsim)
        call parse_name(iname,cname(iname),cform(iname),'TRpsikm' ,idiag_TRpsikm)
        call parse_name(iname,cname(iname),cform(iname),'TRpsidotm' ,idiag_TRpsidotm)
        call parse_name(iname,cname(iname),cform(iname),'TRdotpsim' ,idiag_TRdotpsim)
        call parse_name(iname,cname(iname),cform(iname),'TLeff2m' ,idiag_TLeff2m)
        call parse_name(iname,cname(iname),cform(iname),'TLeff2km' ,idiag_TLeff2km)
        call parse_name(iname,cname(iname),cform(iname),'TLdoteff2m' ,idiag_TLdoteff2m)
        call parse_name(iname,cname(iname),cform(iname),'TLdoteff2km' ,idiag_TLdoteff2km)
        call parse_name(iname,cname(iname),cform(iname),'dgrant_up' ,idiag_dgrant_up)
        call parse_name(iname,cname(iname),cform(iname),'grand2' ,idiag_grand2)
        call parse_name(iname,cname(iname),cform(iname),'dgrant' ,idiag_dgrant)
        call parse_name(iname,cname(iname),cform(iname),'rhoT' ,idiag_rhoT)
        call parse_name(iname,cname(iname),cform(iname),'uReff2m' ,idiag_uReff2m)
        call parse_name(iname,cname(iname),cform(iname),'uReff2km' ,idiag_uReff2km)
        call parse_name(iname,cname(iname),cform(iname),'uLeff2m' ,idiag_uLeff2m)
        call parse_name(iname,cname(iname),cform(iname),'uLeff2km' ,idiag_uLeff2km)
        call parse_name(iname,cname(iname),cform(iname),'JJ_R' ,idiag_JJ_R)
        call parse_name(iname,cname(iname),cform(iname),'JJ_L' ,idiag_JJ_L)
        call parse_name(iname,cname(iname),cform(iname),'JJ' ,idiag_JJ)
        call parse_name(iname,cname(iname),cform(iname),'fact' ,idiag_fact)
        call parse_name(iname,cname(iname),cform(iname),'k0' ,idiag_k0)
        call parse_name(iname,cname(iname),cform(iname),'dk' ,idiag_dk)
        if (lhubble) then
          call parse_name(iname,cname(iname),cform(iname),'a' ,idiag_a)
          call parse_name(iname,cname(iname),cform(iname),'phi' ,idiag_phi)
          call parse_name(iname,cname(iname),cform(iname),'phidot' ,idiag_phidot)
          call parse_name(iname,cname(iname),cform(iname),'H' ,idiag_H)
        endif
      enddo
!
!  Check for those quantities for which we want z-averages.
!
      do inamexy=1,nnamexy
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'grandxy',idiag_grandxy)
        call parse_name(inamexy,cnamexy(inamexy),cformxy(inamexy),'grantxy',idiag_grantxy)
      enddo
!
    endsubroutine rprint_special
!***********************************************************************
! Subroutines below needed only for GPUs, if you do not care about GPUs don't worry about them
!***********************************************************************
    subroutine read_sums_from_GPU
!
!  The sums needed for ODE and PDE advancement are computed on the GPUs in before_boundary.
!  Then we need them back on the host to advance the ODEs which this function does.
!
!  16-dec-2025/axel: added JJ_R etc
!
!  AB: Is anyone going to run this with GPUs?
!  TP: I don't know. I see the point that these simulations inexpensive enough
!      that no one would bother. 
!      If you think the GPU stuff is annoying and gets in the way for no benefit I can remove it.

      use GPU, only: get_gpu_reduced_vars,n_gpu_reduced_vars
      real, dimension(n_gpu_reduced_vars) :: tmp

      call get_gpu_reduced_vars(tmp)
      grand_sum  = tmp(1)
      dgrant_sum = tmp(2)
      JJ_R_sum = tmp(11)
      JJ_L_sum = tmp(12)
      if (ldiagnos) then
        grand_sum_diagnos = grand_sum
        dgrant_sum_diagnos = dgrant_sum
        JJ_R_sum_diagnos = JJ_R_sum 
        JJ_L_sum_diagnos = JJ_L_sum 
        TRdoteff2km_sum = tmp(3)
        TRdoteff2m_sum =  tmp(4)
        TReff2km_sum = tmp(5)
        TReff2m_sum =  tmp(6)
        TLdoteff2km_sum = tmp(7)
        TLdoteff2m_sum =  tmp(8)
        TLeff2km_sum = tmp(9)
        TLeff2m_sum =  tmp(10)
      endif

    endsubroutine read_sums_from_GPU
!***********************************************************************
    subroutine pushpars2c(p_par)

    use Syscalls, only: copy_addr
    use General , only: string_to_enum

    integer, parameter :: n_pars=100
    integer(KIND=ikind8), dimension(n_pars) :: p_par

    call copy_addr(iaxi_q,p_par(1)) ! int
    call copy_addr(iaxi_qdot,p_par(2)) ! int
    call copy_addr(iaxi_chi,p_par(3)) ! int
    call copy_addr(iaxi_chidot,p_par(4)) ! int
    call copy_addr(ndivt,p_par(5)) ! int
    call copy_addr(iaxi_psi,p_par(6)) ! int
    call copy_addr(iaxi_psidot,p_par(7)) ! int
    call copy_addr(iaxi_tr,p_par(8)) ! int
    call copy_addr(iaxi_trdot,p_par(9)) ! int
    call copy_addr(iaxi_psil,p_par(10)) ! int
    call copy_addr(iaxi_psildot,p_par(11)) ! int
    call copy_addr(iaxi_tl,p_par(12)) ! int
    call copy_addr(iaxi_tldot,p_par(13)) ! int
    call copy_addr(iaxi_impsi,p_par(14)) ! int
    call copy_addr(iaxi_impsidot,p_par(15)) ! int
    call copy_addr(iaxi_imtr,p_par(16)) ! int
    call copy_addr(iaxi_imtrdot,p_par(17)) ! int
    call copy_addr(iaxi_impsil,p_par(18)) ! int
    call copy_addr(iaxi_impsildot,p_par(19)) ! int
    call copy_addr(iaxi_imtl,p_par(20)) ! int
    call copy_addr(iaxi_imtldot,p_par(21)) ! int
    call copy_addr(iaxi_lna,p_par(22)) ! int
    call copy_addr(iaxi_phi,p_par(23)) ! int
    call copy_addr(iaxi_phidot,p_par(24)) ! int
    call copy_addr(fdecay,p_par(25))
    call copy_addr(g,p_par(26))
    call copy_addr(mu,p_par(27))
    call copy_addr(q0,p_par(28))
    call copy_addr(mpl2,p_par(29))
    call copy_addr(lamf,p_par(30))
    call copy_addr(m_inflaton,p_par(31))
    call copy_addr(m_phi,p_par(32))
    call copy_addr(inflaton_ini,p_par(33))
    call copy_addr(alpha,p_par(34))
    call copy_addr(m_alpha,p_par(35))
    call copy_addr(n_alpha,p_par(36))
    call copy_addr(sgn,p_par(37))
    call copy_addr(lwith_eps,p_par(38)) ! bool
    call copy_addr(lswap_sign,p_par(39)) ! bool
    call copy_addr(lconf_time,p_par(40)) ! bool
    call copy_addr(lanalytic,p_par(41)) ! bool
    call copy_addr(lim_psi_tr,p_par(42)) ! bool
    call copy_addr(lleft_psil_tl,p_par(43)) ! bool
    call copy_addr(lkeep_mq_const,p_par(44)) ! bool
    call copy_addr(lhubble_var,p_par(45)) ! bool
    call copy_addr(lhubble,p_par(46)) ! bool
    call copy_addr(k,p_par(47)) ! (nx)
    call string_to_enum(enum_v_choice,v_choice)
    call copy_addr(enum_v_choice,p_par(48)) ! int
    call copy_addr(h_init,p_par(49))
    call copy_addr(horizon_factor,p_par(50))
    call copy_addr(llnk_spacing_adjustable,p_par(51)) ! bool
    call copy_addr(llnk_spacing,p_par(52)) ! bool
    call copy_addr(dlnk,p_par(53))
    call copy_addr(dk,p_par(54))

    call copy_addr(iaxi_ur,p_par(55)) ! int
    call copy_addr(iaxi_urdot,p_par(56)) ! int
    call copy_addr(iaxi_ul,p_par(57)) ! int
    call copy_addr(iaxi_uldot,p_par(58)) ! int
    call copy_addr(iaxi_imur,p_par(59)) ! int
    call copy_addr(iaxi_imurdot,p_par(60)) ! int
    call copy_addr(iaxi_imul,p_par(61)) ! int
    call copy_addr(iaxi_imuldot,p_par(62)) ! int
    call copy_addr(hdot,p_par(63))
    call copy_addr(mscal,p_par(64))
    call copy_addr(sgn_g,p_par(65))
    call copy_addr(lschwinger_scalar,p_par(66)) ! bool

    call keep_compiler_quiet(lvariable_k)

    call copy_addr(horizon_activator,p_par(67))
    call copy_addr(lmode_activator,p_par(68)) ! bool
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
