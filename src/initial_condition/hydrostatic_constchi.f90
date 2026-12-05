! $Id$
!
! Hydrostatic and thermal equilibrium with constant chi and prescribed bottom
! flux. Assumes an ideal gas.
!
! 05-Dec-2026/Kishore: added
!
!** AUTOMATIC CPARAM.INC GENERATION ****************************
! Declare (for generation of cparam.inc) the number of f array
! variables and auxiliary variables added by this module
!
! CPARAM logical, parameter :: linitial_condition = .true.
!
!***************************************************************
!
module InitialCondition
!
  use Cdata
  use Quiet
!
  implicit none
!
  include '../initial_condition.h'
!
  real :: fbot, chi
!
! Need to specify fbot and chi since entropy.f90 does not know about these
! parameters at start (they are in entropy_run_pars)
!
  namelist /initial_condition_pars/ fbot, chi
!
  contains
!***********************************************************************
    subroutine initial_condition_all(f,profiles)
!
      use Messages, only: fatal_error, not_implemented
      use Gravity, only: gravz, zref
      use EquationOfState, only: get_gamma_etc
      use EquationOfState, only: rho0, lnrho0, cs20, cs2top, cs2bot
      use General, only: itoa, rtoa
!
      real, dimension (mx,my,mz,mfarray), optional, intent(inout):: f
      real, dimension (:,:),              optional, intent(out)  :: profiles
!
      real :: a, b, cp, cv, Rgas, gam, P0, tmp
      real, dimension(mz) :: P, lnrho, ss
      integer :: l,m,n
!
      if (present(profiles)) then
        call not_implemented('initial_condition_all', 'profiles')
      endif
!
      if (ilnrho==0) call fatal_error('initial_condition_all', 'could not find density variable')
      if (iss==0) call fatal_error('initial_condition_all', 'could not find entropy variable')
!
      if(ldensity_nolog) call not_implemented('initial_condition_all', 'linear density')
!
      call get_gamma_etc(gamma_=gam,cp=cp,cv=cv)
      Rgas = cp - cv
!
      P0 = rho0*cs20/gam
!
      a = fbot*Rgas/(chi*cp)
      b = (a + rho0*gravz)/P0
!
      P = a/b + (P0 - a/b)*exp(b*(z-zref))
      lnrho = b*(z-zref) + lnrho0
!
      ss = cv*log(P/P0) - cp*(lnrho - lnrho0)
!
      do n=n1,n2
        if (P(n) <= 0) then
          print*,'initial_condition_all: a=',a,'; b=',b,'; P0=',P0
          call fatal_error('initial_condition_all', &
            'P<=0 at n='//trim(itoa(n))//' (z='//trim(rtoa(z(n)))//')')
        endif
!
        f(l1:l2,m1:m2,n,ilnrho) = lnrho(n)
        f(l1:l2,m1:m2,n,iss) = ss(n)
      enddo
!
      tmp = exp(b*(xyz1(3)-zref))
      cs2top = gam * (a/b + (P0 - a/b)*tmp)/(rho0*tmp) !gamma*R*T_top
!
      tmp = exp(b*(xyz0(3)-zref))
      cs2bot = gam * (a/b + (P0 - a/b)*tmp)/(rho0*tmp) !gamma*R*T_bot
!
      if (lroot) print*, 'initial_condition_all: set cs2top=',cs2top,'; cs2bot=',cs2bot
!
    endsubroutine initial_condition_all
!***********************************************************************
    subroutine read_initial_condition_pars(iomsg)
!
      use File_io, only: parallel_unit
!
      character(LEN=*), intent(out) :: iomsg
!
      integer :: iostat
!
      read(parallel_unit, NML=initial_condition_pars, IOSTAT=iostat, IOMSG=iomsg)
      if (iostat==0) iomsg=""
!
    endsubroutine read_initial_condition_pars
!***********************************************************************
    subroutine write_initial_condition_pars(unit)
!
      integer, intent(in) :: unit
!
      write(unit, NML=initial_condition_pars)
!
    endsubroutine write_initial_condition_pars
!***********************************************************************
!********************************************************************
!************        DO NOT DELETE THE FOLLOWING       **************
!********************************************************************
!**  This is an automatically generated include file that creates  **
!**  copies dummy routines from noinitial_condition.f90 for any    **
!**  InitialCondition routines not implemented in this file        **
!**                                                                **
    include '../initial_condition_dummies.inc'
!********************************************************************!
endmodule InitialCondition
