! $Id$
!
!  This module provide a way for users to specify custom
!  (i.e. not in the standard Pencil Code) physics, diagnostics etc.
!
!  The module provides a set of standard hooks into the Pencil-Code and
!  currently allows the following customizations:
!
!  Description                                     | Relevant function call
!  ---------------------------------------------------------------------------
!  Special variable registration                   | register_special
!    (pre parameter read)                          |
!  Special variable initialization                 | initialize_special
!    (post parameter read)                         |
!  Special variable finalization                   | finalize_special
!    (deallocation, etc.)                          |
!                                                  |
!  Special initial condition                       | init_special
!   this is called last so may be used to modify   |
!   the mvar variables declared by this module     |
!   or optionally modify any of the other f array  |
!   variables.  The latter, however, should be     |
!   avoided where ever possible.                   |
!                                                  |
!  Special term in the mass (density) equation     | special_calc_density
!  Special term in the momentum (hydro) equation   | special_calc_hydro
!  Special term in the energy equation             | special_calc_energy
!  Special term in the induction (magnetic)        | special_calc_magnetic
!     equation                                     |
!                                                  |
!  Special equation                                | dspecial_dt
!    NOT IMPLEMENTED FULLY YET - HOOKS NOT PLACED INTO THE PENCIL-CODE
!
!** AUTOMATIC CPARAM.INC GENERATION ****************************
! Declare (for generation of cparam.inc) the number of f array
! variables and auxiliary variables added by this module
!
! CPARAM logical, parameter :: lspecial = .false.
!
! MVAR CONTRIBUTION 0
! MAUX CONTRIBUTION 0
!
!***************************************************************
!
! HOW TO USE THIS FILE
! --------------------
!
! Change the line above to
!   lspecial = .true.
! to enable use of special hooks.
!
! The rest of this file may be used as a template for your own
! special module.  Lines which are double commented are intended
! as examples of code.  Simply fill out the prototypes for the
! features you want to use.
!
! Save the file with a meaningful name, eg. geo_kws.f90 and place
! it in the $PENCIL_HOME/src/special directory.  This path has
! been created to allow users ot optionally check their contributions
! in to the Pencil-Code SVN repository.  This may be useful if you
! are working on/using the additional physics with somebodyelse or
! may require some assistance from one of the main Pencil-Code team.
!
! To use your additional physics code edit the Makefile.local in
! the src directory under the run directory in which you wish to
! use your additional physics.  Add a line with all the module
! selections to say something like:
!
!   SPECIAL=special/geo_kws
!
! Where geo_kws it replaced by the filename of your new module
! upto and not including the .f90
!
module Special
!
  use Quiet
  use Cdata, only: n_odevars   ! for the interfaces of the ODE hooks
!
  implicit none
!
  include 'special.h'
!
! Declare index of new variables in f array (if any).
!
!!   integer :: ispecial=0
!!   integer :: ispecaux=0
!
!! Diagnostic variables (needs to be consistent with reset list below).
!
!!   integer :: idiag_POSSIBLEDIAGNOSTIC=0
!
  contains
!****************************************************************************
  subroutine initialize_mult_special
!
! Dummy routine.
!
  endsubroutine initialize_mult_special
!***********************************************************************
    subroutine register_special
!
!  Set up indices for variables in special modules.
!
!  6-oct-03/tony: coded
!
!!      call farray_register_pde('special',ispecial)
!!      call farray_register_auxiliary('specaux',ispecaux)
!!      call farray_register_auxiliary('specaux',ispecaux,communicated=.true.)
!
    endsubroutine register_special
!***********************************************************************
    subroutine register_particles_special(npvar)
!
!  Set up indices for particle variables in special modules.
!
!  4-jan-14/tony: coded
!
      integer :: npvar
!
      call keep_compiler_quiet(npvar)
!
!
!!      iqp=npvar+1
!!      npvar=npvar+1
!
    endsubroutine register_particles_special
!***********************************************************************
    subroutine initialize_special(f)
!
!  Called after reading parameters, but before the time loop.
!
!  06-oct-03/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      call keep_compiler_quiet(f)
!
    endsubroutine initialize_special
!***********************************************************************
    subroutine finalize_special(f)
!
!  Called right before exiting.
!
!  14-aug-2011/Bourdin.KIS: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      call keep_compiler_quiet(f)
!
    endsubroutine finalize_special
!***********************************************************************
    subroutine init_special(f)
!
!  initialise special condition; called from start.f90
!  06-oct-2003/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
!
!!
!!  SAMPLE IMPLEMENTATION
!!
!!      select case (initspecial)
!!        case ('nothing'); if (lroot) print*,'init_special: nothing'
!!        case ('zero', '0'); f(:,:,:,iSPECIAL_VARIABLE_INDEX) = 0.
!!        case default
!!          call fatal_error("init_special: No such value for initspecial:" &
!!              ,trim(initspecial))
!!      endselect
!
      call keep_compiler_quiet(f)
!
    endsubroutine init_special
!***********************************************************************
    subroutine pencil_criteria_special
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
!  Calculate Special pencils.
!  Most basic pencils should come first, as others may depend on them.
!
!  24-nov-04/tony: coded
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
    subroutine dspecial_dt_ode

    endsubroutine dspecial_dt_ode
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
!  Several precalculated Pencils of information are passed for
!  efficiency.
!
!  06-oct-03/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type(pencil_case) :: p
!
!
!  Identify module and boundary conditions.
!
!      if (headtt.or.ldebug) print*,'dspecial_dt: SOLVE dspecial_dt'
!!      if (headtt) call identify_bcs('special',ispecial)
!
!!
!! SAMPLE DIAGNOSTIC IMPLEMENTATION
!!
!!      if (ldiagnos) then
!!        if (idiag_SPECIAL_DIAGNOSTIC/=0) then
!!          call sum_mn_name(MATHEMATICAL EXPRESSION,idiag_SPECIAL_DIAGNOSTIC)
!!! see also integrate_mn_name
!!        endif
!!      endif
!
      call keep_compiler_quiet(f)
      call keep_compiler_quiet(df)
      call keep_compiler_quiet(p)
!
!  calc_diagnostics_special must be explicitly called if necessary.
!
!       call calc_diagnostics_special(f,p)
!
    endsubroutine dspecial_dt
!***********************************************************************
    subroutine read_special_init_pars(iomsg)
!
      character(len=*), intent(out) :: iomsg
!
      iomsg=""
!
    endsubroutine read_special_init_pars
!***********************************************************************
    subroutine write_special_init_pars(unit)
!
      integer, intent(in) :: unit
!
      call keep_compiler_quiet(unit)
!
    endsubroutine write_special_init_pars
!***********************************************************************
    subroutine read_special_run_pars(iomsg)
!
      character(len=*), intent(out) :: iomsg
!
      iomsg=""
!
    endsubroutine read_special_run_pars
!***********************************************************************
    subroutine write_special_run_pars(unit)
!
      integer, intent(in) :: unit
!
      call keep_compiler_quiet(unit)
!
    endsubroutine write_special_run_pars
!***********************************************************************
    subroutine rprint_special(lreset,lwrite)
!
!  Reads and registers print parameters relevant to special.
!
!  06-oct-03/tony: coded
!
!!      use FArrayManager, only: farray_index_append
!
!!      integer :: iname
      logical :: lreset
      logical, optional :: lwrite

      call keep_compiler_quiet(lwrite)
!!!
!!!  reset everything in case of reset
!!!  (this needs to be consistent with what is defined above!)
!!!
      if (lreset) then
!!        idiag_SPECIAL_DIAGNOSTIC=0
      endif
!!
!!      do iname=1,nname
!!        call parse_name(iname,cname(iname),cform(iname),&
!!            'NAMEOFSPECIALDIAGNOSTIC',idiag_SPECIAL_DIAGNOSTIC)
!!      enddo
!!
!!!  write column where which magnetic variable is stored
!!      if (lwr) then
!!        call farray_index_append('idiag_SPECIAL_DIAGNOSTIC',idiag_SPECIAL_DIAGNOSTIC)
!!      endif
!!
    endsubroutine rprint_special
!***********************************************************************
    subroutine get_fslices_special(f,slices)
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
    endsubroutine get_fslices_special
!***********************************************************************
    subroutine get_slices_special(f,slices)
!
!  Write slices for animation of Special variables.
!
!  26-jun-06/tony: dummy
!
      real, contiguous, dimension(:,:,:,:) :: f
      type(slice_data) :: slices
!
      call keep_compiler_quiet(f)
      call keep_compiler_quiet(slices%ready)
!
    endsubroutine get_slices_special
!***********************************************************************
    subroutine special_calc_hydro(f,df,p)
!
!  Calculate an additional 'special' term on the right hand side of the
!  momentum equation.
!
!  Some precalculated pencils of data are passed in for efficiency
!  others may be calculated directly from the f array.
!
!  06-oct-03/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type(pencil_case), intent(in) :: p
!!
!!  SAMPLE IMPLEMENTATION (remember one must ALWAYS add to df).
!!
!!  df(l1:l2,m,n,iux) = df(l1:l2,m,n,iux) + SOME NEW TERM
!!  df(l1:l2,m,n,iuy) = df(l1:l2,m,n,iuy) + SOME NEW TERM
!!  df(l1:l2,m,n,iuz) = df(l1:l2,m,n,iuz) + SOME NEW TERM
!!
      call keep_compiler_quiet(f,df)
      call keep_compiler_quiet(p)
!
    endsubroutine special_calc_hydro
!***********************************************************************
    subroutine special_calc_density(f,df,p)
!
!  Calculate an additional 'special' term on the right hand side of the
!  continuity equation.
!
!  Some precalculated pencils of data are passed in for efficiency
!  others may be calculated directly from the f array
!
!  06-oct-03/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type(pencil_case), intent(in) :: p
!!
!!  SAMPLE IMPLEMENTATION (remember one must ALWAYS add to df).
!!
!!  df(l1:l2,m,n,ilnrho) = df(l1:l2,m,n,ilnrho) + SOME NEW TERM
!!
      call keep_compiler_quiet(f,df)
      call keep_compiler_quiet(p)
!
    endsubroutine special_calc_density
!***********************************************************************
    subroutine special_calc_dustdensity(f,df,p)
!
!  Calculate an additional 'special' term on the right hand side of the
!  continuity equation.
!
!  Some precalculated pencils of data are passed in for efficiency
!  others may be calculated directly from the f array
!
!  06-oct-03/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type(pencil_case), intent(in) :: p
!!
!!  SAMPLE IMPLEMENTATION (remember one must ALWAYS add to df).
!!
!!  df(l1:l2,m,n,ilnrho) = df(l1:l2,m,n,ilnrho) + SOME NEW TERM
!!
      call keep_compiler_quiet(f,df)
      call keep_compiler_quiet(p)
!
    endsubroutine special_calc_dustdensity
!***********************************************************************
    subroutine special_calc_energy(f,df,p)
!
!  Calculate an additional 'special' term on the right hand side of the
!  energy equation.
!
!  Some precalculated pencils of data are passed in for efficiency
!  others may be calculated directly from the f array
!
!  06-oct-03/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type(pencil_case), intent(in) :: p
!!
!!  SAMPLE IMPLEMENTATION (remember one must ALWAYS add to df).
!!
!!  df(l1:l2,m,n,ient) = df(l1:l2,m,n,ient) + SOME NEW TERM
!!
      call keep_compiler_quiet(f,df)
      call keep_compiler_quiet(p)
!
    endsubroutine special_calc_energy
!***********************************************************************
    subroutine special_calc_magnetic(f,df,p)
!
!  Calculate an additional 'special' term on the right hand side of the
!  induction equation.
!
!  Some precalculated pencils of data are passed in for efficiency
!  others may be calculated directly from the f array.
!
!  06-oct-03/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type(pencil_case), intent(in) :: p
!!
!!  SAMPLE IMPLEMENTATION (remember one must ALWAYS add to df).
!!
!!  df(l1:l2,m,n,iux) = df(l1:l2,m,n,iux) + SOME NEW TERM
!!  df(l1:l2,m,n,iuy) = df(l1:l2,m,n,iuy) + SOME NEW TERM
!!  df(l1:l2,m,n,iuz) = df(l1:l2,m,n,iuz) + SOME NEW TERM
!!
      call keep_compiler_quiet(f,df)
      call keep_compiler_quiet(p)
!
    endsubroutine special_calc_magnetic
!***********************************************************************
    subroutine special_calc_pscalar(f,df,p)
!
!  Calculate an additional 'special' term on the right hand side of the
!  passive scalar equation.
!
!  Some precalculated pencils of data are passed in for efficiency
!  others may be calculated directly from the f array.
!
!  15-jun-09/anders: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type(pencil_case), intent(in) :: p
!!
!!  SAMPLE IMPLEMENTATION (remember one must ALWAYS add to df).
!!
!!  df(l1:l2,m,n,ilncc) = df(l1:l2,m,n,ilncc) + SOME NEW TERM
!!
      call keep_compiler_quiet(f,df)
      call keep_compiler_quiet(p)
!
    endsubroutine special_calc_pscalar
!***********************************************************************
    subroutine special_particles_bfre_bdary(f,fp,ineargrid)
!
!  Called before the loop, in case some particle value is needed
!  for the special density/hydro/magnetic/entropy.
!
!  20-nov-08/wlad: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension(:,:) :: fp
      integer, dimension(:,:) :: ineargrid
!
      call keep_compiler_quiet(f)
      call keep_compiler_quiet(fp)
      call keep_compiler_quiet(ineargrid)
!
    endsubroutine special_particles_bfre_bdary
!***********************************************************************
        subroutine special_calc_particles(f,df,fp,dfp,ineargrid)
!
!  Called before the loop, in case some particle value is needed
!  for the special density/hydro/magnetic/entropy.
!
!  20-nov-08/wlad: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      real, dimension(:,:) :: fp
      real, dimension(:,:) :: dfp
      integer, dimension(:,:) :: ineargrid
!
      call keep_compiler_quiet(f,df)
      call keep_compiler_quiet(fp,dfp)
      call keep_compiler_quiet(ineargrid)
!
    endsubroutine special_calc_particles
!***********************************************************************
    subroutine special_calc_chemistry(f,df,p)
!
!  Calculate an additional 'special' term on the right hand side of the
!  induction equation.
!
!
!  15-sep-10/natalia: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type(pencil_case), intent(in) :: p
!!
!!  SAMPLE IMPLEMENTATION (remember one must ALWAYS add to df).
!!
!!  df(l1:l2,m,n,iux) = df(l1:l2,m,n,iux) + SOME NEW TERM
!!  df(l1:l2,m,n,iuy) = df(l1:l2,m,n,iuy) + SOME NEW TERM
!!  df(l1:l2,m,n,iuz) = df(l1:l2,m,n,iuz) + SOME NEW TERM
!!
      call keep_compiler_quiet(f,df)
      call keep_compiler_quiet(p)
!
    endsubroutine special_calc_chemistry
!***********************************************************************
    subroutine special_calc_spectra(f,spectrum,spectrumhel,spectrum_2d,spectrum_2d_hel, &
                                    lfirstcall,kind)

      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension(:) :: spectrum
      real, dimension(:) :: spectrumhel
      real, dimension(:,:) :: spectrum_2d
      real, dimension(:,:) :: spectrum_2d_hel
      logical :: lfirstcall
      character(len=3) :: kind

      call keep_compiler_quiet(f)
      call keep_compiler_quiet(spectrum,spectrumhel)
      call keep_compiler_quiet(spectrum_2d,spectrum_2d_hel)
      call keep_compiler_quiet(lfirstcall)
      call keep_compiler_quiet(kind)
  
    endsubroutine special_calc_spectra
!***********************************************************************
    subroutine special_calc_spectra_byte(f,spectrum,spectrumhel,lfirstcall,kind,len)

      real, contiguous, dimension(:,:,:,:) :: f
      real, dimension(:) :: spectrum
      real, dimension(:) :: spectrumhel
      logical :: lfirstcall
      character, dimension(3) :: kind
      integer :: len

      call keep_compiler_quiet(len)
      call keep_compiler_quiet(f)
      call keep_compiler_quiet(spectrum,spectrumhel)
      call keep_compiler_quiet(lfirstcall)
      call keep_compiler_quiet(kind)
      
    endsubroutine special_calc_spectra_byte
!***********************************************************************
    subroutine special_before_boundary(f)
!
!  Possibility to modify the f array before the boundaries are
!  communicated.
!
!  Some precalculated pencils of data are passed in for efficiency
!  others may be calculated directly from the f array
!
!  06-jul-06/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      call keep_compiler_quiet(f)
!
    endsubroutine special_before_boundary
!***********************************************************************
    subroutine special_before_boundary_diagnostics(f)
!
!  Possibility to modify the f array before the boundaries are
!  communicated.
!
!  Some precalculated pencils of data are passed in for efficiency
!  others may be calculated directly from the f array
!
!  06-jul-06/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      call keep_compiler_quiet(f)
!
    endsubroutine special_before_boundary_diagnostics
!***********************************************************************
    subroutine special_before_boundary_shared(f)
!
!  Like special_before_boundary, but called both in CPU and GPU runs
!  (from before_boundary_shared). In GPU runs f is not up to date on the
!  host; copy it from the device if needed and load any results back.
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      call keep_compiler_quiet(f)
!
    endsubroutine special_before_boundary_shared
!***********************************************************************
    subroutine special_after_boundary(f)
!
!  Possibility to modify the f array after the boundaries are
!  communicated.
!
!  06-jul-06/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
!
      call keep_compiler_quiet(f)
!
    endsubroutine special_after_boundary
!***********************************************************************
    subroutine special_boundconds(f,bc)
!
!  Some precalculated pencils of data are passed in for efficiency,
!  others may be calculated directly from the f array.
!
!  06-oct-03/tony: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      type(boundary_condition) :: bc
!
      call keep_compiler_quiet(f)
      bc%done=.true.
!
    endsubroutine special_boundconds
!***********************************************************************
    subroutine special_after_timestep(f,df,dt_,llast)
!
!  Possibility to modify the f and df after df is updated.
!  Used for the Fargo shift, for instance.
!
!  27-nov-08/wlad: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      real :: dt_
      logical, intent(in) :: llast
!
      call keep_compiler_quiet(f,df)
      call keep_compiler_quiet(dt_)
      call keep_compiler_quiet(llast)
!
    endsubroutine  special_after_timestep
!***********************************************************************
    subroutine special_particles_after_dtsub(f, dtsub, fp, dfp, ineargrid)
!
!  Possibility to modify fp in the end of a sub-time-step.
!
!  28-aug-18/ccyang: coded
!
      real, contiguous, dimension(:,:,:,:) :: f
      real :: dtsub
      real, dimension(:,:) :: fp
      real, dimension(:,:) :: dfp
      integer, dimension(:,:) :: ineargrid
!
      call keep_compiler_quiet(f)
      call keep_compiler_quiet(dtsub)
      call keep_compiler_quiet(fp)
      call keep_compiler_quiet(dfp)
      call keep_compiler_quiet(ineargrid)
!
    endsubroutine special_particles_after_dtsub
!***********************************************************************
    subroutine special_insert_particles(fp,npar_low,npar_high)
!
!  Set the properties of the parcels npar_low..npar_high that the particle
!  module has just created on this process for initxxp='special' (position,
!  and optionally velocity, radius, ...).  Called from insert_particles
!  (continuous insertion) on the process that inserts; initvvp and initap
!  must be 'nothing' for what the special module sets to survive.
!
!  12-nov-26/nils: coded
!
      real, dimension(:,:) :: fp
      integer, intent(in) :: npar_low, npar_high
!
      call keep_compiler_quiet(fp)
      call keep_compiler_quiet(npar_low,npar_high)
!
    endsubroutine special_insert_particles
!***********************************************************************
    subroutine special_particles_insert_rate(rate_runin,rate)
!
!  Insertion rate for initxxp='special': a special module may set rate
!  (parcels per unit time; particles_insert_rate must then be unset in run.in);
!  left untouched, particles_insert_rate of run.in (rate_runin) is used.
!
!  18-dec-26/nils: coded
!
      real, intent(in) :: rate_runin
      real, intent(inout) :: rate
!
      call keep_compiler_quiet(rate_runin)
      call keep_compiler_quiet(rate)
!
    endsubroutine special_particles_insert_rate
!***********************************************************************
    subroutine set_init_parameters(Ntot,dsize,init_distr,init_distr2)
!
!  Possibility to modify the f and df after df is updated.
!  Used for the Fargo shift, for instance.
!
!  27-nov-08/wlad: coded
!
      real :: Ntot
      real, dimension(ndustspec) :: dsize
      real, dimension(ndustspec) :: init_distr
      real, dimension(ndustspec) :: init_distr2
!
      call keep_compiler_quiet(dsize,init_distr,init_distr2)
      call keep_compiler_quiet(Ntot)
!
    endsubroutine set_init_parameters
!***********************************************************************
    subroutine input_persist_special_id(id,done)
!
      integer :: id
      logical :: done

      call keep_compiler_quiet(id)
      call keep_compiler_quiet(done)

    endsubroutine input_persist_special_id
!***********************************************************************
    subroutine input_persist_special
            
    endsubroutine input_persist_special
!***********************************************************************
    logical function output_persistent_special()

      output_persistent_special=.false.

    endfunction output_persistent_special
!***********************************************************************
    subroutine calc_diagnostics_special(f,p)

      real, contiguous, dimension(:,:,:,:) :: f
      type(pencil_case) :: p

      call keep_compiler_quiet(f)
      call keep_compiler_quiet(p)

    endsubroutine calc_diagnostics_special
!***********************************************************************
    subroutine calc_ode_diagnostics_special(f_ode)

      real, dimension(n_odevars) :: f_ode

      call keep_compiler_quiet(f_ode)

    endsubroutine calc_ode_diagnostics_special 
!***********************************************************************
    subroutine load_variables_to_gpu_special
    endsubroutine load_variables_to_gpu_special
!***********************************************************************
    subroutine pushpars2c(p_par)

      integer, parameter :: n_pars=0
      integer(KIND=ikind8), dimension(n_pars) :: p_par

      call keep_compiler_quiet(p_par)

    endsubroutine pushpars2c
!***********************************************************************
    subroutine prep_rhs_special(f_ode)

      real, dimension(n_odevars) :: f_ode

      call keep_compiler_quiet(f_ode)

    endsubroutine prep_rhs_special
!***********************************************************************
    subroutine check_special_hook_interfaces
!
!  Never called. The procedure pointer assignments below let the compiler
!  check that the hooks of this module have exactly the interfaces in
!  special_interfaces.inc, through which the special module dispatcher calls
!  them. Copied into every special module by mkdummyinc (*_dummies.inc).
!
!  27-sep-26/TP: coded
!
      include 'special_interfaces.inc'
!
      procedure(iface_register_special), pointer :: p0
      procedure(iface_register_particles_special), pointer :: p1
      procedure(iface_initialize_special), pointer :: p2
      procedure(iface_finalize_special), pointer :: p3
      procedure(iface_read_special_pars), pointer :: p4
      procedure(iface_write_special_pars), pointer :: p5
      procedure(iface_rprint_special), pointer :: p6
      procedure(iface_get_slices_special), pointer :: p7
      procedure(iface_init_special), pointer :: p8
      procedure(iface_dspecial_dt), pointer :: p9
      procedure(iface_calc_pencils_special), pointer :: p10
      procedure(iface_pencil_interdep_special), pointer :: p11
      procedure(iface_special_calc_rhs), pointer :: p12
      procedure(iface_calc_diagnostics_special), pointer :: p13
      procedure(iface_special_calc_particles), pointer :: p14
      procedure(iface_special_particles_bfre_bdary), pointer :: p15
      procedure(iface_special_particles_after_dtsub), pointer :: p16
      procedure(iface_special_insert_particles), pointer :: p27
      procedure(iface_special_particles_insert_rate), pointer :: p28
      procedure(iface_special_boundary), pointer :: p17
      procedure(iface_special_boundconds), pointer :: p18
      procedure(iface_special_after_timestep), pointer :: p19
      procedure(iface_set_init_parameters), pointer :: p20
      procedure(iface_special_calc_spectra), pointer :: p21
      procedure(iface_special_calc_spectra_byte), pointer :: p22
      procedure(iface_special_noargs), pointer :: p23
      procedure(iface_input_persist_special_id), pointer :: p24
      procedure(iface_output_persistent_special), pointer :: p25
      procedure(iface_special_ode), pointer :: p26
!
      p0 => register_special
      p1 => register_particles_special
      p2 => initialize_special
      p3 => finalize_special
      p4 => read_special_init_pars
      p4 => read_special_run_pars
      p5 => write_special_init_pars
      p5 => write_special_run_pars
      p6 => rprint_special
      p7 => get_slices_special
      p8 => init_special
      p9 => dspecial_dt
      p10 => calc_pencils_special
      p11 => pencil_interdep_special
      p12 => special_calc_hydro
      p12 => special_calc_density
      p12 => special_calc_dustdensity
      p12 => special_calc_energy
      p12 => special_calc_magnetic
      p12 => special_calc_pscalar
      p12 => special_calc_chemistry
      p13 => calc_diagnostics_special
      p14 => special_calc_particles
      p15 => special_particles_bfre_bdary
      p16 => special_particles_after_dtsub
      p27 => special_insert_particles
      p28 => special_particles_insert_rate
      p17 => special_before_boundary
      p17 => special_before_boundary_diagnostics
      p17 => special_before_boundary_shared
      p17 => special_after_boundary
      p18 => special_boundconds
      p19 => special_after_timestep
      p20 => set_init_parameters
      p21 => special_calc_spectra
      p22 => special_calc_spectra_byte
      p23 => dspecial_dt_ode
      p23 => pencil_criteria_special
      p23 => input_persist_special
      p23 => load_variables_to_gpu_special
      p24 => input_persist_special_id
      p25 => output_persistent_special
      p26 => calc_ode_diagnostics_special
      p26 => prep_rhs_special
!
    endsubroutine check_special_hook_interfaces
!***********************************************************************
endmodule Special
