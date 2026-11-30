! $Id$
!
! CPARAM logical, parameter :: ltraining = .false.
!
!***************************************************************
  module Training

    use Quiet

    implicit none

    include 'training.h'

    contains
!***************************************************************
    subroutine initialize_training(f)
 
     real, dimension (mx,my,mz,mfarray) :: f

      call keep_compiler_quiet(f)

    endsubroutine initialize_training
!***********************************************************************
    subroutine register_training

    endsubroutine register_training
!***********************************************************************
    subroutine read_training_run_pars(iomsg)
!
      character(LEN=*), intent(out) :: iomsg

      call keep_compiler_quiet(iomsg)
!
    endsubroutine read_training_run_pars
!***************************************************************
    subroutine write_training_run_pars(unit)
!
      integer, intent(in) :: unit

      call keep_compiler_quiet(unit)

    endsubroutine write_training_run_pars
!***************************************************************
    subroutine training_after_boundary(f)

      real, dimension (mx,my,mz,mfarray) :: f

      call keep_compiler_quiet(f)

    endsubroutine training_after_boundary
!***************************************************************
    subroutine calc_diagnostics_training(f)

      real, dimension (mx,my,mz,mfarray) :: f

      call keep_compiler_quiet(f)

    endsubroutine calc_diagnostics_training
!***********************************************************************
    subroutine rprint_training(lreset)
!
      logical :: lreset
!
      call keep_compiler_quiet(lreset)

    endsubroutine rprint_training
!***************************************************************
    subroutine calc_pencils_training(f,p)
!
!  30-11-26/TP: coded
!
      real, contiguous, dimension (:,:,:,:) :: f
      type (pencil_case) :: p
!
      intent(in) :: f
      intent(inout) :: p
!
      call keep_compiler_quiet(f)
      call keep_compiler_quiet(p)
!
    endsubroutine calc_pencils_training
!***********************************************************************
    subroutine dtraining_dt(f,df)

      real, dimension (mx,my,mz,mfarray) :: f
      real, dimension (mx,my,mz,mvar) :: df

      call keep_compiler_quiet(f)
      call keep_compiler_quiet(df)

    endsubroutine dtraining_dt
!***************************************************************
    subroutine finalize_training

    endsubroutine finalize_training
!***********************************************************************
    subroutine get_fslices_training(f,slices)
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
    endsubroutine get_fslices_training
!***********************************************************************
    subroutine get_slices_training(f,slices)
!
      real, dimension (mx,my,mz,mfarray) :: f
      type (slice_data) :: slices

      call keep_compiler_quiet(f)
      call keep_compiler_quiet(slices)
      
    endsubroutine get_slices_training
!***************************************************************
    subroutine pushpars2c(p_par)

    integer, parameter :: n_pars=0
    integer(KIND=ikind8), dimension(n_pars) :: p_par

    call keep_compiler_quiet(p_par)

    endsubroutine pushpars2c
!***********************************************************************
    subroutine training_drop_diagnostic_controls
    endsubroutine training_drop_diagnostic_controls
!***********************************************************************
    subroutine training_fetch_diagnostic_controls
    endsubroutine training_fetch_diagnostic_controls
!***********************************************************************
  end module Training
