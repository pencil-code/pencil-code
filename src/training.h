!  -*-f90-*-  (for emacs)    vim:set filetype=fortran:  (for vim)
!
! functions
!
    public :: initialize_training
    public :: register_training
    public :: training_after_boundary
    public :: finalize_training
    public :: read_training_run_pars
    public :: write_training_run_pars
    public :: calc_diagnostics_training, rprint_training
    public :: calc_pencils_training
    public :: dtraining_dt
    public :: get_slices_training, get_fslices_training
    public :: pushpars2c
    real, public :: training_time = 0
    real, public :: inference_time = 0
    public :: training_drop_diagnostic_controls
    public :: training_fetch_diagnostic_controls
  private
