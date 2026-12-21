!  -*-f90-*-  (for emacs)    vim:set filetype=fortran:  (for vim)
  private

  public :: initialize_mult_special

  public :: register_special
  public :: register_particles_special
  public :: initialize_special
  public :: finalize_special
  public :: read_special_init_pars
  public :: write_special_init_pars
  public :: read_special_run_pars
  public :: write_special_run_pars
  public :: rprint_special
  public :: get_slices_special, get_fslices_special
  public :: init_special

  public :: dspecial_dt, dspecial_dt_ode

  public :: calc_pencils_special
  public :: pencil_criteria_special
  public :: pencil_interdep_special

  public :: special_calc_hydro
  public :: special_calc_density
  public :: special_calc_dustdensity
  public :: special_calc_energy
  public :: special_calc_magnetic
  public :: special_calc_pscalar
  public :: special_calc_particles
  public :: special_calc_chemistry
  public :: special_calc_spectra, special_calc_spectra_byte

  public :: special_boundconds
  public :: special_before_boundary
  public :: special_before_boundary_diagnostics
  public :: special_before_boundary_shared
  public :: special_after_boundary
  public :: special_after_timestep
  public :: special_particles_bfre_bdary
  public :: special_insert_particles
  public :: special_particles_insert_rate
  public :: special_particles_after_dtsub
  
  public :: set_init_parameters
  public :: input_persistent_special, output_persistent_special

  public :: calc_diagnostics_special
  public :: calc_ode_diagnostics_special
  public :: pushpars2c
  public :: prep_rhs_special
  public :: load_variables_to_gpu_special

  public :: scale_height_init_z
  real, dimension(:), allocatable :: scale_height_init_z

  interface input_persistent_special
     module procedure input_persist_special_id
     module procedure input_persist_special
  endinterface
