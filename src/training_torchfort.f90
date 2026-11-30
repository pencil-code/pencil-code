! $Id$
!
! CPARAM logical, parameter :: ltraining = .true.
!
! MAUX CONTRIBUTION 0
! COMMUNICATED AUXILIARIES 0
!
!***************************************************************
!
  module Training

    use Cdata
    use General, only: itoa
    use Messages
    !use iso_c_binding

    implicit none

    include 'training.h'

    integer :: model_device=0
    integer :: it_train=-1, it_train_chkpt=-1, it_train_start=1,it_train_end=-1
    real :: t_train_start = 0.0, t_train_end = -1.0, t_train_chkpt=-1.0, start_infer=0.0

    !real(KIND=rkind4), dimension(:,:,:,:,:), allocatable, device :: input, label, output
    !TP: the device attribute (CUDA Fortran) is dropped: these host-side buffers are only used on the
    !    lroute_via_cpu path, whose torchfort calls are commented out, and it breaks non-nvfortran builds
    real, dimension(:,:,:,:,:), allocatable :: input, label, output
    real :: train_loss   !(KIND=rkind4) :: train_loss
    !$omp threadprivate(train_loss)
    real :: train_loss_save

    integer :: itau_bb=0, itau_bbxx=0, itau_bbxy=0, itau_bbxz=0, itau_bbyy=0, itau_bbyz=0, itau_bbzz=0
    integer :: itau_hydro=0, itau_hydroxx=0, itau_hydroxy=0, itau_hydroxz=0, itau_hydroyy=0, itau_hydroyz=0, itau_hydrozz=0
    integer :: itau_strain=0, itau_strainxx=0, itau_strainxy=0, itau_strainxz=0, itau_strainyy=0, itau_strainyz=0, itau_strainzz=0
    integer :: isgs_emf=0, isgs_emfx=0, isgs_emfy=0, isgs_emfz=0
    integer :: iuumean=0,ibbmean=0

    character(LEN=fnlen) :: model='model', config_file="config_mlp_native.yaml", model_file

    logical :: lroute_via_cpu=.false., lfortran_launched, luse_trained_tau, lwrite_sample=.false., lscale=.true.
    real :: max_loss=1.e-4, dt_train=1.e-10
    integer :: smoothing_radius=3

    integer :: idiag_loss=0            ! DIAG_DOC: torchfort training loss
    integer :: idiag_tauerror=0        ! DIAG_DOC: $\sqrt{\left<(\sum_{i,j} u_i*u_j - tau_{ij})^2\right>}$
    integer :: idiag_div_hydro_sgs_rms = 0

    logical :: lrun_epoch=.false.
    !TP: these are by default false now
    logical :: ltrain_mag  = .false.
    logical :: ltrain_dens = .false.


    namelist /training_run_pars/ config_file, model, it_train, it_train_start, it_train_chkpt, &
                                 luse_trained_tau, lscale, lwrite_sample, max_loss, lroute_via_cpu,&
                                 it_train_end, lrun_epoch, dt_train, t_train_start, t_train_end, t_train_chkpt,&
                                 ltrain_mag,ltrain_dens, start_infer,max_loss, smoothing_radius
!
!
    character(LEN=fnlen) :: model_output_dir, checkpoint_output_dir
    integer :: istat, train_step_ckpt, val_step_ckpt
    logical :: ltrained=.false., lckpt_written=.false.,lmodel_saved=.false.
    real, dimension (mx,my,mz,3) :: uumean
    real :: tauerror, input_min, input_max, output_min, output_max
    real, dimension(mx, my, mz, 6) :: tau_pred
    real::  start_time, end_time
    real, save :: t_last_chkpt = 0.0
    integer :: input_channels  = 3
    integer :: output_channels = 6
    logical, pointer :: lconservative
    real, pointer :: mu

    real, dimension(nx,3) :: div_hydro_sgs
    !$omp threadprivate(div_hydro_sgs)

    contains
!***************************************************************
    subroutine initialize_training(f)

      use File_IO, only: file_exists
      use Mpicomm, only: mpibcast, MPI_COMM_PENCIL
      use Syscalls, only: system_cmd
      use Gpu, only: TF_create_model, TF_load_model, TF_load_model_checkpoint

      real, contiguous,dimension(:,:,:,:) :: f

      character(LEN=fnlen) :: modelfn
      integer :: ndevs

      lfortran_launched = .not. lgpu .or. lroute_via_cpu
      if (lreloading) return

      !if (.not.lhydro) call fatal_error('initialize_training','needs HYDRO module')

      model_output_dir=trim(datadir)//'/training/' 
      checkpoint_output_dir=model_output_dir
      model_file = trim(model)//'.pt'
      modelfn=trim(model_output_dir)//trim(model_file)

      if (lroot) then
        if (.not.file_exists(model_output_dir)) then
          call system_cmd('mkdir '//trim(model_output_dir))
        else
          ltrained = file_exists(trim(modelfn))
        endif
      endif
      call mpibcast(ltrained)
!
! TorchFort create model
!
      call TF_create_model(trim(model), trim(model_output_dir)//trim(config_file), lmpicomm)
!need this to be false for now but should be ltrained
      print*, 'ltrained and lrun_epoch and modelfn', ltrained, lrun_epoch, modelfn
      if (ltrained.and..not.lrun_epoch) then
        call TF_load_model(trim(model), trim(modelfn))
      else
        if (file_exists(trim(checkpoint_output_dir)//'/'//trim(model)//'.pt').and.lroot) then
          ltrained=.false.
          call TF_load_model_checkpoint(trim(model), trim(checkpoint_output_dir))
        endif
      endif

      ltrained = (ltrained .or. luse_trained_tau) .and. .not. lrun_epoch

      if (lrun .and. lfortran_launched) then
        allocate(input (mx, my, mz, 3, 1))
        allocate(output(mx, my, mz, 6, 1))
        allocate(label (mx, my, mz, 6, 1))
      endif
!
      if (lhydro) then
        f(:,:,:,itau_hydroxx:itau_hydroyz)   = 0.0
        if (lconservative) f(:,:,:,itau_strainxx:itau_strainyz) = 0.0
      endif
!
      if (ltrain_mag) then
        f(:,:,:,isgs_emfx:isgs_emfz)       = 0.0
        input_channels  = input_channels  + 3
        output_channels = output_channels + 3

        f(:,:,:,itau_bbxx:itau_bbyz)   = 0.0
        input_channels  = input_channels  + 6
        output_channels = output_channels + 6
      endif
!
    endsubroutine initialize_training
!***********************************************************************
    subroutine register_training
!
!  Register slots in f-array for the six independent components of the Reynolds stress tensor tau.
!
      use FArrayManager
      use SharedVariables, only: put_shared_variable, get_shared_variable
!
!  Identify version number (generated automatically by SVN).
!
      call svn_id( &
           "$Id$")

      ltrain_mag  = ltrain_mag  .and. lmagnetic
      ltrain_dens = ltrain_dens .and. ldensity
!
!
!  rhs=.true. also for the averaged fields: on the GPU this gives them a vertex buffer index, so that
!  the sequential GPU indices of the following auxiliaries match the field_order of the DSL fields.
!
      call farray_register_auxiliary('uumean',iuumean,vector=3,rhs=.true.,communicated=.true.)
      call get_shared_variable('lconservative',lconservative)
      call get_shared_variable('mu',mu)
      if (lhydro) then
        call farray_register_auxiliary('tau_hydro',itau_hydro,vector=6,rhs=.true.,communicated=.true.)
        if (lconservative) then
            call farray_register_auxiliary('tau_hydro_strain',itau_strain,vector=6,rhs=.true.,communicated=.true.)
        endif
      endif

      if (ltrain_mag) then 
       call farray_register_auxiliary('sgs_emf',isgs_emf,vector=3,rhs=.true.,communicated=.true.)
       call farray_register_auxiliary('tau_bb',itau_bb,vector=6,rhs=.true.,communicated=.true.)
       call farray_register_auxiliary('bbmean',ibbmean,vector=3,rhs=.true.,communicated=.true.)
      endif
!
!  Indices to access taus and emf.
!
      if (lhydro) then
        itau_hydroxx=itau_hydro; itau_hydroyy=itau_hydro+1; itau_hydrozz=itau_hydro+2
        itau_hydroxy=itau_hydro+3; itau_hydroxz=itau_hydro+4; itau_hydroyz=itau_hydro+5
        if (lconservative) then
            itau_strainxx=itau_strain; itau_strainyy=itau_strain+1; itau_strainzz=itau_strain+2
            itau_strainxy=itau_strain+3; itau_strainxz=itau_strain+4; itau_strainyz=itau_strain+5
        endif
      endif

      if (ltrain_mag) then
        isgs_emfx=isgs_emf; isgs_emfy=isgs_emf+1; isgs_emfz=isgs_emf+2;
        itau_bbxx=itau_bb; itau_bbyy=itau_bb+1; itau_bbzz=itau_bb+2
        itau_bbxy=itau_bb+3; itau_bbxz=itau_bb+4; itau_bbyz=itau_bb+5
      endif

    endsubroutine register_training
!***********************************************************************
    subroutine read_training_run_pars(iomsg)
!
! 23-jan-24/MR: coded
!
      use File_io, only: parallel_unit
!
      character(LEN=*), intent(out) :: iomsg
      integer :: iostat
!
      read(parallel_unit, NML=training_run_pars, IOSTAT=iostat, IOMSG=iomsg)
      if (iostat==0) iomsg=""

    endsubroutine read_training_run_pars
!***************************************************************
    subroutine write_training_run_pars(unit)
!
      integer, intent(in) :: unit

      write(unit, NML=training_run_pars)

    endsubroutine write_training_run_pars
!***************************************************************
    subroutine training_after_boundary(f)
     
      use Sub, only: smooth
      use GPU, only: tau_snapshots

      real, contiguous,dimension(:,:,:,:) :: f

      if (ltrained) then

        call infer(f)

        ! added false since we dont need these
        !if ((ldiagnos.or.lvideo).and.lfirst) then
        if (.false.) then
          call calc_tau(f)
          if (lfortran_launched) then
!
! Copy data from device to host.
!
            f(:,:,:,itau_hydroxx:itau_hydrozz) = f(:,:,:,itau_hydroxx:itau_hydrozz) - output(:,:,:,:,1)
          endif
          tauerror = sum(f(l1:l2,m1:m2,n1:n2,itau_hydroxx:itau_hydrozz)**2)/nx
        else
!
!  On the GPU path the inferred stresses stay on the device (TAU_HYDRO); output is only allocated
!  when the model is called from Fortran.
!
          if (lhydro .and. lfortran_launched) then
            f(:,:,:,itau_hydroxx:itau_hydroyz) = output(:,:,:,:,1)
          endif
        endif
      else
        if (lfirst) call train(f)
      endif
!
! output for plotting
!
      ! added false since there is another way for writing samples
      !if (lvideo .or. lwrite_sample .and. mod(it, 50)==0) then
      !if (mod(it, 10000)==0) then
        !call tau_snapshots()
      !endif
      if (.false.) then
!     
        call calc_tau(f)
         
        call infer(f)
        tau_pred = output(:,:,:,:,1)                 ! device to host
        if (lscale) call descale(tau_pred, output_min, output_max)

        !TP: removed the HDF5 dependency for now
        !if (lwrite_sample .and. mod(it, 50)==0) then
        !  if (lhydro) then
        !    call write_sample(f(:,:,:,itau_hydroxx), mx, my, mz, "target_"//trim(itoa(iproc))//".hdf5")
        !    call write_sample(tau_pred(:,:,:,1), mx, my, mz, "pred_"//trim(itoa(iproc))//".hdf5")
        !  endif
        !endif

      endif

    endsubroutine training_after_boundary
!***************************************************************
    subroutine infer(f)
    
      use Gpu, only: get_ptr_gpu_training, TF_infer_gpu
      use Sub, only: smooth
      use Mpicomm, only: mpiwtime

      real, contiguous,dimension(:,:,:,:) :: f
      real, dimension (:,:,:,:), pointer :: ptr_uu, ptr_tau

      if (lfortran_launched) then
!
! Smooth velocity -> "mean".
!
        uumean = f(:,:,:,iux:iuz)
        call smooth(uumean,1,3,lgauss=.true.)
        if (lscale) call scale(uumean, input_min, input_max)
!
! Copy data from host to device.
!
        input(:,:,:,:,1) = uumean
        !istat = torchfort_inference(model, input, output)
      else
        !istat = torchfort_inference(model, get_ptr_gpu_training(iux,iuz), &
        !                                   get_ptr_gpu_training(itau_hydroxx,itau_hydrozz))

        start_time = mpiwtime()
        call TF_infer_gpu(trim(model), itsub)
        end_time = mpiwtime()
        inference_time = inference_time + end_time-start_time

      endif

    endsubroutine infer
!!***************************************************************
    subroutine scale(f, minvalue, maxvalue)

      real, dimension (:,:,:,:) :: f
      real :: minvalue, maxvalue

      f = (f - minvalue)/(maxvalue - minvalue)

    endsubroutine
!***************************************************************
    subroutine descale(f, minvalue, maxvalue)

      real, dimension (:,:,:,:) :: f
      real :: minvalue, maxvalue

      f = f*(maxvalue - minvalue) + minvalue

    endsubroutine
!***************************************************************
    subroutine save_model

    use Gpu, only: TF_save_model

      if (iproc == root) then

        !SG: should save the model instead of checkpoint in the end
        
        call TF_save_model(trim(model), trim(model_output_dir)//trim(model_file))

        lmodel_saved = .true.

      endif

    endsubroutine save_model
!***************************************************************
    subroutine save_chkpt

    use Gpu, only: TF_save_checkpoint

      if (lroot.and.lfirst.and.(mod(it,it_train_chkpt)==0 .or. (t-t_last_chkpt) >= t_train_chkpt)) then

        call TF_save_checkpoint(trim(model), trim(checkpoint_output_dir))

        t_last_chkpt=t

        lckpt_written = .true.

        !print*, 'it, it_train_chkpt: , t:, t_train_chkpt: , t_last_chkpt: ', it, it_train_chkpt, t, t_train_chkpt, t_last_chkpt, trim(model), istat, trim(checkpoint_output_dir), lckpt_written

      endif

    endsubroutine save_chkpt
!***************************************************************
    subroutine train(f)
   
      use Gpu, only: get_ptr_gpu_training, TF_train_gpu
      use Mpicomm, only: mpiwtime

      real, contiguous,dimension(:,:,:,:) :: f
    
      real, save :: t_last_train = 0.0
      logical :: ldo_training_step

      if (it<it_train_start .or. t<t_train_start) return

      ldo_training_step = ((it_train /= -1) .and. mod(it,it_train)==0) .or. &
                          ((t-t_last_train) >= dt_train)
      if (.not. ldo_training_step) return
      
      t_last_train = t
      if (.not. lfortran_launched) then
        !istat = torchfort_train(model, get_ptr_gpu_training(iux,iuz), &
        !                               get_ptr_gpu_training(itau_hydroxx,itau_hydrozz), train_loss)
        start_time = mpiwtime()
        call TF_train_gpu(trim(model), train_loss, itsub, t)
        end_time = mpiwtime()
        training_time = training_time + end_time-start_time
      else
        call calc_tau(f)
!
!  inp scaling.
!
        if (lscale) then
          if (it == it_train_start) then
            input_min = minval(uumean)
            input_max = maxval(uumean)
          endif

          call scale(uumean, input_min, input_max)
!
! outp scaling.
!
          if (it == it_train_start) then
            if (lhydro) then
              output_min = minval(f(:,:,:,itau_hydroxx:itau_hydrozz))
              output_max = maxval(f(:,:,:,itau_hydroxx:itau_hydrozz))
            endif
          endif
          if (lhydro) then
            call scale(f(:,:,:,itau_hydroxx:itau_hydrozz), output_min, output_max)
          endif
        endif

        ! print*, output_min, output_max, input_min, input_max
        if (lhydro) then
          input(:,:,:,:,1) = uumean                    ! host to device    !sngl(uumean)
          label(:,:,:,:,1) = f(:,:,:,itau_hydroxx:itau_hydrozz)    ! host to device
        endif

        !istat = torchfort_train(model, input, label, train_loss)
!print 'TRAIN', it, train_loss

      endif

      if (train_loss <= max_loss) ltrained=.true.
      if ((it_train_end >= 0) .and. it >= it_train_end) ltrained=.true.
      if ((t_train_end >= 0) .and. t >= t_train_end) ltrained=.true.
      if (ltrained) then
        call save_model
      else
        call save_chkpt
      endif

    endsubroutine train
!***************************************************************
    subroutine calc_tau(f)

      use Sub, only: smooth

      real, contiguous,dimension(:,:,:,:) :: f

      if (.not. lhydro) return
!
!  Smooth velocity.
!
      uumean = f(:,:,:,iux:iuz)
      call smooth(uumean,1,3,lgauss=.true.)
!
!  Calculate and smooth stress tensor.
!
      f(:,:,:,itau_hydroxx) = f(:,:,:,iux)**2
      f(:,:,:,itau_hydroyy) = f(:,:,:,iuy)**2
      f(:,:,:,itau_hydrozz) = f(:,:,:,iuz)**2
      f(:,:,:,itau_hydroxy) = f(:,:,:,iux)*f(:,:,:,iuy)
      f(:,:,:,itau_hydroyz) = f(:,:,:,iuy)*f(:,:,:,iuz)
      f(:,:,:,itau_hydroxz) = f(:,:,:,iux)*f(:,:,:,iuz)

      call smooth(f,itau_hydroxx,itau_hydrozz, lgauss=.true.)
!
!  Substract stresses from mean velocity.
!
      f(:,:,:,itau_hydroxx) = -uumean(:,:,:,1)**2 + f(:,:,:,itau_hydroxx)
      f(:,:,:,itau_hydroyy) = -uumean(:,:,:,2)**2 + f(:,:,:,itau_hydroyy)
      f(:,:,:,itau_hydrozz) = -uumean(:,:,:,3)**2 + f(:,:,:,itau_hydrozz)
      f(:,:,:,itau_hydroxy) = -uumean(:,:,:,1)*uumean(:,:,:,2) + f(:,:,:,itau_hydroxy)
      f(:,:,:,itau_hydroyz) = -uumean(:,:,:,2)*uumean(:,:,:,3) + f(:,:,:,itau_hydroyz)
      f(:,:,:,itau_hydroxz) = -uumean(:,:,:,1)*uumean(:,:,:,3) + f(:,:,:,itau_hydroxz)

    endsubroutine calc_tau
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

      if (ltrained) then 
        if (lhydro) then   
          call div_tensor(f,div_hydro_sgs,itau_hydro)
        endif
      endif
!
!
    endsubroutine calc_pencils_training
!***********************************************************************
    subroutine dtraining_dt(f,df)

      use Sub, only: div_tensor

      real, contiguous,dimension(:,:,:,:) :: f
      real, contiguous,dimension(:,:,:,:) :: df

      real, dimension(nx,3) :: div_hydro_strain_sgs
      real, dimension(nx,3) :: div_mag_sgs
      
      !The sgs terms are defined to be mean(f) - f(from means)
      !So we use the same sign which is used in the PDEs.
      !For example: momentum advection term has - since it has one in the momentum equation
      !and the EMF +, since it has one in the induction equation
      if (ltrained) then 
        if (lhydro) then   
          call div_tensor(f,div_hydro_sgs,itau_hydro)
          if (lconservative) then
            call div_tensor(f,div_hydro_strain_sgs,itau_strain)
          endif 
        endif
        if (ltrain_mag) call div_tensor(f,div_mag_sgs,itau_bb)
        if (t >= start_infer) then
          if (lhydro) then 
            df(l1:l2,m,n,iux:iuz) = df(l1:l2,m,n,iux:iuz) - div_hydro_sgs
            if (lconservative) df(l1:l2,m,n,iux:iuz) = df(l1:l2,m,n,iux:iuz) + 2*mu*div_hydro_strain_sgs
          endif
          if (ltrain_mag) then
            if (lhydro) df(l1:l2,m,n,iux:iuz) = df(l1:l2,m,n,iux:iuz) + div_mag_sgs
            df(l1:l2,m,n,iax:iaz) = df(l1:l2,m,n,iax:iaz) + f(l1:l2,m,n,isgs_emfx:isgs_emfz)
          endif
        endif
      endif
      if (ltraining) call calc_diagnostics_training(f)

    endsubroutine dtraining_dt
!***************************************************************
    subroutine calc_diagnostics_training(f)

      use Diagnostics, only: sum_mn_name, save_name

      real, contiguous,dimension(:,:,:,:) :: f

      integer :: i,j,jtau

      if (ldiagnos) then
        if (ltrained.and.lfirstpoint) then
          if (idiag_tauerror/=0) call sum_mn_name(spread(tauerror,1,nx),idiag_tauerror,lsqrt=.true.)
        else
          call save_name(real(train_loss), idiag_loss)
        endif 
        if(idiag_div_hydro_sgs_rms /= 0) then
           div_hydro2 = div_hydro_sgs(:,1)**2 + div_hydro_sgs(:,2)**2 + div_hydro_sgs(:,3)**2
          call sum_mn_name(div_hydro2,idiag_div_hydro_sgs_rms,lsqrt=.true.)
        endif
      endif 
!
    endsubroutine calc_diagnostics_training
!***********************************************************************
    subroutine get_fslices_training(f,slices)
!
!     This subroutine is for slices that access primary variables directly from
!     the f-array (i.e. assign_slices_before_ts calls). All other slices (i.e.
!     assign_slices_after_ts calls) belong in get_slices_*.
!
!     09-Oct-2026/Kishore: added dummy
!
      use Quiet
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
!  Write slices for animation of predicted Reynolds stresses.
!
      use Slices_methods, only: assign_slices_scal

      real, contiguous,dimension(:,:,:,:) :: f
      type (slice_data) :: slices
!
!  Loop over slices
!
      select case (trim(slices%name))
!
!  Original tau field.
!
        case ('tauxx'); call assign_slices_scal(slices,f,itau_hydroxx)
        case ('tauxy'); call assign_slices_scal(slices,f,itau_hydroxy)
        case ('tauxz'); call assign_slices_scal(slices,f,itau_hydroxz)
        case ('tauyy'); call assign_slices_scal(slices,f,itau_hydroyy)
        case ('tauyz'); call assign_slices_scal(slices,f,itau_hydroyz)
        case ('tauzz'); call assign_slices_scal(slices,f,itau_hydrozz)
!
!  Predicted tau field.
!
        case ('taupredxx'); call assign_slices_scal(slices,tau_pred,1)
        case ('taupredyy'); call assign_slices_scal(slices,tau_pred,2)
        case ('taupredzz'); call assign_slices_scal(slices,tau_pred,3)
        case ('taupredxy'); call assign_slices_scal(slices,tau_pred,4)
        case ('taupredxz'); call assign_slices_scal(slices,tau_pred,5)
        case ('taupredyz'); call assign_slices_scal(slices,tau_pred,6)

      end select

    endsubroutine get_slices_training
!***********************************************************************
    subroutine rprint_training(lreset)
!
!  reads and registers print parameters relevant for training
!
      use Diagnostics, only: parse_name
!
      integer :: iname, inamev, idum
      logical :: lreset
!
      if (lreset) then
        idiag_tauerror=0; idiag_loss=0; idiag_div_hydro_sgs_rms=0;
      endif
!
!  iname runs through all possible names that may be listed in print.in
!
      if (lroot.and.ip<14) print*,'rprint_training: run through parse list'
      do iname=1,nname
        call parse_name(iname,cname(iname),cform(iname),'loss',idiag_loss)
        call parse_name(iname,cname(iname),cform(iname),'tauerror',idiag_tauerror)
        call parse_name(iname,cname(iname),cform(iname),'div_hydro_sgs_rms',idiag_div_hydro_sgs_rms)
      enddo

      do inamev=1,nnamev
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'tauxx',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'tauxy',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'tauxz',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'tauyy',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'tauyz',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'tauzz',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'taupredxx',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'taupredxy',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'taupredxz',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'taupredyy',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'taupredyz',idum)
        idum=0
        call parse_name(inamev,cnamev(inamev),cformv(inamev),'taupredzz',idum)
      enddo

    endsubroutine rprint_training
!***************************************************************
    subroutine finalize_training
!
!  Save trained model.
!
      if (.not.lstart) then
        if (ltrained .or. .not.lmodel_saved) call save_model
        if (lfortran_launched) deallocate(input,label,output)
      endif

    endsubroutine finalize_training
!***************************************************************
!TP: not used for the moment to be independent of HDF5
!    subroutine write_sample(sample, mx, my, mz, fname)
!
!      use HDF5
!
!      character(len=*) :: fname
!      integer, intent(in) :: mx, my, mz
!      real, intent(in) :: sample(mx, my, mz)
!      integer(HID_T) :: in_file_id
!      integer(HID_T) :: out_file_id
!      integer(HID_T) :: dset_id
!      integer(HID_T) :: dspace_id
!      integer(HSIZE_T) :: dims(size(shape(sample)))
!      integer :: err
!    
!      call h5open_f(err)
!      call h5fcreate_f (fname, H5F_ACC_TRUNC_F, out_file_id, err)
!    
!      dims = shape(sample)
!      call h5screate_simple_f(size(shape(sample)), dims, dspace_id, err)
!      call h5dcreate_f(out_file_id, "data", H5T_NATIVE_REAL, dspace_id, dset_id, err)
!      call h5dwrite_f(dset_id, H5T_NATIVE_REAL, sample, dims, err)
!      call h5dclose_f(dset_id, err)
!      call h5sclose_f(dspace_id, err)
!    
!      call h5fclose_f(out_file_id, err)
!      call h5close_f(err)
!
!    endsubroutine write_sample
!!***************************************************************
    subroutine training_drop_diagnostic_controls

      train_loss_save = train_loss

    endsubroutine training_drop_diagnostic_controls
!***********************************************************************
    subroutine training_fetch_diagnostic_controls

      train_loss = train_loss_save

    endsubroutine training_fetch_diagnostic_controls
!***********************************************************************
    subroutine pushpars2c(p_par)

    use Syscalls, only: copy_addr

    integer, parameter :: n_pars=50
    integer(KIND=ikind8), dimension(n_pars) :: p_par

    call copy_addr(itau_hydro,p_par(1)) ! int
    call copy_addr(itau_hydroxx,p_par(2)) ! int
    call copy_addr(itau_hydroxy,p_par(3)) ! int
    call copy_addr(itau_hydroxz,p_par(4)) ! int
    call copy_addr(itau_hydroyy,p_par(5)) ! int
    call copy_addr(itau_hydroyz,p_par(6)) ! int
    call copy_addr(itau_hydrozz,p_par(7)) ! int
    call copy_addr(lscale,p_par(8)) ! bool
    call copy_addr(ltrained,p_par(9)) ! bool
    call copy_addr(ltrain_mag,p_par(10)) ! bool
    call copy_addr(ltrain_dens,p_par(11)) ! bool
    call copy_addr(isgs_emf,p_par(12)) ! int
    call copy_addr(isgs_emfx,p_par(13)) ! int
    call copy_addr(isgs_emfy,p_par(14)) ! int
    call copy_addr(isgs_emfz,p_par(15)) ! int
    call copy_addr(itau_bb,p_par(16)) ! int
    call copy_addr(itau_bbxx,p_par(17)) ! int
    call copy_addr(itau_bbyy,p_par(18)) ! int
    call copy_addr(itau_bbzz,p_par(19)) ! int
    call copy_addr(itau_bbxy,p_par(20)) ! int
    call copy_addr(itau_bbyz,p_par(21)) ! int
    call copy_addr(itau_bbxz,p_par(22)) ! int
    !call copy_addr(itau_densityx,p_par(15)) ! int
    !call copy_addr(itau_densityy,p_par(16)) ! int
    !call copy_addr(itau_densityz,p_par(17)) ! int
    call copy_addr(input_channels,p_par(23)) ! int
    call copy_addr(output_channels,p_par(24)) ! int
    call copy_addr(start_infer,p_par(25)) ! real dconst
    call copy_addr(smoothing_radius,p_par(26)) ! int
    call copy_addr(iuumean,p_par(27)) ! int
    call copy_addr(ibbmean,p_par(28)) ! int
    call copy_addr(itau_strain,p_par(29)) ! int
    call copy_addr(itau_strainxx,p_par(30)) ! int
    call copy_addr(itau_strainyy,p_par(31)) ! int
    call copy_addr(itau_strainzz,p_par(32)) ! int
    call copy_addr(itau_strainxy,p_par(33)) ! int
    call copy_addr(itau_strainxz,p_par(34)) ! int
    call copy_addr(itau_strainyz,p_par(35)) ! int

    endsubroutine pushpars2c
!***********************************************************************
  endmodule Training
