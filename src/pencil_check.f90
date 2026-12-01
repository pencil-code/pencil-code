! $Id$
!
!** AUTOMATIC CPARAM.INC GENERATION ****************************
! Declare (for generation of cparam.inc) the number of f array
! variables and auxiliary variables added by this module
!
!***************************************************************
!
module Pencil_check
!
  use Cdata
  use Quiet
  use Messages
!
  implicit none
!
  private
!
  public :: pencil_consistency_check
!
  contains
!***********************************************************************
    subroutine pencil_consistency_check(f,df,p)
!
!  This subroutine checks the run for missing and for superfluous pencils.
!  First a reference df is calculated with all the requested pencils. Then
!  the pencil request is flipped one by one (a pencil that is requested
!  is not calculated, a pencil that is not requested is calculated). A
!  complete set of pencils should fulfil
!    - Calculating a not requested pencil should not change df
!    - Not calculating a requested pencil should change df
!  The run has a problem when
!    - Calculating a not requested pencil changes df
!      (program dies with error message)
!    - Not calculating a requested pencil does not change df
!      (program gives a warning)
!  If there are missing pencils, the programmer should go into the
!  pencil_criteria_XXX subs and request the proper pencils (based cleverly
!  on run parameters).
!
!  18-apr-05/tony: coded
!
      use Equ, only: initialize_pencils, pde
      use General, only: random_number_wrapper, random_seed_wrapper, notanumber
      use Mpicomm, only: mpireduce_and, mpireduce_max, mpireduce_or, mpiallreduce_max, &
                         mpibcast_logical, stop_it_if_any, MPI_COMM_PENCIL
      use FarrayManager, only: farray_get_name
!
      real, dimension(mx,my,mz,mfarray) :: f
      real, dimension(mx,my,mz,mvar) :: df
      type (pencil_case) :: p
      real, allocatable, dimension(:,:,:,:) :: df_ref, f_ref, f_other
      real :: dt_ref
      real, allocatable, dimension(:) :: fname_ref
      real, dimension (nx) :: dt1_max_ref
      real, dimension (mvar) :: df_scale, df_scale_loc, df_dev
      real :: dt1_scale
      integer :: i,j,k,penc,iv,nite,k_fail,k_fail_allproc
      integer, dimension (mseed) :: iseed_org
      logical, dimension (mfarray) :: lfound_nan
      logical, dimension (mfarray) :: lfound_nan_loc
      logical :: lconsistent=.true., lconsistent_allproc=.false.
      logical, dimension(mfarray) :: lconsistent_var
      logical, dimension(nname) :: lconsistent_diagnos
      character(len=30) :: name
      logical :: ldie=.false.
      integer :: mem_stat1, mem_stat2
      real :: save_dt
!
      lconsistent_var = .true.
      lfound_nan = .false.
      lfound_nan_loc = .false.
      if (lroot) print*, 'pencil_consistency_check: checking pencil case'
      lpencil_check_at_work=.true.
      !TP: save dt to be able to load it after the pencil check has been done
      save_dt = dt
!
!  Prevent code from dying due to any errors.
!
      call life_support_on('needed for pencil consistency check')
!
!  Allocate memory for alternative df, fname.
!
      allocate(f_other(mx,my,mz,mfarray)  ,stat=mem_stat1)
      allocate(f_ref(mx,my,mz,mfarray)    ,stat=mem_stat1)
      allocate(df_ref(mx,my,mz,mvar)      ,stat=mem_stat2)
      if ((mem_stat1>0).or.(mem_stat2>0)) then
        if (lroot) then
          print*, '  Large buffers are needed to perform these tests'
          print*, '  rigourously. For that reason it may only be  '
          print*, '  possible to perform the check on smaller test runs.'
          call stop_it_if_any(.true.,'pencil_consistency_check: '// &
              'failed to allocate required memory')
        endif
      endif
      call stop_it_if_any(.false.,'')
      allocate(fname_ref(nname))
!
!  Check requested pencils.
!
      lfirst=.true.
      headt=.false.
      itsub=1  ! some modules like dustvelocity.f90 reference dt_beta_ts(itsub)
      call random_seed_wrapper(GET=iseed_org)
      if (lpencil_check_no_zeros) then
        call random_seed_wrapper(PUT=iseed_org)
        do i=1,mfarray
          if (maxval(abs(f(l1:l2,m1:m2,n1:n2,i)))==0.0) then
            call random_number_wrapper(f_ref(:,:,:,i))
          else
            f_ref(:,:,:,i)=f(:,:,:,i)
          endif
        enddo
      else
        f_ref=f
      endif
      df_ref=0.0
      f_other = f_ref
      call initialize_pencils(p,penc0)
!
!  Calculate reference results with all requested pencils on.
!
      lpencil=lpenc_requested
      call random_seed_wrapper(PUT=iseed_org)
!  This initial call to pde is to set dt.
!  It is important that dt has nonzero value for example for correct testing
!  when using running average of entropy
      call pde(f_other,df_ref,p)
      dt_ref = dt

      df_ref=0.0
      f_other = f_ref
      call initialize_pencils(p,penc0)
      call random_seed_wrapper(PUT=iseed_org)
      call pde(f_other,df_ref,p)
      dt1_max_ref=dt1_max
!
      lfound_nan=.false.
      do iv=1,mvar; do n=n1,n2; do m=m1,m2
        if (notanumber(df_ref(:,m,n,iv))) lfound_nan_loc(iv)=.true.
      enddo; enddo; enddo
      call mpireduce_or(lfound_nan_loc,lfound_nan,mfarray,MPI_COMM_PENCIL)
      call mpibcast_logical(lfound_nan,mfarray,comm=MPI_COMM_PENCIL)
      if (lroot) then
        do iv=1,mvar
          if (lfound_nan(iv)) then
            print*, 'pencil_consistency_check: NaNs in reference "df_ref" at variable', iv
            print*, 'pencil_consistency_check: numbers of variables are given in "data/index.pro"'
          endif
        enddo
      endif
      if (any(lfound_nan)) then
        if (lroot) then
          print*, 'pencil_consistency_check: the presence of NaNs '// &
               'in "df_ref" makes this test impossible'
          call stop_it_if_any(.true.,'pencil_consistency_check: '// &
              'generation of reference failed, quitting pencil check')
        endif
      endif
      call stop_it_if_any(.false.,'')
!
      if (ldt) then
        if (notanumber(dt1_max_ref)) &
          print*, 'pencil_consistency_check: NaNs in "dt1_max_ref"'
      endif
!
!     We compare relative differences and if they are less than
!     pencil_check_errtol (default 100*machine epsilon)
!     the values are considered the same.
!     The point is that we should not care about round-off
!     between different equivalent ways to compute something.
!     (With totally symmetric stencils maybe being an exception).
!
      do iv=1,mvar
        df_scale_loc(iv)=maxval(abs(df_ref(l1:l2,m1:m2,n1:n2,iv)))
      enddo
      call mpiallreduce_max(df_scale_loc,df_scale,mvar,comm=MPI_COMM_PENCIL)
      dt1_scale=maxval(abs(dt1_max_ref))
!
      nite=npencils
      if ((.not.lpencil_check).and.lpencil_check_small) nite=0
!
      if (lroot) print*, 'pencil_consistency_check: checking requested pencils'
!
      do penc=0,nite
        if (lroot.and.penc==0) &
            print*, 'pencil_consistency_check: performing small pencil check'
        if (lroot.and.penc==1) &
            print*, 'pencil_consistency_check: performing full pencil check'// &
            ' (takes a while)'
        df=0.0
        f_other = f_ref
        dt = dt_ref
        call initialize_pencils(p,penc0)
!
!  Calculate results with one pencil swapped.
!
        lpencil=lpenc_requested
        if (penc>0) then
          lpencil(penc)=(.not. lpencil(penc))
        else
          lpencil=.true.
        endif

        call random_seed_wrapper(PUT=iseed_org)
        call pde(f_other,df,p)
        lfound_nan=.false.
        do iv=1,mvar; do n=n1,n2; do m=m1,m2
          if (notanumber(df(:,m,n,iv))) lfound_nan(iv)=.true.
        enddo; enddo; enddo
        do iv=1,mvar
          if (lfound_nan(iv)) then
            print*, 'pencil_consistency_check: NaNs in "df" at variable', &
                iv, ' for pencil ', trim(pencil_names(penc))
            print*, 'pencil_consistency_check: numbers of variables are in "data/index.pro".'
          endif
        enddo
!
!  Compare results.
!
        lconsistent=.true.
        lconsistent_allproc=.false.
        lconsistent_var = .true.
        if (ldt) then
          do i=1,nx
            if (.not. diff_leq_than_eps(dt1_max(i),dt1_max_ref(i),dt1_scale)) then
              lconsistent=.false.
              exit
            endif
          enddo
        endif
        if (lconsistent) then
          do iv=1,mvar
            lconsistent_var(iv)=all(diff_leq_than_eps(df(l1:l2,m1:m2,n1:n2,iv), &
                                               df_ref(l1:l2,m1:m2,n1:n2,iv),df_scale(iv)))
          enddo
          lconsistent=all(lconsistent_var(1:mvar))
        endif
!
        call mpireduce_and(lconsistent,lconsistent_allproc,MPI_COMM_PENCIL)
!
        if (lroot) then
          if (penc>0) then
            if (lconsistent_allproc .and. lpenc_requested(penc)) then
              print '(a,i4,a)', ' pencil_consistency_check: '// &
                  'possible overcalculation... pencil '//&
                  trim(pencil_names(penc))//' (',penc,')'// &
                  ' is requested, but does not appear to be required!'
            elseif ( (.not. lconsistent_allproc) .and. &
                     (.not. lpenc_requested(penc)) ) then
              print '(a,i4,a)',' pencil_consistency_check: '// &
                  'MISSING PENCIL... pencil '// &
                  trim(pencil_names(penc))//' (',penc,')'// &
                  ' is not requested, but calculating it changes the results!'
              do iv =1,mvar
                if (.not. lconsistent_var(iv)) then
                  name = farray_get_name(iv)
                  print '(a,i4,a)',' pencil_consistency_check: '// &
                  'Value changed for field: '// name
                endif
              enddo
              do iv=1,mvar
                df_dev(iv)=maxval(abs(df(l1:l2,m1:m2,n1:n2,iv)-df_ref(l1:l2,m1:m2,n1:n2,iv)))
                if (df_scale(iv)>0.) df_dev(iv)=df_dev(iv)/df_scale(iv)
              enddo
              print '(a,1p,e10.3,a,e10.3,a)',' pencil_consistency_check: '// &
                  'max. deviation relative to max|df|: ',maxval(df_dev), &
                  ' (pencil_check_rtol=',pencil_check_rtol,')'
              ldie=.true.
            endif
          else
            if (.not.lconsistent_allproc) then
              print*, 'pencil_consistency_check: '// &
                  'the small pencil check has found one or more'
              print*, '                          MISSING pencils. '// &
                  'This could be a serious problem.'
              if (lpencil_check) then
                print*, 'pencil_consistency_check: '// &
                    'the full pencil check beginning will now find'
                print*, '                          out which pencils are missing'
              else
                print*, 'pencil_consistency_check: '// &
                    'you need to run the full pencil check to find'
                print*, '                          out which ones ('// &
                    'set lpencil_check=T in &run_pars'
                print*, '                          and run again)'
                ldie=.true.
              endif
            else
              print*, 'pencil_consistency_check: '// &
                  'the small pencil check reported no problems'
            endif
          endif
        endif
      enddo
!
!  Check pencil initialization.
!
      if (lroot) print*, 'pencil_consistency_check: '// &
          'checking dependence on pencil initialization'
      df=0.0
      if (lpencil_check_no_zeros) then
        call random_seed_wrapper(PUT=iseed_org)
        do i=1,mvar+maux
          if (maxval(abs(f(l1:l2,m1:m2,n1:n2,i)))==0.0) then
            call random_number_wrapper(f_other(:,:,:,i))
          else
            f_other(:,:,:,i)=f(:,:,:,i)
          endif
        enddo
      else
        f_other=f
      endif
      call initialize_pencils(p,0.5*penc0)
!
      lpencil=lpenc_requested
      call random_seed_wrapper(PUT=iseed_org)
      call pde(f_other,df,p)
      lfound_nan=.false.
      do iv=1,mvar; do n=n1,n2; do m=m1,m2
        if (notanumber(df(:,m,n,iv))) lfound_nan(iv)=.true.
      enddo; enddo; enddo
      do iv=1,mvar
        if (lfound_nan(iv)) then
          print*, 'pencil_consistency_check: NaNs in df at variable', iv
          print*, 'pencil_consistency_check: numbers of variables are in "data/index.pro".'
        endif
      enddo
!
!  Compare results.
!
      lconsistent=.true.
      lconsistent_allproc=.false.
      if (ldt) then
        do i=1,nx
          if (.not. diff_leq_than_eps(dt1_max(i),dt1_max_ref(i),dt1_scale)) then
            lconsistent=.false.
            exit
          endif
        enddo
      endif
      if (lconsistent) then
        do iv=1,mvar
          lconsistent=all(diff_leq_than_eps(df(l1:l2,m1:m2,n1:n2,iv), &
                                     df_ref(l1:l2,m1:m2,n1:n2,iv),df_scale(iv)))
          if (.not. lconsistent) exit
        enddo
      endif
!
      call mpireduce_and(lconsistent,lconsistent_allproc,MPI_COMM_PENCIL)
      if (lroot) then
        if (.not. lconsistent_allproc) then
          print*, 'pencil_consistency_check: '// &
              'results depend on pencil initialization'
          print*, '                          This is a serious problem '// &
              'that may show the use of'
          print*, '                          uninitialized pencils. Check '// &
              'carefully that all'
          print*, '                          pencils are calculated and '// &
              'that conjugate pencils are'
          print*, '                          calculated *after* the '// &
              'individual components'
          ! [PAB] add code here in order to find the problematic component
          ldie=.true.
        else
          print*, 'pencil_consistency_check: '// &
              'results are independent of pencil initialization'
        endif
      endif
!
!  Check diagnostic pencils.
!
      lout=.true.
      lfirst=.true.
      df=0.0
      if (lpencil_check_no_zeros) then
        call random_seed_wrapper(put=iseed_org)
        do i=1,mfarray
          if (maxval(abs(f(l1:l2,m1:m2,n1:n2,i)))==0.0) then
            call random_number_wrapper(f_other(:,:,:,i))
          else
            f_other(:,:,:,i)=f(:,:,:,i)
          endif
        enddo
      else
        f_other=f
      endif
      fname=0.0; fweight=0.0
      call initialize_pencils(p,penc0)
!
!  Calculate reference diagnostics with all diagnostic pencils on.
!
      lpencil=(lpenc_diagnos.or.lpenc_requested)
      call pde(f_other,df,p)
      fname_ref=fname(1:nname)
!
      if (lroot) &
          print*, 'pencil_consistency_check: checking diagnostics pencils'
!
      do penc=0,nite
        if (lroot.and.penc==0) &
            print*, 'pencil_consistency_check: performing small pencil check'
        if (lroot.and.penc==1) &
            print*, 'pencil_consistency_check: performing full pencil check'// &
            ' (takes a while)'
        df=0.0
        if (lpencil_check_no_zeros) then
          call random_seed_wrapper(put=iseed_org)
          do i=1,mfarray
            if (maxval(abs(f(l1:l2,m1:m2,n1:n2,i)))==0.0) then
              call random_number_wrapper(f_other(:,:,:,i))
            else
              f_other(:,:,:,i)=f(:,:,:,i)
            endif
          enddo
        else
          f_other=f
        endif
        dt = dt_ref
        fname=0.0; fweight=0.0
        call initialize_pencils(p,penc0)
!
!  Calculate diagnostics with one pencil swapped.
!
        lpencil=(lpenc_diagnos.or.lpenc_requested)
        if (penc>0) then
          lpencil(penc)=(.not. lpencil(penc))
        else
          lpencil=.true.
        endif
        call pde(f_other,df,p)
!
!  Compare results.
!
        lconsistent=.true.
        lconsistent_allproc=.false.
        lconsistent_diagnos = .true.
        do k=1,nname
          lconsistent=diff_leq_than_eps(fname(k),fname_ref(k),abs(fname_ref(k)))
          lconsistent_diagnos(k) = lconsistent
          if (.not.lconsistent) exit
        enddo
!
        call mpireduce_and(lconsistent,lconsistent_allproc,MPI_COMM_PENCIL)
!
!  ref = result same as "correct" reference result
!    d = swapped pencil set as diagnostic
!    r = swapped pencil set as requested (can take over for diagnostic pencil)
!
!   ref +  d +  r = d not needed but set, r not needed but set; optimize d
!   ref +  d + !r = d not needed but set, r not needed and not set; optimize d
!  !ref +  d +  r = d needed and set, r needed and set; d superfluous, but OK
!  !ref +  d + !r = d needed and set; all OK
!   ref + !d +  r = d not needed and not set; all OK
!  !ref + !d +  r = d needed and not set, r needed and set; all OK
!  !ref + !d + !r = d needed and not set, r needed and not set; missing d
!
        if (lroot) then
          if (penc>0) then
            if (lpencil_check_diagnos_opti .and. &
                lconsistent_allproc .and. lpenc_diagnos(penc) ) then
              print '(a,i4,a)','pencil_consistency_check: '// &
                  'OPTIMISATION POTENTIAL... pencil '// &
                  trim(pencil_names(penc))//' (',penc,')'// &
                  ' is requested for diagnostics, '// &
                  'but does not appear to be required!'
            elseif ( (.not. lconsistent_allproc) .and. &
                (.not. lpenc_diagnos(penc)) .and. &
                (.not. lpenc_requested(penc)) ) then
              print '(a,i4,a)','pencil_consistency_check: '// &
                  'MISSING PENCIL... pencil '// &
                  trim(pencil_names(penc))//' (',penc,')'// &
                  ' is not requested for diagnostics, '// &
                  'but calculating it changes the diagnostics!'
              do k=1,nname
                 if (.not. lconsistent_diagnos(k)) then
                   print '(a,i4,a)','pencil_consistency_check: '// &
                  'diagnos changed: ' // cname(k)
                 endif
              enddo
               
              ldie=.true.
            endif
          else
            if (.not.lconsistent_allproc) then
              print*, 'pencil_consistency_check: '// &
                  'the small pencil check has found one or more'
              print*, '                          MISSING diagnostics pencils. '// &
                  'This could be a serious problem.'
              if (lpencil_check) then
                print*, 'pencil_consistency_check: '// &
                    'the full pencil check beginning now will find'
                print*, '                          out which pencils are missing'
              else
                print*, 'pencil_consistency_check: '// &
                    'you need to run the full pencil check to find'
                print*, '                          out which ones ('// &
                    'set lpencil_check=T in &run_pars'
                print*, '                          and run again)'
                ldie=.true.
              endif
            else
              print*, 'pencil_consistency_check: '// &
                  'the small pencil check reported no problems'
            endif
          endif
        endif
      enddo
!
!  By default the pencil check does not report optimisation of diagnostics
!  pencils.
!
      if (lroot .and. .not. lpencil_check_diagnos_opti) then
        print*, 'pencil_consistency_check: '// &
            'set lpencil_check_diagnos_opti=T in run.in to report'
        print*, 'pencil_consistency_check: '// &
            'optimisation possibilities for diagnostics pencils'
      endif
!
!  Check pencil initialization for diagnostics.
!
      if (lroot) print*, 'pencil_consistency_check: '// &
          'checking dependence on pencil initialization'
      df=0.0
      if (lpencil_check_no_zeros) then
        call random_seed_wrapper(PUT=iseed_org)
        do i=1,mvar+maux
          if (maxval(abs(f(l1:l2,m1:m2,n1:n2,i)))==0.0) then
            call random_number_wrapper(f_other(:,:,:,i))
          else
            f_other(:,:,:,i)=f(:,:,:,i)
          endif
        enddo
      else
        f_other=f
      endif
      call initialize_pencils(p,0.5*penc0)
!
      lpencil=(lpenc_diagnos.or.lpenc_requested)
      call pde(f_other,df,p)
!
!  Compare results.
!
      lconsistent=.true.
      lconsistent_allproc=.false.
      k_fail = 0
      do k=1,nname
        if (.not. diff_leq_than_eps(fname(k),fname_ref(k),abs(fname_ref(k)))) then
          lconsistent=.false.
          k_fail=k
          exit
        endif
      enddo
!
      call mpireduce_and(lconsistent,lconsistent_allproc,MPI_COMM_PENCIL)
      call mpireduce_max(k_fail,k_fail_allproc,MPI_COMM_PENCIL)
      if (lroot) then
        if (.not. lconsistent_allproc) then
          print*, 'pencil_consistency_check: diagnostic '//trim(cname(k_fail_allproc))// &
                                             ' depends on pencil initialization'
          print*, '                          This is a serious problem '// &
              'that may show the use of'
          print*, '                          uninitialized pencils. Check '// &
              'carefully that all'
          print*, '                          pencils are calculated and '// &
              'that conjugate pencils are'
          print*, '                          calculated *after* the '// &
              'individual components'
        else
          print*, 'pencil_consistency_check: '// &
              'diagnostics are independent of pencil initialization'
        endif
      endif
!
!  Clean up.
!
      if (lpencil_check_no_zeros) call random_seed_wrapper(put=iseed_org)
      headt=.true.
      lout=.false.
      lfirst=.false.
      df=0.0
      fweight=0.0
      fname=0.0
      deallocate(df_ref)
      deallocate(fname_ref)
      deallocate(f_other)
!
!  Return the code to its former mortal state.
!
      call life_support_off('end of pencil consistency check')
!
      call stop_it_if_any(ldie,'pencil_consistency_check: one or more tests failed')
!
      lpencil_check_at_work=.false.
!
      if (lroot) print*, 'pencil_consistency_check: all tests passed'
!
    !TP: load dt saved when the pencil consistency check was called
    !This way we are side-effect free
    dt = save_dt
    endsubroutine pencil_consistency_check
!***********************************************************************
    elemental logical function diff_leq_than_eps(a,b,scale)
!
!  True if a and b agree to within pencil_check_rtol*scale
!  (exact equality for pencil_check_rtol=0). NaNs never agree.
!
!  01-dec-26/TP: coded
!
      real, intent(in) :: a,b,scale
!
      diff_leq_than_eps = (a==b) .or. (abs(a-b)<=pencil_check_rtol*scale)
!
    endfunction diff_leq_than_eps
!***********************************************************************
endmodule Pencil_check
