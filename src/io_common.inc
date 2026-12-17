! vi: syntax=fortran
!
!***********************************************************************
    function gen_in_snapname(stem,ext) result(filename)
!
!  Constructs filename for snapshot to be read from stem and extension ext. Appends '.bck'
!  in order to read a backup file in case the wanted file is absent, but the backup file exists.
!  Fatal error if neither exists.
!
!  12-apr-26/MR: coded
!
      use File_Io, only: file_exists

      character(LEN=*) :: stem,ext
      character(LEN=fnlen) :: filename

      if (stem(1:3)=='VAR'.and.trim(ext)=='dat') then
        filename = trim(stem)
      else
        filename = trim(stem)//'.'//trim(ext)
      endif

      if (.not.file_exists(trim(directory_snap)//'/'//trim(filename))) then
        if (.not.file_exists(trim(directory_snap)//'/'//trim(filename)//'.bck')) then
          if (.not.file_exists(trim(directory_snap)//'/'//trim(filename)//'.bck.1')) then
            call fatal_error('gen_filename','neither snapshot file '//trim(filename)// &
                            ' nor backup file '//trim(filename)//'.bck[.1] exists')
          else
            filename=trim(filename)//'.bck.1'
          endif
        else
          filename=trim(filename)//'.bck'
        endif
      endif

    endfunction gen_in_snapname
!***********************************************************************
    subroutine wdim_default_grid(file)
!
!  Write dimension to file.
!
!  02-Nov-2018/PABourdin: redesigned
!
      use HDF5_IO, only: output_dim

      character (len=*), intent(in) :: file
!
      if (.not.(IO_strategy=="HDF5" .and. file=='dim.dat')) &
        call output_dim (file, mx, my, mz, mxgrid, mygrid, mzgrid, mvar, maux, mglobal)
!
    endsubroutine wdim_default_grid
!***********************************************************************
    subroutine wdim_default(file, mx_out, my_out, mz_out, mxgrid_out, mygrid_out, mzgrid_out)
!
!  Write dimension to file.
!
!  02-Nov-2018/PABourdin: redesigned
!
      use HDF5_IO, only: output_dim

      character(len=*), intent(in) :: file
      integer, intent(in) :: mx_out, my_out, mz_out, mxgrid_out, mygrid_out, mzgrid_out
!
      call output_dim (file, mx_out, my_out, mz_out, mxgrid_out, mygrid_out, mzgrid_out, mvar, maux, mglobal)
!
    endsubroutine wdim_default
!***********************************************************************
    subroutine wdim(file, mx_out, my_out, mz_out, mxgrid_out, mygrid_out, mzgrid_out, mvar_out, maux_out,mglobal_out)
!
!  Write dimension to file.
!
!   8-sep-01/axel: adapted to take my_out,mz_out
!   4-oct-16/MR: added optional parameters mvar_out,maux_out
!  02-Nov-2018/PABourdin: redesigned, moved to IO modules
!
      use HDF5_IO, only: output_dim
      use General, only: ioptest

      character (len=*), intent(in) :: file
      integer, intent(in) :: mx_out, my_out, mz_out, mxgrid_out, mygrid_out, mzgrid_out, mvar_out, maux_out
      integer, intent(in), optional :: mglobal_out
!
      call output_dim (file, mx_out, my_out, mz_out, mxgrid_out, mygrid_out, mzgrid_out, mvar_out, maux_out, &
                       ioptest(mglobal_out,mglobal))
!
    endsubroutine wdim
!***********************************************************************
    function read_precision() result(res)
!
!  Returns precision as stored in data/proc*/dim.dat.
!
!  29-apr-26/MR: coded
!
      use HDF5_IO, only: input_dim
      use Mpicomm, only: mpibcast

      character :: res

      integer ::  mx_in,my_in,mz_in,mvar_in,maux_in,mglobal_in,nghost_in,nprocx_in,nprocy_in,nprocz_in
!
!  Root reads global dim.dat (or proc0/dim.dat if global one doesn't exist).
!
      call input_dim('.', mx_in, my_in, mz_in, mvar_in, maux_in, mglobal_in, &
                     res, nghost_in, nprocx_in, nprocy_in, nprocz_in)

      call mpibcast(res)

    endfunction read_precision
!***********************************************************************
    subroutine rproc_bounds(file)
!
!   Import processor boundaries from file.
!
!   10-jul-08/kapelrud: coded
!   16-Feb-2012/Bourdin.KIS: rewritten
!
      use Mpicomm, only: mpibcast

      character (len=*) :: file
      integer :: ierr
!
      real(KIND=rkind4), dimension(0:nprocx):: procx_boundssg
      real(KIND=rkind4), dimension(0:nprocy):: procy_boundssg
      real(KIND=rkind4), dimension(0:nprocz):: procz_boundssg
!
      real(KIND=rkind8), dimension(0:nprocx):: procx_boundsdb
      real(KIND=rkind8), dimension(0:nprocy):: procy_boundsdb
      real(KIND=rkind8), dimension(0:nprocz):: procz_boundsdb
!
      if (lroot) then

        open(lun_input,FILE=file,FORM='unformatted',status='old',action='read',iostat=ierr)
        if (ierr /= 0) call fatal_error("rproc_bounds", "Cannot open "//trim(file)//" for reading")

        if (lread_from_other_prec) then
          if (kind(x)==rkind4) then
            call input_proc_bounds(procx_boundsdb,procy_boundsdb,procz_boundsdb)
            procx_bounds=real(procx_boundsdb); procy_bounds=real(procy_boundsdb); procz_bounds=real(procz_boundsdb)
          elseif (kind(x)==rkind8) then
            call input_proc_bounds(procx_boundssg,procy_boundssg,procz_boundssg)
            procx_bounds=procx_boundssg; procy_bounds=procy_boundssg; procz_bounds=procz_boundssg
          endif
        else
          call input_proc_bounds(procx_bounds,procy_bounds,procz_bounds)
        endif

        close(lun_output)

      endif

      call mpibcast(procx_bounds,nprocx+1)
      call mpibcast(procy_bounds,nprocy+1)
      call mpibcast(procz_bounds,nprocz+1)
!
    endsubroutine rproc_bounds
!***********************************************************************
    subroutine wproc_bounds(file)
!
!  Export processor boundaries to file.
!
!  22-Feb-2012/PABourdin: adapted from io_dist
!  27-nov-2020/ccyang: make the file single
!
      character(len=*), intent(in) :: file
!
      integer :: ierr
!
!  Only one process is needed.
!
      if (.not. lroot) return
!
!  Write proc[xyz]_bounds.
!
      open (lun_output, FILE=file, FORM='unformatted', IOSTAT=ierr, status='replace')
      if (ierr /= 0) call fatal_error("wproc_bounds", "Cannot open "//trim(file)//" for writing")

      write (lun_output) procx_bounds
      write (lun_output) procy_bounds
      write (lun_output) procz_bounds
      close (lun_output)
!
    endsubroutine wproc_bounds
!***********************************************************************
    subroutine input_proc_bounds_double(procx_bounds,procy_bounds,procz_bounds)
!
!   Import processor boundaries from file.in double precision
!
!   23-oct-13/MR: derived from rproc_bounds
!
      real(KIND=rkind8), dimension(0:nprocx), intent(OUT):: procx_bounds
      real(KIND=rkind8), dimension(0:nprocy), intent(OUT):: procy_bounds
      real(KIND=rkind8), dimension(0:nprocz), intent(OUT):: procz_bounds
!
      read(lun_input) procx_bounds
      read(lun_input) procy_bounds
      read(lun_input) procz_bounds
!
    endsubroutine input_proc_bounds_double
!***********************************************************************
    subroutine input_proc_bounds_single(procx_bounds,procy_bounds,procz_bounds)
!
!   Import processor boundaries from file.in single precision
!
!   23-oct-13/MR: derived from rproc_bounds
!
      real(KIND=rkind4), dimension(0:nprocx), intent(OUT):: procx_bounds
      real(KIND=rkind4), dimension(0:nprocy), intent(OUT):: procy_bounds
      real(KIND=rkind4), dimension(0:nprocz), intent(OUT):: procz_bounds
!
      read(lun_input) procx_bounds
      read(lun_input) procy_bounds
      read(lun_input) procz_bounds
!
    endsubroutine input_proc_bounds_single
!***********************************************************************
    subroutine output_ode(file)
!
!  Write ODE snapshot file with time.
!
!  08-Sep-2023/MR: coded
!     
      use FarrayManager, only: farray_retrieve_metadata_ode
      
      character (len=*) :: file
!     
      character(len=7) :: file_
      character(LEN=30), dimension(n_odevars) :: names
      integer, dimension(n_odevars) :: lengs
      integer :: num,lun
!     
      if (.not. lroot) return
!     
      if (file(1:3)=='VAR') then
        file_='ODE'//file(4:)
      else
        file_='ode.dat'
      endif
      
      lun = lun_output+20
      open(lun,FILE=trim(directory_collect)//'/'//trim(file_),FORM='unformatted')
      if (n_odevars > 0) then
        num = farray_retrieve_metadata_ode(names,lengs)
        write(lun) n_odevars,num
        write(lun) names(n_odevars-num+1:)
        write(lun) lengs(n_odevars-num+1:)
        write(lun) f_ode
        write(lun) real(t)
      endif
      close(lun)
      
      if (ip<=10) print*,'written ODE snapshot ', trim (file_)
    
    endsubroutine output_ode
!***********************************************************************
    subroutine input_ode(file)
!
!  Read ODE snapshot file with time.
!
!  08-Sep-2023/MR: coded
!
      use FarrayManager, only: farray_retrieve_metadata_ode
      use File_Io, only: file_exists
      use General, only: rtoa
      use Mpicomm, only: mpibcast

      character (len=*), intent(IN) :: file

      character (len=7) :: file_
      integer :: n_in, num_in, num
      character(LEN=30), dimension(n_odevars) :: names
      character(LEN=30), dimension(:), allocatable :: names_in
      integer, dimension(n_odevars) :: lengs
      integer, dimension(:), allocatable :: lengs_in
      real :: t_in
      integer :: lun
        
      if (lroot) then
!
        if (file(1:3)=='VAR') then
          file_='ODE'//file(4:)
        else
          file_='ode.dat'
        endif
        lun=lun_input+20
!
        if (file_exists(trim(directory_collect)//'/'//trim(file_))) then
          if (ip<=8) print*, 'read ODE snapshot', trim (file_)
          open(lun,FILE=trim(directory_collect)//'/'//trim(file_),FORM='unformatted')
          num = farray_retrieve_metadata_ode(names,lengs)
        
          read(lun) n_in, num_in
          if (n_in /= n_odevars) call fatal_error("input_ode", &
                                 "numbers of slots differ between "//trim(file)//" and 'f_ode' array")
          if (num_in /= num) call fatal_error("input_ode", &
                                  "numbers of variables differ between "//trim(file)//" and 'f_ode' array")
          if (n_in > 0) then
            allocate(lengs_in(num), names_in(num))
            read(lun) names_in
            if (any(names_in /= names(n_odevars-num+1:))) call fatal_error("input_ode","variable names differ")
            read(lun) lengs_in
            if (any(lengs_in /= lengs(n_odevars-num+1:))) call fatal_error("input_ode","variable lengths differ")
            read(lun) f_ode
          endif
        
          read(lun) t_in
          if (t_in/=real(t)) call warning("input_ode","times differ between "//trim(file_)//" and " &
              //trim(file)//": "//trim(rtoa(t_in))//"/="//trim(rtoa(real(t))))
          close(lun)
        else
          call warning('input_ode','no ODE data available')
        endif
      endif

      call mpibcast(f_ode,n_odevars)
  
    endsubroutine input_ode
!***********************************************************************
    subroutine read_profile(fname, type, a, np, lhas_ghost)
!
!  Read a profile from a file (taken from stratification, for example).
!
!  15-may-15/MR: coded as wrapper for input_profile
!                avoids use HDF5_IO in physics modules.
!
      use HDF5_IO, only: input_profile
!
      character (len=*), intent(in) :: fname
      character, intent(in) :: type
      integer, intent(in) :: np
      real, dimension(np), intent(out) :: a
      logical, optional :: lhas_ghost

      call input_profile(fname, type, a, np, lhas_ghost)

    endsubroutine read_profile
!***********************************************************************

