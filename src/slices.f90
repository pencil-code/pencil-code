! $Id$
!
!  This module produces slices for animation purposes.
!
module Slices
!
! 16-nov-11/MR: I/O error handling generally introduced
!
  use Cdata
  use Messages
  use Sub, only: xlocation, zlocation, update_snaptime, read_snaptime, position
  use General, only: idiv
  use Quiet
!
  implicit none
!
  public :: wvid, wvid_prepare, setup_slices, update_slice_positions
!
  real, public :: tvid
  integer, public :: nvid
!
  private
!
  real, target, dimension(:,:), allocatable :: slice_xy,slice_xy2,slice_xy3,slice_xy4
  real, target, dimension(:,:), allocatable :: slice_xz,slice_xz2,slice_yz,slice_r
!
!  For slice_position='x' (slices through an extremum): the slices are computed on the processors
!  containing the extremum, but always written by the first processor layer in the normal direction,
!  so that the per-processor slice files keep their structure.
!  With lslice_extremum_neighbours, also the planes at -1 and +1 grid points are written
!  (xy2/xy3, xz2/xz3, yz2/yz3).
!  islice_glob(idir,k): global grid index of the plane normal to direction idir (1=x: yz planes,
!  2=y: xz planes, 3=z: xy planes) with offset k (1: 0, 2: -1, 3: +1);
!  ip_slice(idir,k): processor coordinate in direction idir of the layer containing it.
!
  integer, dimension(3,3) :: islice_glob=1, ip_slice=0
  integer, dimension(3), parameter :: slice_offsets=(/0,-1,1/)
  logical, dimension(3) :: lslice_nbrs=.false.
  logical :: lslice_pos_set=.false.
  real, target, dimension(:,:), allocatable :: recv_xy,recv_xz,recv_yz
  integer, parameter :: tag_extr_slice=7731
!
contains
!***********************************************************************
    subroutine wvid_prepare
!
!  Prepare lvideo for writing slices into video file
!  This is useful for visualization of scalar field (or one component
!  of a vector field) on the periphery of a box.
!  Can be visualized in idl using rvid_box.pro
!
!  20-oct-97/axel: coded
!  08-oct-02/tony: increased size of file to handle datadir//'/tvid.dat'
!  13-nov-02/axel: added more fields
!  18-mar-03/axel: added dust velocity
!
      logical, save :: lfirst_call=.true.
      character (len=fnlen) :: file
      real :: tvid_write
      real :: t_trigger
!
!  Output vid-data in 'dvid' time intervals
!
      file = trim(datadir)//'/tvid.dat'
      if (lfirst_call) then
        call read_snaptime(file,tvid,nvid,dvid,t)
        tvid_write=tvid
        lfirst_call=.false.
      endif
!
!  This routine sets lvideo=T whenever its time to write a slice
!
      select case (trigger_vid)
        case ('ascale')
          t_trigger=ascale
        case ('redshift')
          t_trigger=1./ascale-1.
        case ('tphys')
          t_trigger=tphys
        case ('code_time')
          t_trigger=real(t)
        case default
          call fatal_error('wvid_prepare','no such trigger_vid='//trim(trigger_vid))
      end select
      call update_snaptime(file,tvid,nvid,dvid,real(t_trigger,kind=rkind8),lvideo)
!
!  output quantity: time or something else (e.g., ascale)
!
      if (.not. lfirst_call) then
        tvid_write=t_trigger
      endif
!
!  Save current time so that the time that is written out in
!  output_slice() is not from the next time step
!
      if (lvideo) tslice = tvid_write
!
    endsubroutine wvid_prepare
!***********************************************************************
    subroutine wvid(f,lbefore_ts)
!
!  Write slices for animation of scalar field
!  (or one component of a vector field) on the perifery of a box.
!  Can be visualized in idl using rvid_box.pro.
!
!  If lbefore_ts=.false. (default), call all get_slices_* subroutines.
!  If lbefore_ts=.true., call all get_fslices_* subroutines.
!
!  13-nov-02/axel: added more fields
!  22-sep-07/axel: changed Xy to xy2, to be compatible with Mac
!  28-oct-18/PABourdin: moved output to IO modules 'output_slice'
!  09-Oct-2026/Kishore: added lbefore_ts flag
!
      use General,         only: itoa, loptest
      use IO,              only: output_slice
      use Slices_methods,  only: assign_slices_scal
      use Chemistry,       only: get_slices_chemistry, get_fslices_chemistry
      use Chiral,          only: get_slices_chiral, get_fslices_chiral
      use Cosmicray,       only: get_slices_cosmicray, get_fslices_cosmicray
      use Density,         only: get_slices_density, get_fslices_density, &
                                 get_slices_pressure, get_fslices_pressure
      use Dustdensity,     only: get_slices_dustdensity, get_fslices_dustdensity
      use Dustvelocity,    only: get_slices_dustvelocity, get_fslices_dustvelocity
      use EquationOfState, only: get_slices_eos, get_fslices_eos
      use Energy,          only: get_slices_energy, get_fslices_energy
      use Heatflux,        only: get_slices_heatflux, get_fslices_heatflux
      use Hydro,           only: get_slices_hydro, get_fslices_hydro
      use Interstellar,    only: get_slices_interstellar, get_fslices_interstellar
      use Magnetic,        only: get_slices_magnetic, get_fslices_magnetic
      use Particles_main,  only: get_slices_particles, get_fslices_particles
      use Pscalar,         only: get_slices_pscalar, get_fslices_pscalar
      use Radiation,       only: get_slices_radiation, get_fslices_radiation
      use Shock,           only: get_slices_shock, get_fslices_shock
      use Special,         only: get_slices_special, get_fslices_special
      use Testfield,       only: get_slices_testfield, get_fslices_testfield
      use Testflow,        only: get_slices_testflow, get_fslices_testflow
      use Testscalar,      only: get_slices_testscalar, get_fslices_testscalar
      use Training,        only: get_slices_training, get_fslices_training
      use Mpicomm,         only: mpiwtime
!
      real, contiguous, dimension(:,:,:,:), intent(IN) :: f
      logical, optional, intent(in) :: lbefore_ts
!
      logical :: lfslices
      integer :: inamev
      type (slice_data) :: slices
      character (LEN=len(cnamev)) :: sname
      real :: time1
!
      lfslices = loptest(lbefore_ts,.false.)
!
!  Slices through an extremum: make sure positions are set (e.g. in start.x).
!
      if (slice_position=='x' .and. .not.lslice_pos_set) call update_slice_positions
!
      slices%index=0
!
!  Loop over slices.
!
      inamev=1
      if (ip<=12.and.lroot) time1=real(mpiwtime())
      do while (inamev <= nnamev)
!
        if (trim(cformv(inamev))=='') then
          inamev=inamev+1
          cycle           ! skip undefined slices
        endif

        sname=trim(cnamev(inamev))

        slices%name=sname
!       NOTE: slice_xy etc. don't actually seem to be used anywhere!
        call assign_slices_scal(slices,slice_xy,slice_xz,slice_yz,slice_xy2,slice_xy3,slice_xy4,slice_xz2)
        if (lwrite_slice_r) slices%r => slice_r   ! no interpolation
        slices%ready=.false.
!
!  Get slice information from the modules.
!
        if (lfslices) then
          if (lchemistry)    call get_fslices_chemistry   (f,slices)
          if (lchiral)       call get_fslices_chiral      (f,slices)
          if (lcosmicray)    call get_fslices_cosmicray   (f,slices)
          if (ldensity .or. lanelastic) &
                             call get_fslices_density     (f,slices)
          if (lanelastic)    call get_fslices_pressure    (f,slices)
          if (ldustdensity)  call get_fslices_dustdensity (f,slices)
          if (ldustvelocity) call get_fslices_dustvelocity(f,slices)
          if (lenergy)       call get_fslices_energy      (f,slices)
          if (leos)          call get_fslices_eos         (f,slices)
          if (lheatflux)     call get_fslices_heatflux    (f,slices)
          if (lhydro.or.lhydro_kinematic) &
                             call get_fslices_hydro       (f,slices)
          if (linterstellar) call get_fslices_interstellar(f,slices)
          if (lmagnetic)     call get_fslices_magnetic    (f,slices)
          if (lparticles)    call get_fslices_particles   (f,slices)
          if (lpscalar)      call get_fslices_pscalar     (f,slices)
          if (lradiation)    call get_fslices_radiation   (f,slices)
          if (lshock)        call get_fslices_shock       (f,slices)
          if (lspecial)      call get_fslices_special     (f,slices)
          if (ltestfield)    call get_fslices_testfield   (f,slices)
          if (ltestflow)     call get_fslices_testflow    (f,slices)
          if (ltestscalar)   call get_fslices_testscalar  (f,slices)
          if (ltraining)     call get_fslices_training    (f,slices)
        else
          if (lchemistry)    call get_slices_chemistry   (f,slices)
          if (lchiral)       call get_slices_chiral      (f,slices)
          if (lcosmicray)    call get_slices_cosmicray   (f,slices)
          if (ldensity .or. lanelastic) &
                             call get_slices_density     (f,slices)
          if (lanelastic)    call get_slices_pressure    (f,slices)
          if (ldustdensity)  call get_slices_dustdensity (f,slices)
          if (ldustvelocity) call get_slices_dustvelocity(f,slices)
          if (lenergy)       call get_slices_energy      (f,slices)
          if (leos)          call get_slices_eos         (f,slices)
          if (lheatflux)     call get_slices_heatflux    (f,slices)
          if (lhydro.or.lhydro_kinematic) &
                             call get_slices_hydro       (f,slices)
          if (linterstellar) call get_slices_interstellar(f,slices)
          if (lmagnetic)     call get_slices_magnetic    (f,slices)
          if (lparticles)    call get_slices_particles   (f,slices)
          if (lpscalar)      call get_slices_pscalar     (f,slices)
          if (lradiation)    call get_slices_radiation   (f,slices)
          if (lshock)        call get_slices_shock       (f,slices)
          if (lspecial)      call get_slices_special     (f,slices)
          if (ltestfield)    call get_slices_testfield   (f,slices)
          if (ltestflow)     call get_slices_testflow    (f,slices)
          if (ltestscalar)   call get_slices_testscalar  (f,slices)
          if (ltraining)     call get_slices_training    (f,slices)
        endif
!
!  Slice, or component of slice, ready for saving.
!
        if (slices%ready) then
          if (slices%index==0) then    ! If this wasn't a multi slice...
            inamev=inamev+1
          else
            sname=trim(sname)//trim(itoa(slices%index))
          endif
          if (slice_position=='x') then
            call output_extremum_slice(tslice, sname, 'yz' , slices%yz )
            call output_extremum_slice(tslice, sname, 'yz2', slices%yz2)
            call output_extremum_slice(tslice, sname, 'yz3', slices%yz3)
            call output_extremum_slice(tslice, sname, 'xz' , slices%xz )
            call output_extremum_slice(tslice, sname, 'xz2', slices%xz2)
            call output_extremum_slice(tslice, sname, 'xz3', slices%xz3)
            call output_extremum_slice(tslice, sname, 'xy' , slices%xy )
            call output_extremum_slice(tslice, sname, 'xy2', slices%xy2)
            call output_extremum_slice(tslice, sname, 'xy3', slices%xy3)
          else
            call output_slice(lwrite_slice_yz , tslice, sname, 'yz',  x(ix_loc), ix, slices%yz)
            call output_slice(lwrite_slice_xz , tslice, sname, 'xz',  y(iy_loc), iy, slices%xz)
            call output_slice(lwrite_slice_xy , tslice, sname, 'xy',  z(iz_loc), iz, slices%xy)
            call output_slice(lwrite_slice_xz2, tslice, sname, 'xz2', y(iy2_loc), iy2, slices%xz2)
            call output_slice(lwrite_slice_xy2, tslice, sname, 'xy2', z(iz2_loc), iz2, slices%xy2)
            call output_slice(lwrite_slice_xy3, tslice, sname, 'xy3', z(iz3_loc), iz3, slices%xy3)
            call output_slice(lwrite_slice_xy4, tslice, sname, 'xy4', z(iz4_loc), iz4, slices%xy4)
            call output_slice(lwrite_slice_xz3, tslice, sname, 'xz3', y(iy3_loc), iy3, slices%xz3)
            call output_slice(lwrite_slice_yz2, tslice, sname, 'yz2', x(ix2_loc), ix2, slices%yz2)
            call output_slice(lwrite_slice_yz3, tslice, sname, 'yz3', x(ix3_loc), ix3, slices%yz3)
          endif
          call output_slice(lwrite_slice_r  , tslice, sname, 'r',   r_rslice, 0, slices%r)
        else
          if (slices%index/=0) slices%index=0
          inamev=inamev+1
        endif
      enddo
      if (ip<=12.and.lroot) print*,'wvid: written slices in ',mpiwtime()-time1,' seconds'
!
    endsubroutine wvid
!***********************************************************************
    subroutine setup_slices
!
!  Determine slice positions and whether slices are to be written on this
!  processor.
!
!  29-may-06/tobi: wrapped code from param_io.f90 into this subroutine
!  21-apr-15/MR: corrected i[xyz]_loc determination, see subroutine position
!
!  set slice position. The default for slice_position is 'p' for periphery,
!  although setting ix, iy, iz, iz2 by hand will overwrite this.
!  If slice_position is not 'p', then ix, iy, iz, iz2 are overwritten.
!
      use Slices_methods, only: alloc_slice_buffers, alloc_rslice, prep_rslice
      use General, only: itoa
      use IO, only: output_slice_position
      use Mpicomm, only: set_rslice_communicator
    
      character(LEN=80) :: text, datastr

      lwrite_slice_xy=.false. 
      lwrite_slice_xz=.false. 
      lwrite_slice_yz=.false. 
      lwrite_slice_xy2=.false.
      lwrite_slice_xy3=.false.
      lwrite_slice_xy4=.false.
      lwrite_slice_xz2=.false.
      lwrite_slice_xz3=.false.
      lwrite_slice_yz2=.false.
      lwrite_slice_yz3=.false.
      lwrite_slice_r=.false.

      if (slice_position=='p' .or. slice_position=='S') then

        lwrite_slice_xy2=llast_proc_z; if (lwrite_slice_xy2)iz2_loc=n2
        lwrite_slice_xy=lfirst_proc_z; if (lwrite_slice_xy) iz_loc=n1
        lwrite_slice_xz=lfirst_proc_y; if (lwrite_slice_xz) iy_loc=m1
        lwrite_slice_yz=lfirst_proc_x; if (lwrite_slice_yz) ix_loc=l1
!
!  slice position in middle of the box in dependence of nprocy,nprocz
!  second horizontal slice is the uppermost layer
!
      elseif (slice_position=='m') then
!
!  xy2 is top layer as default.
!  Please set iz2 in run.in to select a different layer
!  where nghost+1 <= iz2 <= mzgrid-nghost
!
        lwrite_slice_yz=(ipx==idiv(nprocx,2))
        if (lwrite_slice_yz) then
          if (mod(nprocx,2)==0) then; ix_loc=l1; else; ix_loc=(l1+l2)/2; endif
        endif
        lwrite_slice_xz=(ipy==idiv(nprocy,2))
        if (lwrite_slice_xz) then
          if (mod(nprocy,2)==0) then; iy_loc=m1; else; iy_loc=(m1+m2)/2; endif
        endif
        lwrite_slice_xy=(ipz==idiv(nprocz,2))
        if (lwrite_slice_xy) then
          if (mod(nprocz,2)==0) then; iz_loc=n1; else; iz_loc=(n1+n2)/2; endif
        endif
        lwrite_slice_xy2=llast_proc_z; if (lwrite_slice_xy2) iz2_loc=n2
!
!  slice positions for spherical coordinates
!  w is for "wedges" since the outputs are
!  the midplane (rphi,theta=y(mpoint)) and four
!  wedges in rtheta (xy)
!
      elseif (slice_position=='w') then

        if (nprocx>1) call warning('setup_slice', &
            'slice_position=w may be wrong for nprocx>1')
        !midplane slices
        !ix_loc=nxgrid/2+nghost
        iy = idiv(nygrid,2)+nghost           !MR: nghost not tb added!
        !meridional wedges, at 4 different
        !equally spaced azimuthal locations
        iz =  0*idiv(nzgrid,4)+1+nghost
        iz2=  1*idiv(nzgrid,4)+1+nghost
        iz3=  2*idiv(nzgrid,4)+1+nghost
        iz4=  3*idiv(nzgrid,4)+1+nghost
        ix_loc=0; iy_loc=0
!
!  Another slice position for spherical coordinates
!  s is for "surface" meaning theta-phi sections
!  keep iz_loc=n1, corresponding to a meridional slice on n=n1.
!
      elseif (slice_position=='s') then

        if (nprocx>1) call warning('setup_slice', &
            'slice_position=s may be wrong for nprocx>1')

        call xlocation(xtop_slice,ix_loc,lwrite_slice_yz)
        lwrite_slice_xy2=(ipz==idiv(nprocz,4)); if (lwrite_slice_xy2) iz2_loc=n2
        lwrite_slice_xy=lfirst_proc_z; if (lwrite_slice_xy) iz_loc=n1
        lwrite_slice_xz=.false.; iy_loc=0
!
! Another slice position for spherical coordinates, for global disks with
! buffer zones. It will read the midplane (xz2), and three other surfaces:
! the theta-phi wall at constant radius (yz); the meridional plane at constant
! azimuth (xy); and the upper "lid", a radius-azimuth surface at constant
! theta, in the upper disk (xz). Both xy and yz are taken 10 grid cells away from
! the beginning of the grid. This is to avoid the boundary.
!
      elseif (slice_position=='d') then

        lwrite_slice_xy=lfirst_proc_z; if (lwrite_slice_xy) iz_loc=n1
        lwrite_slice_xz=lfirst_proc_y; if (lwrite_slice_xz) iy_loc=min(m1+10,m2)
        lwrite_slice_yz=lfirst_proc_x; if (lwrite_slice_yz) ix_loc=min(l1+10,l2)
        lwrite_slice_xz2=(ipy==idiv(nprocy,2))
        if (lwrite_slice_xz2) then
          if (mod(nprocy,2)==0) then; iy2_loc=m1; else; iy2_loc=(m1+m2)/2; endif
        endif
!
!  later we may also want to write other slices
!
        !call xlocation(xtop_slice,ix2_loc,lwrite_slice_yz2)
        !call ylocation(ytop_slice,iy2_loc,lwrite_slice_xz2)
!
!  slice position when the first meshpoint in z is the equator (sphere)
!  For one z-processor, iz remains n1, but iz2 is set to the middle.
!
!  TH: A certain processor layout is implied here
!
      elseif (slice_position=='e') then

        if (nprocx>1) call warning('setup_slice', &
            'slice_position=e may be wrong for nprocx>1')

        lwrite_slice_xy=lfirst_proc_z; if (lwrite_slice_xy) iz_loc=n1
        lwrite_slice_yz=(ipx==idiv(nprocx,2)); if (lwrite_slice_yz) ix_loc=(l1+l2)/2

        lwrite_slice_xy2=(ipz==idiv(nprocz,4))
        if (lwrite_slice_xy2) then
          if (nprocz==1) then
            iz2_loc=(n1+n2)/2   !MR: not iz2_loc=(iz+n2)/2!  
          else
            iz2_loc=n2
          endif
        endif

        lwrite_slice_xz=(ipy==idiv(nprocy,2))
        if (lwrite_slice_xz) then
          if (nprocy==1) then
            iy_loc=(m1+m2)/2
          else
            iy_loc=m1
          endif
        endif
!
!  slice position similar to periphery (p), but the two z positions
!  can now be given in terms of z (zbot_slice, ztop_slice).
!
      elseif (slice_position=='c') then

        call zlocation(zbot_slice,iz_loc,lwrite_slice_xy)
        call zlocation(ztop_slice,iz2_loc,lwrite_slice_xy2)
        lwrite_slice_xz=lfirst_proc_y; if (lwrite_slice_xz) iy_loc=m1
        lwrite_slice_yz=lfirst_proc_x; if (lwrite_slice_yz) ix_loc=l1
!
!  periphery of the box, but the other way around
!
      elseif (slice_position=='x') then
!
!  Slices through the location of an extremum, see update_slice_positions.
!  Here, the writing processors are set as for 'p' (first layer in the normal direction);
!  the positions written to slice_position.dat are just placeholders, as the actual ones
!  are stored with each slice record.
!
        if (slice_extremum=='') call fatal_error('setup_slices', &
            'slice_position="x" needs slice_extremum, e.g. slice_extremum="ssmax"')
        lwrite_slice_xy=lfirst_proc_z; if (lwrite_slice_xy) iz_loc=n1
        lwrite_slice_xz=lfirst_proc_y; if (lwrite_slice_xz) iy_loc=m1
        lwrite_slice_yz=lfirst_proc_x; if (lwrite_slice_yz) ix_loc=l1
!
!  Neighbouring planes at -1/+1 grid points, only in active directions.
!
        lslice_nbrs = lslice_extremum_neighbours .and. (/nxgrid,nygrid,nzgrid/)>1
        if (lslice_nbrs(3)) then
          lwrite_slice_xy2=lfirst_proc_z; lwrite_slice_xy3=lfirst_proc_z; iz2_loc=n1; iz3_loc=n1
        endif
        if (lslice_nbrs(2)) then
          lwrite_slice_xz2=lfirst_proc_y; lwrite_slice_xz3=lfirst_proc_y; iy2_loc=m1; iy3_loc=m1
        endif
        if (lslice_nbrs(1)) then
          lwrite_slice_yz2=lfirst_proc_x; lwrite_slice_yz3=lfirst_proc_x; ix2_loc=l1; ix3_loc=l1
        endif
!
      elseif (slice_position=='q') then

        lwrite_slice_xy2=lfirst_proc_z; if (lwrite_slice_xy2) iz2_loc=n1
        lwrite_slice_xy=llast_proc_z; if (lwrite_slice_xy) iz_loc=n2
        lwrite_slice_xz=llast_proc_y; if (lwrite_slice_xz) iy_loc=m2
        lwrite_slice_yz=llast_proc_x; if (lwrite_slice_yz) ix_loc=l2

      else
        if (lroot) &
          call fatal_error('setup_slices', &
                           'No such value for slice_position: '//slice_position)
      endif
!
!  Spherical admits only position 'w', 's', or 'd'. Break if this is not met.
!  Also, turn extra r-theta slices to false in case of
!  non-spherical coordinates
!
      if (slice_position/='w'.and.slice_position/='s'.and.slice_position/='x') then
        lwrite_slice_xy3=.false.
        lwrite_slice_xy4=.false.
      endif
      if (slice_position/='d'.and.slice_position/='x') then
        lwrite_slice_xz2=.false.
      endif
!
!  Overwrite slice positions if any ix,iy,iz,iz2,iz3,iz4 is greater then zero
!  position sets lwrite_slice_* according to whether or not the executing proc 
!  contributes to the slice data
!
      if (slice_position=='x') then
        lwrite_slice_xy4=.false.
      else
        call position(ix,ipx,nx,ix_loc,lwrite_slice_yz)
        call position(ix2,ipx,nx,ix2_loc,lwrite_slice_yz2)
        call position(ix3,ipx,nx,ix3_loc,lwrite_slice_yz3)
        call position(iy3,ipy,ny,iy3_loc,lwrite_slice_xz3)
        call position(iy,ipy,ny,iy_loc,lwrite_slice_xz)
        call position(iy2,ipy,ny,iy2_loc,lwrite_slice_xz2)
        call position(iz,ipz,nz,iz_loc,lwrite_slice_xy)
        call position(iz2,ipz,nz,iz2_loc,lwrite_slice_xy2)
        call position(iz3,ipz,nz,iz3_loc,lwrite_slice_xy3)
        call position(iz4,ipz,nz,iz4_loc,lwrite_slice_xy4)
      endif
!
!  Slices for star-in-box runs.
!
      lwrite_slice_r = (r_rslice>0.) .and. (nth_rslice>0) .and. (nph_rslice>0)
      if (lwrite_slice_r) then
        if (.not.lcartesian_coords) then
          call warning('setup_slices','r-slices only meaningful in Cartesian runs')
          lwrite_slice_r=.false.
        elseif (r_rslice>min(xyz1(1),-xyz0(1)) .or. r_rslice>min(xyz1(2),-xyz0(2)) &
                                               .or. r_rslice>min(xyz1(3),-xyz0(3)) ) then
          call warning('setup_slices','rslice partially outside box')
          lwrite_slice_r=.false.
        elseif (dimensionality<3) then
          call warning('setup_slices','r-slices only meaningful in 3D- runs')
          lwrite_slice_r=.false.
        elseif (any(.not.lequidist)) then
          call not_implemented('setup_slices','r-slices in non-equidistannt grids')
        elseif (nprocx>1.and.mod(nprocx,2)/=0 .or. nprocy>1.and.mod(nprocy,2)/=0) then
          call not_implemented('setup_slices','r-slices for odd nprocx or nprocy')
        else
          call prep_rslice
          call set_rslice_communicator
        endif
      endif

      if (.not.lactive_dimension(3)) then
        lwrite_slice_xy2=.false.; lwrite_slice_xy3=.false.; lwrite_slice_xy4=.false.
        iz2_loc=1; iz3_loc=1; iz4_loc=1
      endif 

      if (.not.lactive_dimension(2)) then
        lwrite_slice_xz2=.false.; iy2_loc=1
        lwrite_slice_xz3=.false.; iy3_loc=1
      endif

      if (.not.lactive_dimension(1)) then
        lwrite_slice_yz2=.false.; ix2_loc=1
        lwrite_slice_yz3=.false.; ix3_loc=1
      endif

      call output_slice_position
!
      if (lroot.and.dvid>0.) then  !MR: tbdone: write global position from all procs

        write (*,*)'setup_slices: slice_position = '//slice_position
        text=''; datastr=''
        if (lwrite_slice_yz) then
          text='ix_loc,'; datastr=itoa(ix_loc)
        endif
        if (lwrite_slice_xz) then
          text=trim(text)//'iy_loc,'; datastr=trim(datastr)//' '//itoa(iy_loc)
        endif
        if (lwrite_slice_xy) then
          text=trim(text)//'iz_loc,'; datastr=trim(datastr)//' '//itoa(iz_loc)
        endif
        if (lwrite_slice_xy2) then
          text=trim(text)//'iz2_loc,'; datastr=trim(datastr)//' '//itoa(iz2_loc)
        endif
        if (lwrite_slice_xy3) then
          text=trim(text)//'iz3_loc,'; datastr=trim(datastr)//' '//itoa(iz3_loc)
        endif
        if (lwrite_slice_xy4) then
          text=trim(text)//'iz4_loc,'; datastr=trim(datastr)//' '//itoa(iz4_loc)
        endif
        if (lwrite_slice_xz2) then
          text=trim(text)//'iy2_loc,'; datastr=trim(datastr)//' '//itoa(iy2_loc)
        endif
        if (lwrite_slice_xz3) then
          text=trim(text)//'iy3_loc,'; datastr=trim(datastr)//' '//itoa(iy3_loc)
        endif
        if (lwrite_slice_yz2) then
          text=trim(text)//'ix2_loc,'; datastr=trim(datastr)//' '//itoa(ix2_loc)
        endif
        if (lwrite_slice_yz3) then
          text=trim(text)//'ix3_loc,'; datastr=trim(datastr)//' '//itoa(ix3_loc)
        endif
        write (*,*) 'setup_slices: '//trim(text)//' (video files) = '//datastr
      endif
!
      if (slice_position=='x') then
!
!  Any processor may have to compute the slices: let all of them allocate slice buffers
!  (also in the modules, which is why the flags are adjusted only by update_slice_positions).
!
        lwrite_slice_xy=.true.; lwrite_slice_xz=.true.; lwrite_slice_yz=.true.
        if (lslice_nbrs(3)) then; lwrite_slice_xy2=.true.; lwrite_slice_xy3=.true.; endif
        if (lslice_nbrs(2)) then; lwrite_slice_xz2=.true.; lwrite_slice_xz3=.true.; endif
        if (lslice_nbrs(1)) then; lwrite_slice_yz2=.true.; lwrite_slice_yz3=.true.; endif
        if (lfirst_proc_z.and..not.allocated(recv_xy)) allocate(recv_xy(nx,ny))
        if (lfirst_proc_y.and..not.allocated(recv_xz)) allocate(recv_xz(nx,nz))
        if (lfirst_proc_x.and..not.allocated(recv_yz)) allocate(recv_yz(ny,nz))
        if (lroot.and.dvid>0.) write (*,*) 'setup_slices: slices follow the extremum of '//trim(slice_extremum)
      endif
!
      call alloc_slice_buffers(slice_xy,slice_xz,slice_yz,slice_xy2,slice_xy3,slice_xy4,slice_xz2)
      if (lwrite_slice_r .and. .not.allocated(slice_r)) call alloc_rslice(slice_r)

    endsubroutine setup_slices
!***********************************************************************
    subroutine update_slice_positions
!
!  For slice_position='x': let the xy, xz and yz slices pass through the latest known location
!  of the extremum slice_extremum, as tracked in the time series (needs <name>loc in print.in),
!  and with lslice_extremum_neighbours the planes xy2/xy3, xz2/xz3, yz2/yz3 at -1/+1 grid points.
!  Before the first diagnostic output the box center is used. Called on all processors when
!  lvideo has been set, i.e., before the slices of the present step are computed. Hence the
!  location is the one from the last diagnostic output, possibly lagging by up to it1 steps.
!
!  01-dec-26/Claude: coded
!
      use Mpicomm, only: mpibcast_int
!
      integer, dimension(3) :: gind, ngrid, nloc
      integer :: idir, k
!
      if (slice_position/='x') return
!
      gind=islice_extremum            ! valid only on root
      call mpibcast_int(gind,3)
      if (any(gind<1)) gind=(/nxgrid/2+1,nygrid/2+1,nzgrid/2+1/)
!
!  Global indices of the planes (neighbours clamped to the domain) and processor layers containing them.
!
      ngrid=(/nxgrid,nygrid,nzgrid/); nloc=(/nx,ny,nz/)
      do idir=1,3
        do k=1,3
          islice_glob(idir,k)=min(max(gind(idir)+slice_offsets(k),1),ngrid(idir))
          ip_slice(idir,k)=(islice_glob(idir,k)-1)/nloc(idir)
        enddo
      enddo
!
!  Flags determine which processors compute the slices; local indices include ghost zones.
!
      lwrite_slice_yz = ipx==ip_slice(1,1); ix_loc = loc_index(1,1)
      lwrite_slice_xz = ipy==ip_slice(2,1); iy_loc = loc_index(2,1)
      lwrite_slice_xy = ipz==ip_slice(3,1); iz_loc = loc_index(3,1)
      if (lslice_nbrs(1)) then
        lwrite_slice_yz2 = ipx==ip_slice(1,2); ix2_loc = loc_index(1,2)
        lwrite_slice_yz3 = ipx==ip_slice(1,3); ix3_loc = loc_index(1,3)
      endif
      if (lslice_nbrs(2)) then
        lwrite_slice_xz2 = ipy==ip_slice(2,2); iy2_loc = loc_index(2,2)
        lwrite_slice_xz3 = ipy==ip_slice(2,3); iy3_loc = loc_index(2,3)
      endif
      if (lslice_nbrs(3)) then
        lwrite_slice_xy2 = ipz==ip_slice(3,2); iz2_loc = loc_index(3,2)
        lwrite_slice_xy3 = ipz==ip_slice(3,3); iz3_loc = loc_index(3,3)
      endif
      lslice_pos_set=.true.
!
      contains
!
        integer function loc_index(idir,k)
!
          integer, intent(in) :: idir,k
          integer, dimension(3) :: offs
!
          offs=(/l1,m1,n1/)-1
          loc_index=islice_glob(idir,k)-ip_slice(idir,k)*nloc(idir)+offs(idir)
!
        endfunction loc_index
!
    endsubroutine update_slice_positions
!***********************************************************************
    subroutine output_extremum_slice(time, sname, suffix, data)
!
!  For slice_position='x': send the slice (suffix xy, xy2, xy3, xz, ..., yz3) from the processor
!  layer which computed it to the first layer in the normal direction and write it there, together
!  with the global coordinate of the slice and its global grid index.
!
!  01-dec-26/Claude: coded
!
      use General, only: find_proc
      use IO, only: output_slice
      use Mpicomm, only: mpisend_real, mpirecv_real
!
      real, intent(in) :: time
      character(len=*), intent(in) :: sname, suffix
      real, dimension(:,:), pointer :: data
!
      real, dimension(:,:), pointer :: outdata
      logical :: lsource, ldest
      integer :: src, dest, n1d, n2d, igrid, idir, k
      real :: pos, flag
!
!  Normal direction and offset (1: 0, 2: -1, 3: +1) of the plane.
!
      select case (suffix(1:2))
      case ('yz'); idir=1
      case ('xz'); idir=2
      case ('xy'); idir=3
      case default
        call fatal_error('output_extremum_slice','unknown slice '//trim(suffix))
      endselect
      k=1
      if (len_trim(suffix)==3) k=ichar(suffix(3:3))-ichar('0')
      if (k<1.or.k>3) call fatal_error('output_extremum_slice','unknown slice '//trim(suffix))
      if (k>1.and..not.lslice_nbrs(idir)) return
!
      igrid=islice_glob(idir,k)
      select case (idir)
      case (1)
        lsource=lwrite_slice_yz
        if (k==2) lsource=lwrite_slice_yz2
        if (k==3) lsource=lwrite_slice_yz3
        ldest=lfirst_proc_x
        src=find_proc(ip_slice(1,k),ipy,ipz); dest=find_proc(0,ipy,ipz)
        n1d=ny; n2d=nz; pos=xgrid(igrid)
        outdata=>recv_yz
      case (2)
        lsource=lwrite_slice_xz
        if (k==2) lsource=lwrite_slice_xz2
        if (k==3) lsource=lwrite_slice_xz3
        ldest=lfirst_proc_y
        src=find_proc(ipx,ip_slice(2,k),ipz); dest=find_proc(ipx,0,ipz)
        n1d=nx; n2d=nz; pos=ygrid(igrid)
        outdata=>recv_xz
      case (3)
        lsource=lwrite_slice_xy
        if (k==2) lsource=lwrite_slice_xy2
        if (k==3) lsource=lwrite_slice_xy3
        ldest=lfirst_proc_z
        src=find_proc(ipx,ipy,ip_slice(3,k)); dest=find_proc(ipx,ipy,0)
        n1d=nx; n2d=ny; pos=zgrid(igrid)
        outdata=>recv_xy
      endselect
!
      if (src==dest) then
        if (ldest) call output_slice(.true., time, sname, suffix, pos, igrid, data)
      else
!
!  First tell the destination whether there is a slice at all (flag sent as real).
!
        if (lsource) then
          flag=0.; if (associated(data)) flag=1.
          call mpisend_real(flag,dest,tag_extr_slice)
          if (flag>0.) call mpisend_real(data,(/n1d,n2d/),dest,tag_extr_slice+1)
        elseif (ldest) then
          call mpirecv_real(flag,src,tag_extr_slice)
          if (flag>0.) then
            call mpirecv_real(outdata,(/n1d,n2d/),src,tag_extr_slice+1)
            call output_slice(.true., time, sname, suffix, pos, igrid, outdata)
          endif
        endif
      endif
!
    endsubroutine output_extremum_slice
!***********************************************************************
!TP: on comment since not used (to suppress compiler warnings)
!    subroutine prep_xy_slice(izloc)
!
!      use General, only: indgen
!
!      integer, intent(IN) :: izloc
!
!      real, dimension(nygrid/2) :: yloc
!      !real, dimension(nygrid/2,1) :: thphprime
!
!      call keep_compiler_quiet(izloc)
!      if (ipz<=nprocz/3) then
!!
!! Line trough Southern cap
!!
!        yloc=xyz1(2)+indgen(nygrid/2)*dy
!
!        !call yy_transform_strip_other(yloc,(/z(izloc)/),thphprime)
!        !nok=prep_interp(thphprime,intcoeffs)
!
!      elseif (ipz>=2*nprocz/3) then
!!
!! Line trough Nouthern cap
!!
!        yloc=xyz0(2)-(nygrid/2+1-indgen(nygrid/2))*dy 
!
!        !call yy_transform_strip_other(yloc,(/z(izloc)/),thphprime)
!        !nok=prep_interp(thphprime,intcoeffs,iyinyang_intpol_type,thrange_cap)
!
!      endif 
!
!    endsubroutine prep_xy_slice
!***********************************************************************
endmodule Slices
