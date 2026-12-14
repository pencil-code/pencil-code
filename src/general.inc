! This adds functions to already existing interfaces (defined in general.f90)
! in case that communication is single precision but computation is double.
! general.f90 includes general.local.inc, which is then a copy of this file.
!
! If both precisions are equal, general.local.inc is empty.
! The Makefile takes care of both cases.
!
  interface notanumber
    module procedure notanumber_0_commbuf
    module procedure notanumber_1_commbuf
    module procedure notanumber_2_commbuf
    module procedure notanumber_3_commbuf
    module procedure notanumber_4_commbuf
    module procedure notanumber_5_commbuf
  endinterface

  interface reset_triangle
    module procedure reset_triangle_commbuf
  endinterface

  interface transpose_mn
    module procedure transpose_mn_commbuf
    module procedure transpose_mn_commbuf_def
  endinterface

  interface real_pointer_assign
    module procedure real_pointer_assign_1D_diff
    module procedure real_pointer_assign_2D_diff
    module procedure real_pointer_assign_3D_diff
    module procedure real_pointer_assign_4D_diff
  endinterface

