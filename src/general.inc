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

  interface trasnpose_mn
    module procedure transpose_mn_commbuf
    module procedure transpose_mn_commbuf_def
  endinterface
