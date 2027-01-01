// Grid coarsening in z (phi) near the poles in spherical coordinates (lcoarse, ncoarse>1 in start.in).
//
// In the coarsened rows (y index m with nphis(m)>1) only every nphis(m)-th point in z belongs to the
// coarse grid. As on the CPU (equ.f90, grid.f90), z derivatives at the coarse-grid points use the
// coarse-grid neighbors (hooks AC_COARSE_Z_* in stdlib/general_derivs.h), the remaining points are kept
// unchanged by the time integration (AC_RK_SKIP_POINT in stdlib/optimized_integrators.h), do not
// contribute to the timestep, and are interpolated from the coarse grid before each substep (kernel
// coarse_z_interp in Astaroth's stdlib/coarse_z_interp.h). The lookup tables coarse_zinds, coarse_ipol_inds
// and coarse_ipol_ws are set up
// in grid.f90 (coarse_gpu_tables). For nprocz=1 they refer only to interior points (periodic remap), for
// nprocz>1 also to the z halos, which in the coarsened rows hold the neighboring coarse-grid points
// (Astaroth's halo exchange with AC_coarse_z_ncoarse).

// Index into the 1-based (in m and n-nghost) Fortran tables.
#define PC_COARSE_TABLE(table,k) table[k][AC_m__mod__cdata-1][AC_n__mod__cdata-NGHOST-1]

// NB: the test is formulated with nphis1 (<1 iff nphis>1) on purpose. Astaroth's kernel analysis, which
// decides which gmem arrays are uploaded, executes the kernels with all gmem arrays reading 0. With
// nphis(m)>1 the coarse branches would never be taken there, so nphis1, coarse_ipol_inds and
// coarse_ipol_ws would be considered unused, not be uploaded and read as 0 on the device.
pc_coarse_row()
{
	return AC_lcoarse__mod__cdata
	       && vertexIdx.z >= NGHOST && vertexIdx.z < NGHOST+AC_nz
	       && vertexIdx.y >= 0 && vertexIdx.y < AC_my
	       && AC_nphis1__mod__cdata[AC_m__mod__cdata-1] < 1.0
}
// Point of a coarsened row belonging to the coarse grid.
pc_coarse_z_point()
{
	return pc_coarse_row() && PC_COARSE_TABLE(AC_coarse_zinds__mod__cdata,NGHOST) > 0
}
// Point of a coarsened row not belonging to the coarse grid.
pc_coarse_skip_point()
{
	return pc_coarse_row() && PC_COARSE_TABLE(AC_coarse_zinds__mod__cdata,NGHOST) == 0
}
// Row whose mixed y-z derivatives reach coarsened rows (mxhalo in grid.f90: the coarsened rows and NGHOST
// rows on either side, possibly on a processor without coarsened rows), at a point which is evolved (not a
// point of a coarsened row outside the coarse grid). There deryz uses the z indices of coarse_zinds of the
// current row also in the rows y+-j (hook AC_COARSE_Z_CROSS_ROW in stdlib/general_derivs.h); for nprocz=1
// they are periodically remapped into the interior, where the rows y+-j hold the values at these z positions.
pc_coarse_cross_row()
{
	return AC_ncoarse__mod__cdata > 1
	       && vertexIdx.z >= NGHOST && vertexIdx.z < NGHOST+AC_nz
	       && AC_m__mod__cdata >= AC_mxhalo__mod__cdata[0] && AC_m__mod__cdata <= AC_mxhalo__mod__cdata[1]
	       && PC_COARSE_TABLE(AC_coarse_zinds__mod__cdata,NGHOST) > 0
}

// Interpolation at the points of the coarsened rows which do not belong to the coarse grid (as
// coarsegrid_interp in grid.f90): indices and weights for the kernel coarse_z_interp in Astaroth's
// stdlib/coarse_z_interp.h (hooks AC_COARSE_Z_IPOL_* in preamble.h). The kernel is launched directly in
// substepGPU (gpu_astaroth.cc) after a halo exchange and the boundary conditions, before each substep.
// Outside the interior (z halos) the table index is clamped; the weights there are not used.
pc_coarse_kz()
{
	const bool interior = vertexIdx.z >= NGHOST && vertexIdx.z < NGHOST+AC_nz
	return interior ? AC_n__mod__cdata-NGHOST-1 : 0
}
pc_coarse_ipol_idx(int k)
{
	const int kz = pc_coarse_kz()
	return AC_coarse_ipol_inds__mod__cdata[k][AC_m__mod__cdata-1][kz]-1
}
pc_coarse_ipol_w(int k)
{
	const int kz = pc_coarse_kz()
	return AC_coarse_ipol_ws__mod__cdata[k][AC_m__mod__cdata-1][kz]
}
