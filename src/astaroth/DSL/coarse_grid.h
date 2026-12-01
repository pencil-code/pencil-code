// Grid coarsening in z (phi) near the poles in spherical coordinates (lcoarse, ncoarse>1 in start.in).
//
// In the coarsened rows (y index m with nphis(m)>1) only every nphis(m)-th point in z belongs to the
// coarse grid. As on the CPU (equ.f90, grid.f90), z derivatives at the coarse-grid points use the
// coarse-grid neighbors (hooks AC_COARSE_Z_* in stdlib/general_derivs.h), the remaining points are kept
// unchanged by the time integration (AC_RK_SKIP_POINT in stdlib/optimized_integrators.h), do not
// contribute to the timestep, and are interpolated from the coarse grid by the kernel coarsegrid_interp
// before each substep. The lookup tables coarse_zinds, coarse_ipol_inds and coarse_ipol_ws are set up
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

elemental pc_coarse_interp_field(Field f, int kz, bool skip)
{
	res = 0.0
	for k in 0:2*NGHOST
	{
		//index computed separately: nested array accesses in a field index are not allowed
		const int iz = AC_coarse_ipol_inds__mod__cdata[k][AC_m__mod__cdata-1][kz]-1
		res += AC_coarse_ipol_ws__mod__cdata[k][AC_m__mod__cdata-1][kz]*f[vertexIdx.x][vertexIdx.y][iz]
	}
	f[vertexIdx.x][vertexIdx.y][vertexIdx.z] = skip ? res : f[vertexIdx.x][vertexIdx.y][vertexIdx.z]
}

// Interpolates all (alive) fields at the points of the coarsened rows which do not belong to the coarse grid
// (as coarsegrid_interp in grid.f90).
// Launched directly (substepGPU in gpu_astaroth.cc) after a halo exchange and the boundary conditions,
// before each substep: the reads of the halos through the tables are invisible to the taskgraph, and in a
// taskgraph the in-place writes would be followed by a buffer swap.
// The in-place write (as in fix_mass_drift) is safe since only coarse-grid points are read. It is done at
// every point, not under a condition depending on the tables: Astaroth's kernel analysis runs the kernels
// with all gmem arrays reading 0 and would otherwise not see it.
Kernel coarsegrid_interp()
{
	if (AC_ncoarse__mod__cdata > 1)
	{
		const bool interior = vertexIdx.z >= NGHOST && vertexIdx.z < NGHOST+AC_nz
		const int  kz = interior ? AC_n__mod__cdata-NGHOST-1 : 0
		const bool skip = pc_coarse_skip_point()
		for i in 0:mfarray
		{
			pc_coarse_interp_field(Field(i),kz,skip)
		}
	}
}
