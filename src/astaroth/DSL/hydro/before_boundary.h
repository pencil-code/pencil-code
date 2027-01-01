#if LHYDRO  && Lhydro_MODULE
Profile<XZ> AC_uu_average_cyl__mod__hydro 
Profile<XY> AC_uu_average_sph__mod__hydro
global output real AC_angmom_global
global output real AC_rhosint_global

Kernel hydro_before_boundary_reductions(bool lrmv)
{
	if(AC_lremove_mean_angmom__mod__hydro && lrmv)
	{
      		fac = 1./(AC_lxyz__mod__cdata.x*(cos(AC_y0__mod__cdata)-cos(AC_y0__mod__cdata+AC_lxyz__mod__cdata.y))*AC_lxyz__mod__cdata.z)
		rho = AC_ldensity_nolog__mod__cdata ? value(F_RHO) : exp(F_RHO)
		wx = AC_x__mod__cdata[vertexIdx.x]*AC_dvol_x__mod__cdata[vertexIdx.x]
		tmp = rho*wx	
		wmn = AC_sinth__mod__cdata[vertexIdx.y]*AC_dvol_y__mod__cdata[vertexIdx.y]*AC_dvol_z__mod__cdata[vertexIdx.z]
		angmom  = tmp*F_UVEC.z*wmn
		rhosint = tmp*wmn

		reduce_sum(fac*angmom,AC_angmom_global)
		reduce_sum(fac*rhosint,AC_rhosint_global)
	}
	if(AC_lcalc_uumeanz__mod__hydro)
	{
		reduce_sum(F_UX/nxygrid,AC_uumz_x__mod__hydro)
		reduce_sum(F_UY/nxygrid,AC_uumz_y__mod__hydro)
		reduce_sum(F_UZ/nxygrid,AC_uumz_z__mod__hydro)
	}
}

Kernel hydro_before_boundary(bool lrmv, PC_SUB_STEP_NUMBER step_num, real AC_t__mod__cdata)
{
	assume(step_num < AC_num_substeps__mod__cdata)
	if((AC_lfargo_advection__mod__cdata && step_num == 0) || AC_lcalc_uuavg__mod__hydro)
	{
		if(AC_lcylindrical_coords__mod__cdata)
		{
	          reduce_sum(AC_ngrid_inv.y*F_UY,AC_uu_average_cyl__mod__hydro)
		}
		else if(AC_lspherical_coords__mod__cdata)
		{
		  reduce_sum(AC_ngrid_inv.z*F_UZ,AC_uu_average_sph__mod__hydro)
		}
	}
	if(AC_lremove_mean_angmom__mod__hydro && lrmv)
	{
		um = AC_angmom_global/AC_rhosint_global
		F_UZ[vertexIdx.x][vertexIdx.y][vertexIdx.z] = F_UVEC.z-um
	}
#if Ldensity_MODULE
	//Admissibility projection of the relativistic conserved state (CPU: project_relativistic_conservative_admissible):
	//K0 >= eps+k0_fluid_floor (1e-9, a parameter in hydro.f90) and |K^i| <= max_momentum_ratio*(K0-eps), keeping the direction of K^i.
	//eps is the Higgsless vacuum energy, zero otherwise. Pointwise, before the boundaries and Tij.
	if(AC_lproject_admissible__mod__hydro)
	{
		real eps_loc = 0.
		if(AC_lhiggsless__mod__hydro)
		{
			hless = value(Field(AC_ihless__mod__hydro-1))
			if(AC_width_hless__mod__hydro == 0.)
			{
				if(AC_t__mod__cdata < hless) eps_loc = AC_eps_hless__mod__hydro
			}
			else
			{
				eps_loc = AC_eps_hless__mod__hydro*max(0., min(1., (hless+0.5*AC_width_hless_absolute__mod__hydro-AC_t__mod__cdata)/AC_width_hless_absolute__mod__hydro))
			}
		}
		k0 = max(value(F_RHO), eps_loc+1e-9)
		k0_fluid = k0-eps_loc
		real3 momentum = real3(value(F_UX), value(F_UY), value(F_UZ))
		if(AC_lremove_mean_angmom__mod__hydro && lrmv)
		{
			momentum.z = momentum.z-AC_angmom_global/AC_rhosint_global
		}
		momentum_magnitude = sqrt(max(dot(momentum,momentum),tini))
		momentum_scale = min(1., AC_max_momentum_ratio__mod__hydro*k0_fluid/momentum_magnitude)
		F_RHO[vertexIdx.x][vertexIdx.y][vertexIdx.z] = k0
		F_UX[vertexIdx.x][vertexIdx.y][vertexIdx.z] = momentum.x*momentum_scale
		F_UY[vertexIdx.x][vertexIdx.y][vertexIdx.z] = momentum.y*momentum_scale
		F_UZ[vertexIdx.x][vertexIdx.y][vertexIdx.z] = momentum.z*momentum_scale
	}
#endif
}

#else
Kernel hydro_before_boundary_reductions(bool lrmv)
{
	suppress_unused_warning(lrmv)
}
Kernel hydro_before_boundary(bool lrmv, PC_SUB_STEP_NUMBER step_num, real AC_t__mod__cdata)
{
	assume(step_num < AC_num_substeps__mod__cdata)
	suppress_unused_warning(lrmv)
	suppress_unused_warning(step_num)
	suppress_unused_warning(AC_t__mod__cdata)
}
#endif
