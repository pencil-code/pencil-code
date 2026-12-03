#!/usr/bin/env python3

"""
Generate the cooling profile which would prevent thermal conduction
(constant chi) from modifying a polytrope.
"""

import pencil as pc

sim = pc.sim.get(path=".", quiet=True)

#assume pc_start has already been run
cs_0 = sim.param['eos']['cs0']
rho_0 = sim.param['eos']['rho0']
gam = sim.param['eos']['gamma']
C_P = sim.param['eos']['cp']
g = sim.param['grav']['gravz']
z_ref = sim.param['grav']['zref']
mpoly = sim.param['entropy']['mpoly0']

#Some sanity checks
if sim.param['entropy']['initss'][0].strip() != "polytropic":
    raise RuntimeError("generate_cooling_profile.py assumes polytropic IC")

if sim.param['density']['initlnrho'][0].strip() != "polytropic":
    raise RuntimeError("generate_cooling_profile.py assumes polytropic IC")

if sim.param['grav']['gravz_profile'].strip() != 'const':
    raise RuntimeError("generate_cooling_profile.py: need gravz_profile='const'")

grid = pc.read.grid(datadir=sim.datadir, precision='d')
z = grid.z

def dz(arr):
    """
    Assume 3 ghost zones and use same scheme as deriv.f90
    """
    return pc.math.derivatives.der_nonequi.der_6th(arr, dx_1=grid.dz_1, axis=0)

def dz2(arr):
    """
    Assume 3 ghost zones and use same scheme as deriv.f90
    """
    return pc.math.derivatives.der_nonequi.der2_6th(arr, dx_1=grid.dz_1, dx_tilde=grid.dz_tilde, axis=0)

def approx_prof():
    #From the manual
    phi = -g*(z - z_ref) - cs_0**2*(mpoly+1)/gam
    cs2 = - gam*phi/(mpoly+1)
    rho = rho_0 * (cs2/cs_0**2)**mpoly

    T = cs2/((gam-1)*C_P)

    # div(rho C_P grad(T))
    prof = dz(rho)*C_P*dz(T) + rho*C_P*dz2(T)

    ng = sim.dim.nghostz
    return prof[ng:-ng]

prof = approx_prof()

assert len(prof) == sim.dim.nz

with open("cooling_profile.dat", 'w') as f:
    for i in range(sim.dim.nz):
        f.write(f"{prof[i]}\n")
