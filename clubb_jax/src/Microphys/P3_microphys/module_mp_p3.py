"""P3 bulk microphysics: module_mp_p3.F90 (CLUBB build).

This module contains the Predicted Particle Property (P3) bulk microphysics
scheme, originally written by H. Morrison (MMM Division, NCAR, Dec 2012), with
modifications by J. Milbrandt (RPN, Environment Canada, July 2014) and later
upgrades. Version 4.0.7-HM-TurbCC.

For details see:
  Morrison and Milbrandt (2015) [J. Atmos. Sci., 72, 287-311]   - original scheme desc.
  Milbrandt and Morrison (2016) [J. Atmos. Sci., 73, 975-995]   - multi-ice-category
  Jouan et al. (2020)           [W. Forecasting, WAF-D-20-0111] - cloud fraction
  Milbrandt et al. (2021)       [J. Atmos. Sci., JAS-D-20-0084] - triple-moment ice

The whole module is ported: any number of ice categories (nCat), two- and
three-moment ice (trplMomI, the optional argument zitot of p3_main), the
subgrid cloud and precipitation fractions (scpf_on), the WRF and GEM/KIN1D
level orders, specified or predicted droplet number (log_predictNc), the
first time step (it = 1), the diagnostic hydrometeor types (typeDiags_ON), the
debug checks (debug_on), all optional arguments of p3_main and the WRF and GEM
wrappers.

JAX representation:
  - p3_init reads the lookup tables and computes the constants and the rain
    tables on the host, in float32 as in Fortran, and stores them in module
    variables, as the Fortran module does. They are static configuration:
    traced code reads them and treats them as constants. As in Fortran, only
    the first call initializes; set is_init = False to initialize again.
  - p3_main keeps the source argument order without the output-only
    arguments; outputs and inout arguments are returned in a mapping under
    their Fortran names. An optional output-only argument (prt_drzl, ...,
    qi_type, diag_vis, ..., diag_mui) is present when it is passed as True.
    Arrays are level by column (kts:kte, its:ite); ice arrays have a leading
    category axis (nCat). The column loop i_loop_main is a vmap over a
    one-column function, and the level loops of that column are array
    expressions over levels, since every level's processes depend only on
    that level. Loops over ice categories stay ordered Python loops, because
    categories exchange mass (ice-ice collection, the ice sink limiter, the
    update, merging) in the source's order. Sedimentation sub-stepping uses
    lax.while_loop, and the top-down cloud-fraction overlap of compute_SCPF
    uses lax.scan.
  - The column function always counts levels from the bottom. For
    model = 'GEM' or 'KIN1D' (k = 1 at the top), p3_main reverses the level
    axis on entry and on return, which performs the same operations per level
    as the source's kdir = -1 loops.
  - The source's goto statements become masks: goto 555 (dry level without
    hydrometeors) and goto 444 (no hydrometeors, nucleation only) select the
    unchanged level, and goto 333 (no hydrometeors or nucleation in the
    column) selects the column state from before the main process loop.
  - The source sets the module variable global_status and returns early on an
    error inside p3_main (an unrealistic rime fraction in the type
    diagnostics), and stops in compute_mu_3moment. Traced code can do
    neither: p3_main returns global_status in its mapping instead, and the
    other outputs of a failed call are not meaningful. check_values prints
    its warnings through jax.debug.print; it never aborts, because its abort
    switch debug_ABORT is .false. in the source.
  - Sums over ice categories add the categories in order, as the source's
    sum intrinsic does.
  - Default REAL is float32. Single-precision exp, log, log10, x**y and gamma
    are evaluated in float64 and rounded to float32, which matches the nearly
    correctly rounded single-precision libm the Fortran build calls more
    closely than XLA's float32 implementations. dexp(dble(...)) is float64.
"""
from pathlib import Path

import numpy as np
import jax
import jax.numpy as jnp
from jax import lax
from jax.scipy.special import gammaln

_F = jnp.float32
_D = jnp.float64
_I = jnp.int32

# cm4_project: warm-rain options, set by the host model (CM1 namelist p3_iparam, p3_turbcoal,
# p3_so16_kern, p3_so16_scc, p3_so16_epsfac) before p3_init.
#   iparam_host  : warm-rain scheme, 1 = Seifert and Beheng (2001), 2 = Beheng (1994),
#                  3 = Khairoutdinov and Kogan (2000) (default)
#   log_turbcoal : turbulence enhancement of collision-coalescence following Seifert and
#                  Onishi (2016, ACP 16, 12127), "SO16". Requires iparam = 1 and the
#                  dissipation rate from the host model (optional argument diss to p3_main).
#   iso16_kern   : SO16 kernel, 1 = Ayala-Wang, 2 = Onishi (default)
#   log_so16_scc : also apply the SO16 autoconversion factor to cloud self-collection
#   so16_epsfac  : factor applied to the dissipation rate in SO16 (also enters Re_lambda;
#                  applied before the 1000 cm2 s-3 cap so16_epsmax);
#                  sensitivity test for missing numerical dissipation, default 1
# The SO16 code is ported from the 2-category box model of A. Hu
# (github.com/arthurzqhu/box-model-sdm, src/mp_2cat.f90, functions so16_kcc_fac and
# so16_eta), with the same limits, except that the Re_lambda closure in so16_kcc_fac is the
# cumulus closure of CM1-SDM (the SO16 LES closure is kept commented out).
iparam_host = 3
log_turbcoal = False
iso16_kern = 2
log_so16_scc = False
so16_epsfac = 1.0
# number of 3D diagnostic fields returned by p3_main (diag_3d):
#   1 = SO16 autoconversion factor f_kcc (where qc >= 1e-8, else 0)
#   2 = SO16 accretion/rain self-collection factor eta (where qr >= qsmall, else 0)
#   3 = autoconversion rate qcaut (kg kg-1 s-1, after the cloud conservation limiter)
#   4 = accretion rate qcacc (kg kg-1 s-1, after the cloud conservation limiter)
# The factors are 1 where the process is active but log_turbcoal is off.
n_p3diag_3d = 4

# SO16 Table 1 coefficients, index 0 = Ayala-Wang, 1 = Onishi
so16_p = np.array((0.25, -0.125), np.float32)
so16_a1 = np.array((7.432e-4, 3.985e-3), np.float32)  # cm-2 s3
so16_a2 = np.array((-6.993e-5, 6.210e-3), np.float32)  # cm-2 s3
so16_a3 = np.array((-9.497e-2, 1.331), np.float32)
so16_b1 = np.array((10.73, 13.81), np.float32)  # um
so16_b2 = np.array((13.56, 9.980), np.float32)  # um
so16_b3 = np.array((1.005, 0.5018), np.float32)
so16_c1 = np.array((6.607, 6.325), np.float32)  # um
so16_c2 = np.array((2.547, -0.9238), np.float32)  # um
so16_c3 = np.array((0.2350, -0.1528), np.float32)
so16_bcc = np.array((3.480e-4, 2.026e-3), np.float32)  # cm-2 s3
so16_cr_aw = np.float32(0.05)  # SO16 Eq. 19, cm-1/2 s3/4
so16_cr_on = np.float32(0.8e-3)  # SO16 Eq. 20, cm-2 s3
so16_xstar = np.float32(2.6e-10)  # cloud/rain separating mass x* (kg)
so16_epsmax = np.float32(0.1)  # cap on eps (m2 s-3) = 1000 cm2 s-3, upper limit of the SO16 fits

STATUS_ERROR = -1
STATUS_OK = 0
global_status = STATUS_OK

# ice microphysics lookup table array dimensions
isize = 50
iisize = 25
zsize = 80  # size of G array in lookup_table (for 3-moment ice)
densize = 5
rimsize = 4
rcollsize = 30
tabsize = 14  # number of quantities used from lookup table
tabsize_3mom = 17  # number of quantities used from 3-mom lookup table
colltabsize = 2  # number of ice-rain collection  quantities used from lookup table
collitabsize = 2  # number of ice-ice collection  quantities used from lookup table

real_rcollsize = np.float32(rcollsize)

# Lookup tables, created by p3_init. Index order follows Fortran, zero-based:
# itab(densize,rimsize,isize,tabsize), itabcoll(densize,rimsize,isize,rcollsize,colltabsize),
# itab_3mom(zsize,densize,rimsize,isize,tabsize_3mom),
# itabcoll_3mom(zsize,densize,rimsize,isize,rcollsize,colltabsize) and
# itabcolli1/2(iisize,rimsize,densize,iisize,rimsize,densize).
# As in the CLUBB build of the source, p3_init creates the 3-moment tables only for
# trplMomI = .true. and the ice-ice tables only for nCat > 1.
itab = None  # ice lookup table values
itab_3mom = None  # ice lookup table values
itabcoll = None  # ice lookup table values for ice-rain collision/collection
itabcoll_3mom = None

# separated into itabcolli1 and itabcolli2, due to max of 7 dimensional arrays on some FORTRAN compilers
itabcolli1 = None
itabcolli2 = None

# integer switch for warm rain autoconversion/accretion schemes
iparam = None

# number of diagnostic ice-phase hydrometeor types
n_qiType = 6

# droplet spectral shape parameter for mass spectra, used for Seifert and Beheng (2001)
# warm rain autoconversion/accretion option only (iparam = 1)
dnu = None

# lookup table values for rain shape parameter mu_r
mu_r_table = None

# lookup table values for rain number- and mass-weighted fallspeeds and ventilation parameters
vn_table = vm_table = revap_table = None

mu_i_max = np.float32(20.0)

# physical and mathematical constants, set by p3_init
is_init = False


# Language adaptation: Fortran default-real intrinsics. Each is evaluated in
# float64 and rounded once to float32 (see the module description).
def _expf(x):
    return jnp.exp(jnp.asarray(x, _D)).astype(_F)


def _logf(x):
    return jnp.log(jnp.asarray(x, _D)).astype(_F)


def _log10f(x):
    return jnp.log10(jnp.asarray(x, _D)).astype(_F)


def _powf(x, y):
    return jnp.power(jnp.asarray(x, _D), jnp.asarray(y, _D)).astype(_F)


def _gammaf(x):
    # P3 takes gamma of positive arguments only.
    return jnp.exp(gammaln(jnp.asarray(x, _D))).astype(_F)


def _int(x):
    # Fortran INT: truncation toward zero.
    return jnp.trunc(x).astype(_I)


def _real(i):
    return jnp.asarray(i, _F)


# Host (NumPy) forms of the same intrinsics, for the tables built in p3_init.
def _np_f(x):
    return np.float32(x)


def _np_expf(x):
    return np.exp(np.asarray(x, np.float64)).astype(np.float32)


def _np_log10f(x):
    return np.log10(np.asarray(x, np.float64)).astype(np.float32)


def _np_powf(x, y):
    return np.power(np.asarray(x, np.float64), np.asarray(y, np.float64)).astype(np.float32)


# ==================================================================================================!
def p3_init(lookup_file_dir, nCat, trplMomI, model=None, abort_on_err=False, dowr=False):
    """This subroutine initializes all physical constants and parameters needed by the P3
    scheme, including reading in two lookup table files and creating a third.
    'P3_INIT' be called at the first model time step, prior to first call to 'P3_MAIN'.

    The optional output stat is returned.

    Arguments:
        lookup_file_dir: directory of the lookup tables (model library)
        nCat: number of free ice categories
        trplMomI: .T.=3-moment / .F.=2-moment (ice)
        model: driving model
        abort_on_err: abort when an error is encountered [.false.]
        dowr: print progress messages

    Returns:
        stat: return status of subprogram
    """
    global global_status, is_init, iparam, itab, itabcoll, dnu, mu_r_table
    global itab_3mom, itabcoll_3mom, itabcolli1, itabcolli2
    global vn_table, vm_table, revap_table
    global pi, thrd, sxth, piov3, piov6, max_total_Ni, nccnst, kc, kr, cp, inv_cp, g, rd, rv
    global ep_2, rhosur, rhosui, ar, br, f1r, f2r, ecr, rhow, cpw, inv_rhow, mu_r_constant
    global inv_Drmax, rho_rimeMin, rho_rimeMax, inv_rho_rimeMax, qsmall, nsmall, bsmall, zsmall
    global bimm, aimm, rin, mi0, eci, eri, bcn, dbrk, nmltratio, mu_i_initial, e0
    global cons1, cons2, cons3, cons4, cons5, cons6, cons7
    global mw, osm, vi, epsm, rhoa, map, ma, rr, bact, inv_rm1, sig1, nanew1, f11, f21
    global inv_rm2, sig2, nanew2, f12, f22, minVIS, maxVIS

    version_p3 = "4.0.7"
    version_intended_table_1_2mom = "2momI_v5.1.6_oldDimax"
    version_intended_table_1_3mom = "3momI_v5.1.6"
    version_intended_table_2 = "4.1"

    read_path = lookup_file_dir  # path for lookup tables from official model library

    if trplMomI:
        lookup_file_1 = (
            str(read_path).strip() + "/" + "p3_lookupTable_1.dat-" + version_intended_table_1_3mom
        )
    else:
        lookup_file_1 = (
            str(read_path).strip() + "/" + "p3_lookupTable_1.dat-" + version_intended_table_1_2mom
        )
    lookup_file_2 = (
        str(read_path).strip() + "/" + "p3_lookupTable_2.dat-" + version_intended_table_2
    )

    # ------------------------------------------------------------------------------------------!

    end_status = STATUS_ERROR
    err_abort = abort_on_err
    if is_init:
        stat = STATUS_OK
        return stat

    f = _np_f

    # mathematical/optimization constants
    pi = f(3.14159265)
    thrd = f(1.0) / f(3.0)
    sxth = f(1.0) / f(6.0)
    piov3 = pi * thrd
    piov6 = pi * sxth

    # maximum total ice concentration (sum of all categories)
    max_total_Ni = f(2000.0e3)  # (m)

    # switch for warm-rain parameterization
    # = 1 Seifert and Beheng 2001
    # = 2 Beheng 1994
    # = 3 Khairoutdinov and Kogan 2000
    # cm4_project: set by the host model through iparam_host (default 3)
    iparam = iparam_host
    if iparam < 1 or iparam > 3:
        raise SystemExit(f"Stopping in P3 init: iparam_host must be 1, 2 or 3, got {iparam}")
    if log_turbcoal and iparam != 1:
        raise SystemExit(
            "Stopping in P3 init: turbulent coalescence (SO16) requires iparam = 1 (SB2001)"
        )
    if log_turbcoal and so16_epsfac <= 0.0:
        raise SystemExit(f"Stopping in P3 init: so16_epsfac must be > 0, got {so16_epsfac}")
    if log_turbcoal and iso16_kern != 1 and iso16_kern != 2:
        raise SystemExit(
            "Stopping in P3 init: iso16_kern must be 1 (Ayala-Wang) or 2 (Onishi), got "
            f"{iso16_kern}"
        )

    # droplet concentration (m-3)
    nccnst = f(200.0e6)

    # parameters for Seifert and Beheng (2001) autoconversion/accretion
    kc = f(9.44e9)
    kr = f(5.78e3)

    # physical constants
    cp = f(1005.0)
    inv_cp = f(1.0) / cp
    g = f(9.816)
    rd = f(287.15)
    rv = f(461.51)
    ep_2 = f(0.622)
    rhosur = f(100000.0) / (rd * f(273.15))
    rhosui = f(60000.0) / (rd * f(253.15))
    ar = f(841.99667)
    br = f(0.8)
    f1r = f(0.78)
    f2r = f(0.32)
    ecr = f(1.0)
    rhow = f(1000.0)
    cpw = f(4218.0)
    inv_rhow = f(1.0) / rhow  # inverse of (max.) density of liquid water
    mu_r_constant = f(0.0)  # fixed shape parameter for mu_r

    # inv_Drmax = 1./0.0008 ! inverse of maximum allowed rain number-weighted mean diameter (old value)
    inv_Drmax = f(1.0) / f(0.002)  # inverse of maximum allowed rain number-weighted mean diameter in m

    # limits for rime density [kg m-3]
    rho_rimeMin = f(50.0)
    rho_rimeMax = f(900.0)
    inv_rho_rimeMax = f(1.0) / rho_rimeMax

    # minium allowable prognostic variables
    qsmall = f(1.0e-14)
    nsmall = f(1.0e-16)
    bsmall = qsmall * inv_rho_rimeMax
    zsmall = f(1.0e-35)

    # Barklie and Gokhale (1959)
    bimm = f(2.0)
    aimm = f(0.65)
    rin = f(0.1e-6)
    mi0 = f(4.0) * piov3 * f(900.0) * f(1.0e-18)

    eci = f(0.5)
    eri = f(1.0)
    bcn = f(2.0)

    # mean size for soft lambda_r limiter [microns]
    dbrk = f(600.0e-6)
    # ratio of rain number produced to ice number loss from melting
    nmltratio = f(0.5)

    # mu of initial ice formation by deposition nucleation (or if no ice is present for process group 1)
    mu_i_initial = f(10.0)

    # saturation pressure at T = 0 C
    e0 = np.float32(polysvp1(jnp.asarray(273.15, _F), 0))

    cons1 = piov6 * rhow
    cons2 = f(4.0) * piov3 * rhow
    cons3 = f(1.0) / (cons2 * (f(25.0e-6) * f(25.0e-6) * f(25.0e-6)))
    cons4 = f(1.0) / (dbrk * dbrk * dbrk * pi * rhow)
    cons5 = piov6 * bimm
    cons6 = piov6 * piov6 * rhow * bimm
    cons7 = f(4.0) * piov3 * rhow * (f(1.0e-6) * f(1.0e-6) * f(1.0e-6))

    # aerosol/droplet activation parameters
    # cm4_project: RICO aerosol following vanZanten et al. (2011), the original numbers of
    # the CM1-SDM vanZanten set (SDM/sdm_common.f90, *_amsul_zanten; SDM itself uses
    # 172 and 28 cm-3, "modified for GCSS"): 2-mode lognormal ammonium sulfate with
    #   mode 1: N = 90 cm-3, median dry radius 0.03 um, sigma_g = 1.28
    #   mode 2: N = 15 cm-3, median dry radius 0.14 um, sigma_g = 1.75
    # N is given per m3; P3 needs a number mixing ratio, so N is divided by a reference air
    # density of 1.12 kg m-3 (RICO, near cloud base). SDM truncates dry radii to
    # [0.01,0.5] um; that is not done here.
    # Composition as in SDM: molecular weight 132.14 g/mol, density 1769 kg m-3, and
    # effective van 't Hoff factor 2.4 (ion_amsul), entered as vi*osm.
    mw = f(0.018)  # mol weight of water (kg/mol)
    osm = f(1.0)  # osmotic coefficient (vi below is the effective value vi*osm)
    vi = f(2.4)  # number of ions dissolved per molecule (effective, as SDM ion_amsul)
    epsm = f(1.0)  # mass fraction of solube material
    rhoa = f(1769.0)  # dry aerosol density (kg m-3)
    map = f(0.13214)  # molecular weight soluble part of aerosol (kg/mol)
    ma = f(0.0284)  # not used?
    rr = f(8.3187)
    bact = vi * osm * epsm * mw * rhoa / (map * rhow)

    # mode 1
    inv_rm1 = f(1.0) / f(3.0e-8)  # inverse aerosol mean size (m-1)
    sig1 = f(1.28)  # aerosol standard deviation
    nanew1 = f(90.0e6) / f(1.12)  # aerosol number mixing ratio (kg-1)
    f11 = f(0.5) * _np_expf(f(2.5) * _np_f(np.log(np.float64(sig1))) ** 2)
    f21 = f(1.0) + f(0.25) * _np_f(np.log(np.float64(sig1)))

    # mode 2 (both modes are used in the droplet activation)
    inv_rm2 = f(1.0) / f(1.4e-7)  # inverse aerosol mean size (m-1)
    sig2 = f(1.75)  # aerosol standard deviation
    nanew2 = f(15.0e6) / f(1.12)  # aerosol number mixing ratio (kg-1)
    f12 = f(0.5) * _np_expf(f(2.5) * _np_f(np.log(np.float64(sig2))) ** 2)
    f22 = f(1.0) + f(0.25) * _np_f(np.log(np.float64(sig2)))

    minVIS = f(1.0)  # minimum visibility  (m)
    maxVIS = f(99.0e3)  # maximum visibility  (m)

    # parameters for droplet mass spectral shape, used by Seifert and Beheng (2001)
    # warm rain scheme only (iparam = 1)
    dnu = np.array(
        [0.0, -0.557, -0.430, -0.307, -0.186, -0.067, 0.050, 0.167,
         0.282, 0.397, 0.512, 0.626, 0.739, 0.853, 0.966, 0.966],
        dtype=np.float32,
    )

    # ------------------------------------------------------------------------------------------!
    # read in ice microphysics table

    if dowr:
        print()
        print(" P3 microphysics: v" + version_p3)
        print("   P3_INIT (reading/creating lookup tables)")

    if not trplMomI:

        if dowr:
            print("     Reading table 1 [" + version_intended_table_1_2mom + "] ...")

        with Path(lookup_file_1).open() as table_file:
            # -- check that table version is correct:
            version_header_table_1_2mom = table_file.readline().split()[1]
            if version_intended_table_1_2mom != version_header_table_1_2mom.strip():
                if dowr:
                    print()
                    print("***********   WARNING in P3_INIT   *************")
                    print(" Loading lookupTable_1: v" + version_header_table_1_2mom)
                    print(
                        " P3 v" + version_p3 + " is intended to use lookupTable_1: "
                        + version_intended_table_1_2mom
                    )
                    print("************************************************")
                    print()
                global_status = STATUS_ERROR
                if model is not None and model.strip() == "WRF":
                    raise SystemExit("Stopping in P3 init")
            if global_status != STATUS_ERROR:
                table_file.readline()
                # List-directed reads into double precision; the file holds, for each density
                # and rime-fraction index, isize rows of the main table and isize*rcollsize
                # rows of the ice-rain collection table.
                values = np.array(table_file.read().split(), dtype=np.float64)

        if global_status != STATUS_ERROR:
            itab_dp = np.zeros((densize, rimsize, isize, tabsize))
            itabcoll_dp = np.zeros((densize, rimsize, isize, rcollsize, colltabsize))
            block = isize * 19 + isize * rcollsize * 8
            blocks = values.reshape(densize, rimsize, block)
            main = blocks[:, :, : isize * 19].reshape(densize, rimsize, isize, 19)
            coll = blocks[:, :, isize * 19:].reshape(densize, rimsize, isize, rcollsize, 8)
            # read(10,*) dum,dum,dum,dum,itab_dp(1:8),dum,itab_dp(9:14)
            itab_dp[..., 0:8] = main[..., 4:12]
            itab_dp[..., 8:14] = main[..., 13:19]
            # read in table for ice-rain collection
            itabcoll_dp[..., 0] = np.log10(np.maximum(coll[..., 5], 1.0e-90))
            itabcoll_dp[..., 1] = np.log10(np.maximum(coll[..., 6], 1.0e-90))

            itab = itab_dp.astype(np.float32)
            itabcoll = itabcoll_dp.astype(np.float32)

        if global_status == STATUS_ERROR:
            if err_abort:
                raise SystemExit("Stopping in P3 init")
            stat = end_status
            return stat

    else:  # TRIPLE_MOMENT_ICE  (the following is for trplMomI=.true.)

        if dowr:
            print("     Reading table 1 [" + version_intended_table_1_3mom + "] ...")

        if not Path(lookup_file_1).is_file():
            if dowr:
                print("Error opening 3-moment lookup table file " + lookup_file_1)
                print("Make sure this file is unzipped and then rerun the model.")
                print(" ")
            raise SystemExit("Error opening 3-moment lookup table file " + lookup_file_1)

        with Path(lookup_file_1).open() as table_file:
            # -- check that table version is correct:
            version_header_table_1_3mom = table_file.readline().split()[1]
            if version_intended_table_1_3mom != version_header_table_1_3mom.strip():
                if dowr:
                    print()
                    print("***********   WARNING in P3_INIT   *************")
                    print(" Loading lookupTable_1: v" + version_header_table_1_3mom)
                    print(
                        " P3 v" + version_p3 + " is intended to use lookupTable_1: v"
                        + version_intended_table_1_3mom
                    )
                    print("************************************************")
                    print()
                global_status = STATUS_ERROR
                if model is not None and model.strip() == "WRF":
                    raise SystemExit("Stopping in P3 init")

            table_file.readline()
            # For each G, density and rime-fraction index: isize rows of the main table
            # (4 dum, 8 values, dum, 9 values) and isize*rcollsize rows of the ice-rain
            # collection table.
            values = np.array(table_file.read().split(), dtype=np.float64)

        itab_3mom_dp = np.zeros((zsize, densize, rimsize, isize, tabsize_3mom))
        itabcoll_3mom_dp = np.zeros((zsize, densize, rimsize, isize, rcollsize, colltabsize))
        block = isize * 22 + isize * rcollsize * 8
        blocks = values.reshape(zsize, densize, rimsize, block)
        main = blocks[..., : isize * 22].reshape(zsize, densize, rimsize, isize, 22)
        coll = blocks[..., isize * 22:].reshape(zsize, densize, rimsize, isize, rcollsize, 8)
        itab_3mom_dp[..., 0:8] = main[..., 4:12]
        itab_3mom_dp[..., 8:17] = main[..., 13:22]
        # read in table for ice-rain collection
        itabcoll_3mom_dp[..., 0] = np.log10(np.maximum(coll[..., 5], 1.0e-90))
        itabcoll_3mom_dp[..., 1] = np.log10(np.maximum(coll[..., 6], 1.0e-90))

        itab_3mom = itab_3mom_dp.astype(np.float32)
        itabcoll_3mom = itabcoll_3mom_dp.astype(np.float32)

    if nCat > 1:
        # read in ice-ice collision lookup table  (used for multicategory only)

        if dowr:
            print("     Reading table 2 [" + version_intended_table_2 + "] ...")
        with Path(lookup_file_2).open() as table_file:
            # --check that table version is correct:
            version_header_table_2 = table_file.readline().split()[1]
            if version_intended_table_2 != version_header_table_2.strip():
                if dowr:
                    print()
                    print("***********   WARNING in P3_INIT   *************")
                    print(" Loading lookupTable_2 version: " + version_header_table_2)
                    print(
                        " P3 v" + version_p3 + " is intended to use lookupTable_2: v"
                        + version_intended_table_2
                    )
                    print("************************************************")
                    print()
                global_status = STATUS_ERROR
                if model is not None and model.strip() in ("WRF", "KIN1D"):
                    raise SystemExit("Stopping in P3 init")
            if global_status != STATUS_ERROR:
                table_file.readline()
                # one row of 7 dum and the two values per index combination
                values = np.array(table_file.read().split(), dtype=np.float64)
                rows = values.reshape(iisize, rimsize, densize, iisize, rimsize, densize, 9)
                itabcolli1 = rows[..., 7].astype(np.float32)
                itabcolli2 = rows[..., 8].astype(np.float32)

    # ------------------------------------------------------------------------------------------!

    # Generate lookup table for rain shape parameter mu_r
    # this is very fast so it can be generated at the start of each run
    # (the variable mu_r iteration of the source is commented out; mu_r is constant)
    mu_r_table = np.full(150, mu_r_constant, dtype=np.float32)

    # .......................................................................
    # Generate lookup table for rain fallspeed and ventilation parameters
    # the lookup table is two dimensional as a function of number-weighted mean size
    # proportional to qr/Nr and shape parameter mu_r

    if dowr:
        print("     Generating table for rain fallspeed/ventilation parameters ...")

    vn_table = np.zeros((300, 10), dtype=np.float32)
    vm_table = np.zeros((300, 10), dtype=np.float32)
    revap_table = np.zeros((300, 10), dtype=np.float32)

    # size bins of the numerical integration over the PSD (kk = 1,10000)
    dd = f(2.0)
    kk = np.arange(1, 10001, dtype=np.float32)
    dia = (kk * dd - dd * f(0.5)) * f(1.0e-6)  # size bin [m]
    amg = piov6 * f(997.0) * (dia * dia * dia)  # mass [kg]
    amg = amg * f(1000.0)  # convert [kg] to [g]

    # get fallspeed as a function of size [m s-1]
    vt = np.where(
        dia * f(1.0e6) <= f(134.43),
        f(4.5795e3) * _np_powf(amg, f(2.0) * thrd),
        np.where(
            dia * f(1.0e6) < f(1511.64),
            f(4.962e1) * _np_powf(amg, thrd),
            np.where(dia * f(1.0e6) < f(3477.84), f(1.732e1) * _np_powf(amg, sxth), f(9.17)),
        ),
    ).astype(np.float32)
    log10_dia = _np_log10f(dia)

    for ii in range(10):
        # mu_r = real(ii-1)  ! values of mu
        mu_r = mu_r_constant

        # loop over number-weighted mean size
        for jj in range(1, 301):
            if jj <= 20:
                dm = (f(jj) * f(10.0) - f(5.0)) * f(1.0e-6)  # mean size [m]
            else:
                dm = (f(jj - 20) * f(30.0) + f(195.0)) * f(1.0e-6)  # mean size [m]

            lamr = (mu_r + f(1.0)) / dm

            # do numerical integration over PSD; the sums accumulate bin by bin, in order
            # note: factor of 4.*mu_r is non-answer changing and only needed to
            #      prevent underflow/overflow errors, same with 3.*mu_r for dum5
            expo = _np_expf(-lamr * dia)
            dum1 = np.cumsum(
                vt * _np_powf(f(10.0), mu_r * log10_dia + f(4.0) * mu_r) * expo * dd * f(1.0e-6),
                dtype=np.float32,
            )[-1]
            dum2 = np.cumsum(
                _np_powf(f(10.0), mu_r * log10_dia + f(4.0) * mu_r) * expo * dd * f(1.0e-6),
                dtype=np.float32,
            )[-1]
            dum3 = np.cumsum(
                vt * _np_powf(f(10.0), (mu_r + f(3.0)) * log10_dia + f(4.0) * mu_r)
                * expo * dd * f(1.0e-6),
                dtype=np.float32,
            )[-1]
            dum4 = np.cumsum(
                _np_powf(f(10.0), (mu_r + f(3.0)) * log10_dia + f(4.0) * mu_r)
                * expo * dd * f(1.0e-6),
                dtype=np.float32,
            )[-1]
            dum5 = np.cumsum(
                _np_powf(vt * dia, f(0.5))
                * _np_powf(f(10.0), (mu_r + f(1.0)) * log10_dia + f(3.0) * mu_r)
                * expo * dd * f(1.0e-6),
                dtype=np.float32,
            )[-1]

            dum2 = max(dum2, f(1.0e-30))  # to prevent divide-by-zero below
            dum4 = max(dum4, f(1.0e-30))  # to prevent divide-by-zero below
            dum5 = max(dum5, f(1.0e-30))  # to prevent log10-of-zero below

            vn_table[jj - 1, ii] = dum1 / dum2
            vm_table[jj - 1, ii] = dum3 / dum4
            revap_table[jj - 1, ii] = _np_powf(
                f(10.0),
                _np_log10f(dum5) + (mu_r + f(1.0)) * _np_log10f(lamr) - (f(3.0) * mu_r),
            )

    # .......................................................................

    if dowr:
        print("   P3_INIT DONE.")
        print()

    end_status = STATUS_OK
    stat = end_status
    is_init = True

    return stat


# ==================================================================================================!
def mp_p3_wrapper_wrf(th_3d, qv_3d, qc_3d, qr_3d, qnr_3d, th_old_3d, qv_old_3d, pii, p, dz, w, dt,
                      itimestep, rainnc, rainncv, sr, snownc, snowncv, n_iceCat,
                      ids, ide, jds, jde, kds, kde, ims, ime, jms, jme, kms, kme,
                      its, ite, jts, jte, kts, kte,
                      diag_zdbz_3d, diag_effc_3d, diag_effi_3d, diag_vmi_3d, diag_di_3d,
                      diag_rhopo_3d, qi1_3d, qni1_3d, qir1_3d, qib1_3d, nc_3d=None, qzi1_3d=None,
                      diss_3d=None, p3diag_3d=None):
    """This subroutine is the main WRF interface with the P3 microphysics scheme.  It takes
    3D variables form the driving model and passes 2D slabs (i,k) to the main microphysics
    subroutine ('P3_MAIN') over a j-loop.  For each slab, 'P3_MAIN' updates the prognostic
    variables (hydrometeor variables, potential temperature, and water vapor).  The wrapper
    also updates the accumulated precipitation arrays and then passes back them, the
    updated 3D fields, and some diagnostic fields to the driver model.

    Three configurations of the P3 scheme are currently available:
     1) specified droplet number (i.e. 1-moment cloud water), 1 ice category
     2) predicted droplet number (i.e. 2-moment cloud water), 1 ice category
     3) predicted droplet number (i.e. 2-moment cloud water), 2 ice categories
     4) predicted droplet number (i.e. 2-moment cloud water), 1 ice catetory, 3-moment ice

     The  2-moment cloud version is based on a specified aerosol distribution and
     does not include a subgrid-scale vertical velocity for droplet activation. Hence,
     this version should only be used for high-resolution simulations that resolve
     vertical motion driving droplet activation.

    JAX adaptation: 3D arrays are (kms:kme, ims:ime, jms:jme) and 2D arrays
    (ims:ime, jms:jme), so that a j slab has the level-by-column layout of
    p3_main. The j loop is a vmap over the j axis of the tile. The ice arrays
    have one category, so n_iceCat must be 1 (the source passes them to
    p3_main by sequence association). The inout and output arrays are returned
    in a mapping under their Fortran names, with global_status; p3diag_3d is
    returned when it is passed as True.

    Arguments:
        th_3d: theta (K)
        qv_3d: vapor mass mixing ratio (kg/kg)
        qc_3d: cloud water mass mixing ratio (kg/kg)
        qr_3d: rain mass mixing ratio (kg/kg)
        qnr_3d: rain number mixing ratio (#/kg)
        th_old_3d: theta at the beginning of the time step (K)
        qv_old_3d: vapor mass mixing ratio at the beginning of the time step (kg/kg)
        pii: Exner function (nondimensional pressure) (currently not used!)
        p: pressure (pa)
        dz: height difference across vertical levels (m)
        w: vertical air velocity (m/s)
        dt: time step (s)
        itimestep: integer time step counter
        rainnc: accumulated surface precip (mm)
        rainncv: one time step accumulated surface precip (mm)
        sr: ice to total surface precip ratio
        snownc: accumulated surface ice precip (mm)
        snowncv: one time step accumulated surface ice precip (mm)
        n_iceCat: number of ice-phase categories
        ids...kte: integer domain/tile bounds
        diag_zdbz_3d: reflectivity (dBZ)
        diag_effc_3d: cloud droplet effective radius (m)
        diag_effi_3d: ice effective radius (m)
        diag_vmi_3d: mean mass weighted ice fallspeed (m/s)
        diag_di_3d: mean mass weighted ice size (m)
        diag_rhopo_3d: mean mass weighted ice density (kg/m3)
        qi1_3d: total ice mixing ratio (kg/kg)
        qni1_3d: ice number mixing ratio (#/kg)
        qir1_3d: rime ice mass mixing ratio (kg/kg)
        qib1_3d: ice rime volume mixing ratio (m^-3 kg^-1)
        nc_3d: cloud droplet number mixing ratio (#/kg)
        qzi1_3d: ice rime volume mixing ratio (m^-6 kg^-1)
        diss_3d: dissipation rate at scalar levels (m2 s-3); required if log_turbcoal
        p3diag_3d: P3 3D diagnostics (n_p3diag_3d fields)
    """
    model = "WRF"

    n_diag_3d = n_p3diag_3d  # number of user-defined diagnostic fields
    n_diag_2d = 1  # number of user-defined diagnostic fields

    debug_on = False  # switch for internal debug checking
    typeDiags_ON = False
    clbfact_dep = 1.0  # calibration factor for deposition
    clbfact_sub = 1.0  # calibration factor for sublimation

    # variables for cloud fraction (currently not used with WRF)
    scpf_on = False  # cloud fraction version not used with WRF
    scpf_pfrac = 0.0  # dummy variable (not used), set to 0
    scpf_resfact = 0.0  # dummy variable (not used), set to 0

    log_predictNc = nc_3d is not None

    log_3momentIce = qzi1_3d is not None

    if log_turbcoal and diss_3d is None:
        raise SystemExit("Stopping in P3: turbulent coalescence requires diss_3d")

    ks, ke = kts - kms, kte - kms + 1  # tile levels
    is_, ie = its - ims, ite - ims + 1  # tile columns
    js, je = jts - jms, jte - jms + 1  # tile rows

    def tile(field):
        return field[ks:ke, is_:ie, js:je]

    def put(field, value):
        return field.at[ks:ke, is_:ie, js:je].set(value)

    # convert advected (N*Z)^0.5 to Z for P3 main
    if log_3momentIce:
        qzi1_tile = jnp.where(tile(qni1_3d) >= qsmall,
                              _sqr(tile(qzi1_3d)) / tile(qni1_3d), _F(0.0))
        qzi1_3d = put(qzi1_3d, qzi1_tile)

    def slab(qc, nc, qr, qnr, th_old, th, qv_old, qv, qi1, qir1, qni1, qib1, w_j, p_j, dz_j,
             qzi1, diss):
        # note: code for prediction of ssat not currently avaiable, set 2D array to 0
        ssat = jnp.zeros_like(qc)
        return p3_main(
            qc, nc, qr, qnr, th_old, th, qv_old, qv, dt, qi1[None], qir1[None], qni1[None],
            qib1[None], ssat, w_j, p_j, dz_j, itimestep, its, ite, kts, kte, n_iceCat,
            n_diag_2d, n_diag_3d, log_predictNc, typeDiags_ON, model, clbfact_dep,
            clbfact_sub, debug_on, scpf_on, scpf_pfrac, scpf_resfact,
            zitot=qzi1[None] if log_3momentIce else None, diss=diss,
        )

    # if Nc is specified then set nc array to zero
    nc_tile = tile(nc_3d) if log_predictNc else jnp.zeros_like(tile(qc_3d))
    diss_tile = tile(diss_3d) if diss_3d is not None else jnp.zeros_like(tile(qc_3d))
    qzi1_tile = tile(qzi1_3d) if log_3momentIce else jnp.zeros_like(tile(qc_3d))

    # j loop (north-south)
    out = jax.vmap(slab, in_axes=-1, out_axes=-1)(
        tile(qc_3d), nc_tile, tile(qr_3d), tile(qnr_3d), tile(th_old_3d), tile(th_3d),
        tile(qv_old_3d), tile(qv_3d), tile(qi1_3d), tile(qir1_3d), tile(qni1_3d),
        tile(qib1_3d), tile(w), tile(p), tile(dz), qzi1_tile, diss_tile,
    )

    result = {}
    for name, field, value in (
        ("qc_3d", qc_3d, out["qc"]), ("qr_3d", qr_3d, out["qr"]), ("qnr_3d", qnr_3d, out["nr"]),
        ("th_old_3d", th_old_3d, out["th_old"]), ("th_3d", th_3d, out["th"]),
        ("qv_old_3d", qv_old_3d, out["qv_old"]), ("qv_3d", qv_3d, out["qv"]),
        ("qi1_3d", qi1_3d, out["qitot"][0]), ("qir1_3d", qir1_3d, out["qirim"][0]),
        ("qni1_3d", qni1_3d, out["nitot"][0]), ("qib1_3d", qib1_3d, out["birim"][0]),
        ("diag_zdbz_3d", diag_zdbz_3d, out["diag_ze"]),
        ("diag_effc_3d", diag_effc_3d, out["diag_effc"]),
        ("diag_effi_3d", diag_effi_3d, out["diag_effi"][0]),
        ("diag_vmi_3d", diag_vmi_3d, out["diag_vmi"][0]),
        ("diag_di_3d", diag_di_3d, out["diag_di"][0]),
        ("diag_rhopo_3d", diag_rhopo_3d, out["diag_rhoi"][0]),
    ):
        result[name] = put(field, value)

    if p3diag_3d is not None:
        result["p3diag_3d"] = out["diag_3d"]

    # surface precipitation output:
    pcprt_liq = out["prt_liq"]
    pcprt_sol = out["prt_sol"]
    dum1 = _F(1000.0) * _F(dt)
    tile2 = (slice(is_, ie), slice(js, je))
    result["rainnc"] = rainnc.at[tile2].set(rainnc[tile2] + (pcprt_liq + pcprt_sol) * dum1)  # conversion from m/s to mm/time step
    result["rainncv"] = rainncv.at[tile2].set((pcprt_liq + pcprt_sol) * dum1)  # conversion from m/s to mm/time step
    result["snownc"] = snownc.at[tile2].set(snownc[tile2] + pcprt_sol * dum1)  # conversion from m/s to mm/time step
    result["snowncv"] = snowncv.at[tile2].set(pcprt_sol * dum1)  # conversion from m/s to mm/time step
    result["sr"] = sr.at[tile2].set(pcprt_sol / (pcprt_liq + pcprt_sol + _F(1.0e-12)))  # solid-to-total ratio

    # convert nc array from 2D to 3D if Nc is predicted
    if log_predictNc:
        result["nc_3d"] = put(nc_3d, out["nc"])

    # convert Z from P3 to (N*Z)^0.5 for advection
    if log_3momentIce:
        qni1 = out["nitot"][0]
        qzi1 = out["zitot"][0]
        result["qzi1_3d"] = put(qzi1_3d, jnp.where(
            (qni1 >= qsmall) & (qzi1 >= _F(1.0e-30)), _powf(qzi1 * qni1, _F(0.5)), _F(0.0)))

    result["global_status"] = jnp.min(out["global_status"])
    _stop_on_error(result["global_status"], "Stopping in P3, problem in P3 main")

    return result


# ------------------------------------------------------------------------------------------!
def mp_p3_wrapper_wrf_2cat(th_3d, qv_3d, qc_3d, qr_3d, qnr_3d, th_old_3d, qv_old_3d, pii, p,
                           dz, w, dt, itimestep, rainnc, rainncv, sr, snownc, snowncv, n_iceCat,
                           ids, ide, jds, jde, kds, kde, ims, ime, jms, jme, kms, kme,
                           its, ite, jts, jte, kts, kte,
                           diag_zdbz_3d, diag_effc_3d, diag_effi_3d, diag_vmi_3d, diag_di_3d,
                           diag_rhopo_3d, diag_vmi2_3d, diag_di2_3d, diag_rhopo2_3d,
                           qi1_3d, qni1_3d, qir1_3d, qib1_3d, qi2_3d, qni2_3d, qir2_3d, qib2_3d,
                           nc_3d=None):
    """This subroutine is the main WRF interface with the P3 microphysics scheme.  It takes
    3D variables form the driving model and passes 2D slabs (i,k) to the main microphysics
    subroutine ('P3_MAIN') over a j-loop.  For each slab, 'P3_MAIN' updates the prognostic
    variables (hydrometeor variables, potential temperature, and water vapor).  The wrapper
    also updates the accumulated precipitation arrays and then passes back them, the
    updated 3D fields, and some diagnostic fields to the driver model.

    JAX adaptation: the array layout, the j loop and the returned mapping are
    those of mp_p3_wrapper_wrf.

    Arguments:
        th_3d: theta (K)
        qv_3d: vapor mass mixing ratio (kg/kg)
        qc_3d: cloud water mass mixing ratio (kg/kg)
        qr_3d: rain mass mixing ratio (kg/kg)
        qnr_3d: rain number mixing ratio (#/kg)
        th_old_3d: theta at the beginning of the time step (K)
        qv_old_3d: vapor mass mixing ratio at the beginning of the time step (kg/kg)
        pii: Exner function (nondimensional pressure) (currently not used!)
        p: pressure (pa)
        dz: height difference across vertical levels (m)
        w: vertical air velocity (m/s)
        dt: time step (s)
        itimestep: integer time step counter
        rainnc: accumulated surface precip (mm)
        rainncv: one time step accumulated surface precip (mm)
        sr: ice to total surface precip ratio
        snownc: accumulated surface ice precip (mm)
        snowncv: one time step accumulated surface ice precip (mm)
        n_iceCat: number of ice-phase categories
        ids...kte: integer domain/tile bounds
        diag_zdbz_3d: reflectivity (dBZ)
        diag_effc_3d: cloud droplet effective radius (m)
        diag_effi_3d: ice effective radius (m)
        diag_vmi_3d: mean mass weighted ice fallspeed category 1 (m/s)
        diag_di_3d: mean mass weighted ice size category 1 (m)
        diag_rhopo_3d: mean mass weighted ice density category 1 (kg/m3)
        diag_vmi2_3d: mean mass weighted ice fallspeed category 2 (m/s)
        diag_di2_3d: mean mass weighted ice size category 2 (m)
        diag_rhopo2_3d: mean mass weighted ice density category 2 (kg/m3)
        qi1_3d: total ice mixing ratio category 1 (kg/kg)
        qni1_3d: ice number mixing ratio category 1 (#/kg)
        qir1_3d: rime ice mass mixing ratio category 1 (kg/kg)
        qib1_3d: ice rime volume mixing ratio category 1 (m^-3 kg^-1)
        qi2_3d: total ice mixing ratio category 2 (kg/kg)
        qni2_3d: ice number mixing ratio category 2 (#/kg)
        qir2_3d: rime ice mass mixing ratio category 2 (kg/kg)
        qib2_3d: ice rime volume mixing ratio category 2 (m^-3 kg^-1)
        nc_3d: cloud droplet number mixing ratio (#/kg)
    """
    model = "WRF"

    n_diag_3d = 1  # number of user-defined diagnostic fields
    n_diag_2d = 1  # number of user-defined diagnostic fields

    typeDiags_ON = False
    debug_on = False  # switch for internal debug checking
    clbfact_dep = 1.0  # calibration factor for deposition
    clbfact_sub = 1.0  # calibration factor for sublimation

    # variables for cloud fraction (currently not used with WRF)
    scpf_on = False  # cloud fraction version not used with WRF
    scpf_pfrac = 0.0  # dummy variable (not used), set to 0
    scpf_resfact = 0.0  # dummy variable (not used), set to 0

    log_predictNc = nc_3d is not None

    ks, ke = kts - kms, kte - kms + 1  # tile levels
    is_, ie = its - ims, ite - ims + 1  # tile columns
    js, je = jts - jms, jte - jms + 1  # tile rows

    def tile(field):
        return field[ks:ke, is_:ie, js:je]

    def put(field, value):
        return field.at[ks:ke, is_:ie, js:je].set(value)

    def slab(qc, nc, qr, qnr, th_old, th, qv_old, qv, qitot, qirim, nitot, birim, w_j, p_j,
             dz_j):
        # note: code for prediction of ssat not currently avaiable, set 2D array to 0
        ssat = jnp.zeros_like(qc)
        return p3_main(
            qc, nc, qr, qnr, th_old, th, qv_old, qv, dt, qitot[:n_iceCat], qirim[:n_iceCat],
            nitot[:n_iceCat], birim[:n_iceCat], ssat, w_j, p_j, dz_j, itimestep, its, ite,
            kts, kte, n_iceCat, n_diag_2d, n_diag_3d, log_predictNc, typeDiags_ON, model,
            clbfact_dep, clbfact_sub, debug_on, scpf_on, scpf_pfrac, scpf_resfact,
        )

    # if Nc is specified then set nc array to zero
    nc_tile = tile(nc_3d) if log_predictNc else jnp.zeros_like(tile(qc_3d))

    # contruct full ice arrays from individual category arrays:
    qitot = jnp.stack([tile(qi1_3d), tile(qi2_3d)])
    qirim = jnp.stack([tile(qir1_3d), tile(qir2_3d)])
    nitot = jnp.stack([tile(qni1_3d), tile(qni2_3d)])
    birim = jnp.stack([tile(qib1_3d), tile(qib2_3d)])

    # j loop (north-south)
    out = jax.vmap(slab, in_axes=-1, out_axes=-1)(
        tile(qc_3d), nc_tile, tile(qr_3d), tile(qnr_3d), tile(th_old_3d), tile(th_3d),
        tile(qv_old_3d), tile(qv_3d), qitot, qirim, nitot, birim, tile(w), tile(p), tile(dz),
    )

    result = {}
    for name, field, value in (
        ("qc_3d", qc_3d, out["qc"]), ("qr_3d", qr_3d, out["qr"]), ("qnr_3d", qnr_3d, out["nr"]),
        ("th_old_3d", th_old_3d, out["th_old"]), ("th_3d", th_3d, out["th"]),
        ("qv_old_3d", qv_old_3d, out["qv_old"]), ("qv_3d", qv_3d, out["qv"]),
        ("diag_zdbz_3d", diag_zdbz_3d, out["diag_ze"]),
        ("diag_effc_3d", diag_effc_3d, out["diag_effc"]),
    ):
        result[name] = put(field, value)

    # surface precipitation output:
    pcprt_liq = out["prt_liq"]
    pcprt_sol = out["prt_sol"]
    dum1 = _F(1000.0) * _F(dt)
    tile2 = (slice(is_, ie), slice(js, je))
    result["rainnc"] = rainnc.at[tile2].set(rainnc[tile2] + (pcprt_liq + pcprt_sol) * dum1)  # conversion from m/s to mm/time step
    result["rainncv"] = rainncv.at[tile2].set((pcprt_liq + pcprt_sol) * dum1)  # conversion from m/s to mm/time step
    result["snownc"] = snownc.at[tile2].set(snownc[tile2] + pcprt_sol * dum1)  # conversion from m/s to mm/time step
    result["snowncv"] = snowncv.at[tile2].set(pcprt_sol * dum1)  # conversion from m/s to mm/time step
    result["sr"] = sr.at[tile2].set(pcprt_sol / (pcprt_liq + pcprt_sol + _F(1.0e-12)))  # solid-to-total ratio

    # convert nc array from 2D to 3D if Nc is predicted
    if log_predictNc:
        result["nc_3d"] = put(nc_3d, out["nc"])

    # decompose full ice arrays into individual category arrays (categories beyond
    # n_iceCat keep their values):
    qitot = qitot.at[:n_iceCat].set(out["qitot"])
    qirim = qirim.at[:n_iceCat].set(out["qirim"])
    nitot = nitot.at[:n_iceCat].set(out["nitot"])
    birim = birim.at[:n_iceCat].set(out["birim"])
    result["qi1_3d"] = put(qi1_3d, qitot[0])
    result["qir1_3d"] = put(qir1_3d, qirim[0])
    result["qni1_3d"] = put(qni1_3d, nitot[0])
    result["qib1_3d"] = put(qib1_3d, birim[0])
    result["qi2_3d"] = put(qi2_3d, qitot[1])
    result["qir2_3d"] = put(qir2_3d, qirim[1])
    result["qni2_3d"] = put(qni2_3d, nitot[1])
    result["qib2_3d"] = put(qib2_3d, birim[1])

    result["diag_vmi_3d"] = put(diag_vmi_3d, out["diag_vmi"][0])
    result["diag_di_3d"] = put(diag_di_3d, out["diag_di"][0])
    result["diag_rhopo_3d"] = put(diag_rhopo_3d, out["diag_rhoi"][0])
    if n_iceCat >= 2:
        result["diag_vmi2_3d"] = put(diag_vmi2_3d, out["diag_vmi"][1])
        result["diag_di2_3d"] = put(diag_di2_3d, out["diag_di"][1])
        result["diag_rhopo2_3d"] = put(diag_rhopo2_3d, out["diag_rhoi"][1])

    # for the combined effective radius, we need to approriately weight by mass and projected area
    diag_effi = out["diag_effi"]
    qitot1, qitot2 = qitot[0], qitot[1]
    l_ice1 = qitot1 >= qsmall
    l_ice2 = qitot2 >= qsmall
    dum1 = jnp.where(l_ice1, qitot1 / diag_effi[0], _F(0.0))
    dum2 = jnp.where(l_ice2, qitot2 / diag_effi[min(1, n_iceCat - 1)], _F(0.0))
    result["diag_effi_3d"] = put(diag_effi_3d, jnp.where(
        l_ice1 | l_ice2, (qitot1 + qitot2) / (dum1 + dum2), _F(25.0e-6)))  # set to default 25 microns

    result["global_status"] = jnp.min(out["global_status"])
    _stop_on_error(result["global_status"], "Stopping in P3, problem in P3 main")

    return result


# ==================================================================================================!
def mp_p3_wrapper_gem(qvap_m, qvap, temp_m, temp, dt, dt_max, ww, psfc, gztherm, sigma, kount,
                      trnch, ni, nk, qc, nc, qr, nr, n_iceCat, n_diag_2d, n_diag_3d,
                      clbfact_dep, clbfact_sub, debug_on, scpf_on, scpf_pfrac, scpf_resfact,
                      qitot_1, qirim_1, nitot_1, birim_1, zitot_1=None,
                      qitot_2=None, qirim_2=None, nitot_2=None, birim_2=None, zitot_2=None,
                      qitot_3=None, qirim_3=None, nitot_3=None, birim_3=None, zitot_3=None,
                      qitot_4=None, qirim_4=None, nitot_4=None, birim_4=None, zitot_4=None):
    """This wrapper subroutine is the main GEM interface with the P3 microphysics scheme.  It
    prepares some necessary fields (converts temperature to potential temperature, etc.),
    passes 2D slabs (i,k) to the main microphysics subroutine ('P3_MAIN') -- which updates
    the prognostic variables (hydrometeor variables, temperature, and water vapor) and
    computes various diagnostics fields (precipitation rates, reflectivity, etc.) -- and
    finally converts the updated potential temperature to temperature.

    JAX adaptation: arrays are (nk, ni), with k = 1 at the top as in GEM. The
    output-only arguments and the updated inout arguments are returned in a
    mapping under their Fortran names, with the function result end_status.
    The output-only diag_effi_2..4 are returned for the categories present.

    Arguments:
        qvap_m: vapor mixing ratio (previous time) kg kg-1
        qvap: vapor mixing ratio, mass           kg kg-1
        temp_m: temperature (previous time step)    K
        temp: temperature                         K
        dt: model time step                     s
        dt_max: maximum timestep for microphysics   s
        ww: vertical motion                     m s-1
        psfc: surface air pressure                Pa
        gztherm: height AGL of thermodynamic levels  m
        sigma: sigma = p(k,:)/psfc(:)
        kount: time step counter                   -
        trnch: number of slice                     -
        ni: number of columns in slab           -
        nk: number of vertical levels           -
        qc: cloud mixing ratio, mass            kg kg-1
        nc: cloud mixing ratio, number          #  kg-1
        qr: rain  mixing ratio, mass            kg kg-1
        nr: rain  mixing ratio, number          #  kg-1
        n_iceCat: number of ice categories            -
        n_diag_2d: number of 2D diagnostic fields      -
        n_diag_3d: number of 3D diagnostic fields      -
        clbfact_dep: calibration factor for deposition
        clbfact_sub: calibration factor for sublimation
        debug_on: logical switch for internal debug checks
        scpf_on: switch for activation of SCPF scheme
        scpf_pfrac: precipitation fraction factor (SCPF)
        scpf_resfact: model resolution factor (SCPF)
        qitot_1: ice   mixing ratio, mass (total)    kg kg-1
        qirim_1: ice   mixing ratio, mass (rime)     kg kg-1
        nitot_1: ice   mixing ratio, number          #  kg-1
        birim_1: ice   mixing ratio, volume          m3 kg-1
        zitot_1: ice   mixing ratio, reflectivity    m^6 kg-1
        qitot_2...zitot_4: the same for ice categories 2 to 4

    Returns:
        end_status, with the outputs and updated inout arguments in a mapping
    """
    model = "GEM"
    log_predictNc = True  # temporary; to be put as GEM namelist
    typeDiags_ON = True  # switch for hydrometeor/precip type diagnostics

    end_status = STATUS_ERROR
    tmpint1 = trnch  # not used; prevents "variable not used" compiler message

    i_strt = 1  # beginning index of slab
    k_strt = 1  # beginning index of column
    ktop = 0  # k index of top level (zero-based)
    kbot = nk - 1  # k index of bottom level (zero-based)
    kdir = -1  # direction of vertical leveling for 1=bottom, nk=top

    log_trplMomI = zitot_1 is not None

    # compute time step and number of steps for substepping
    n_substep = int((_np_f(dt) - _np_f(0.1)) / max(_np_f(0.1), _np_f(dt_max))) + 1
    dt_mp = _np_f(dt) / _np_f(n_substep)

    # note: code for prediction of ssat not currently avaiable, thus array is to 0
    ssat = jnp.zeros_like(qc)

    # air pressure:
    pres = psfc[None, :] * sigma

    # layer thickness (for sedimentation):
    DZ = gztherm[:-1] - gztherm[1:]  # DZ(k) = gztherm(k+kdir) - gztherm(k), k = 2..nk
    DZ = jnp.concatenate([DZ[:1], DZ])  # DZ(ktop) = DZ(ktop-kdir)

    # compute zitot from advected 'Z' variable (for triple-moment ice):
    cats = [(qitot_1, qirim_1, nitot_1, birim_1, zitot_1),
            (qitot_2, qirim_2, nitot_2, birim_2, zitot_2),
            (qitot_3, qirim_3, nitot_3, birim_3, zitot_3),
            (qitot_4, qirim_4, nitot_4, birim_4, zitot_4)][:n_iceCat]
    cats = [(q, qr_, n, b, None if z is None else jnp.where(n > _F(0.0), _sqr(z) / n, _F(0.0)))
            for q, qr_, n, b, z in cats]

    # contruct full ice arrays from individual category arrays:
    qitot = jnp.stack([cat[0] for cat in cats])
    qirim = jnp.stack([cat[1] for cat in cats])
    nitot = jnp.stack([cat[2] for cat in cats])
    birim = jnp.stack([cat[3] for cat in cats])
    zitot = jnp.stack([cat[4] for cat in cats]) if log_trplMomI else None

    # --- substepping microphysics
    prt_names = ("prt_liq", "prt_sol", "prt_drzl", "prt_rain", "prt_crys", "prt_snow",
                 "prt_grpl", "prt_pell", "prt_hail", "prt_sndp")
    prt_ave = {name: jnp.zeros((ni,), _F) for name in prt_names}

    tmparr_ik = _powf(_F(1.0e5) / pres, _F(0.286))  # for optimization of calc of theta, temp

    for i_substep in range(1, n_substep + 1):

        # convert to potential temperature:
        theta_m = temp_m * tmparr_ik
        theta = temp * tmparr_ik

        out = p3_main(
            qc, nc, qr, nr, theta_m, theta, qvap_m, qvap, dt_mp, qitot, qirim, nitot, birim,
            ssat, ww, pres, DZ, kount, i_strt, ni, k_strt, nk, n_iceCat, n_diag_2d, n_diag_3d,
            log_predictNc, typeDiags_ON, model, clbfact_dep, clbfact_sub, debug_on, scpf_on,
            scpf_pfrac, scpf_resfact, prt_drzl=True, prt_rain=True, prt_crys=True,
            prt_snow=True, prt_grpl=True, prt_pell=True, prt_hail=True, prt_sndp=True,
            qi_type=True, zitot=zitot, diag_vis=True, diag_vis1=True, diag_vis2=True,
            diag_vis3=True,
        )
        qc, nc, qr, nr = out["qc"], out["nc"], out["qr"], out["nr"]
        theta_m, qvap_m, qvap = out["th_old"], out["qv_old"], out["qv"]
        qitot, qirim, nitot, birim = out["qitot"], out["qirim"], out["nitot"], out["birim"]
        if log_trplMomI:
            zitot = out["zitot"]
        ssat = out["ssat"]
        if _is_error(out["global_status"]):
            return end_status, out

        # convert back to temperature:
        temp = out["th"] / tmparr_ik  # i.e.: temp = theta*(pres*1.e-5)**0.286

        if n_substep > 1:
            prt_ave = {name: prt_ave[name] + out[name] for name in prt_names}

    prt = {name: out[name] for name in prt_names}
    if n_substep > 1:
        tmp1 = _F(1.0) / _F(n_substep)
        prt = {name: prt_ave[name] * tmp1 for name in prt_names}

    # ===

    result = dict(qvap_m=qvap_m, qvap=qvap, temp_m=temp_m, temp=temp, qc=qc, nc=nc, qr=qr,
                  nr=nr, diag_Zet=out["diag_ze"], diag_effc=out["diag_effc"],
                  diag_2d=out["diag_2d"], diag_3d=out["diag_3d"], qi_type=out["qi_type"],
                  diag_vis=out["diag_vis"], diag_vis1=out["diag_vis1"],
                  diag_vis2=out["diag_vis2"], diag_vis3=out["diag_vis3"],
                  cldfrac=out["SCF_out"])

    # decompose full ice arrays back into individual category arrays:
    for iice in range(n_iceCat):
        result[f"qitot_{iice + 1}"] = qitot[iice]
        result[f"qirim_{iice + 1}"] = qirim[iice]
        result[f"nitot_{iice + 1}"] = nitot[iice]
        result[f"birim_{iice + 1}"] = birim[iice]
        result[f"diag_effi_{iice + 1}"] = out["diag_effi"][iice]
        # convert zitot to advected 'Z' variable:
        if log_trplMomI:
            result[f"zitot_{iice + 1}"] = jnp.sqrt(nitot[iice] * zitot[iice])

    # convert precip rates from volume flux (m s-1) to mass flux (kg m-2 s-1):
    # (since they are computed back to liq-eqv volume flux in s/r 'ccdiagnostics.F90')
    prt["prt_liq"] = prt["prt_liq"] * _F(1000.0)
    prt["prt_sol"] = prt["prt_sol"] * _F(1000.0)
    result.update(prt)

    # --- diagnostics:
    # composite (column-maximum) reflectivity:
    result["diag_Zec"] = jnp.max(out["diag_ze"], axis=0)

    # diagnostic heights (levels nk to 2, from the bottom up; the first found is kept):
    # cloud base height:
    k = jnp.arange(nk)[:, None]
    l_cb = (qc > _F(1.0e-6)) & (k >= 1)
    result["diag_hcb"] = jnp.where(
        jnp.any(l_cb, axis=0),
        jnp.take_along_axis(gztherm, jnp.max(jnp.where(l_cb, k, 0), axis=0)[None], axis=0)[0],
        _F(-1.0))
    # snow level height:  (height of lowest level with ice) [for n_iceCat=1 only]
    l_sn = (qitot[0] > _F(1.0e-6)) & (k >= 1)
    result["diag_hsn"] = jnp.where(
        jnp.any(l_sn, axis=0),
        jnp.take_along_axis(gztherm, jnp.max(jnp.where(l_sn, k, 0), axis=0)[None], axis=0)[0],
        _F(-1.0))

    # supercooled LWC:
    tmp1 = pres / (_F(287.15) * temp)  # air density
    result["diag_slw"] = jnp.where(temp < _F(273.15), tmp1 * (qc + qr), _F(0.0))

    end_status = STATUS_OK
    return end_status, result


def _is_error(status):
    # A concrete error status ends the wrapper early, as the source's return does;
    # under tracing the status is only returned.
    return not isinstance(status, jax.core.Tracer) and int(jnp.min(status)) != STATUS_OK


def _stop_on_error(status, message):
    # The source stops on an error status; this is possible only for a concrete status.
    if _is_error(status):
        raise SystemExit(message)


# ==================================================================================================!
def compute_SCPF(Qcond, Qprec, Qv, Qsi, Pres, ktop, kbot, kdir, cldFrac_on, pfrac, resfact,
                 quick):
    """This subroutine computes the cloud and precipitation fractions.  It also provide
    in-cloud/clear sky water vapor mixing ratios and the inverse of "cloud" and
    precipitation fractions to ease computation in s/r 'p3_main'. It is called 3 times:

    1. Before microphysics source/sink terms and following updates of grid-mean fields
    2. Before sedimentation
    3. At the end of 'p3_main' (to provide cloud fraction to the driving model
       (e.g. for the radiation scheme, diagnostics, etc.)

    For details see:  Chosson et al. (2014) [J. Atmos. Sci., 71, 2635-2653]

    NOTES:
      'scpf_resfact' is the user-specified scaled horizontal grid spacing, which allows the
      RH threshold to adapt to the model resolution (i.e. to be "scale aware").
      The current recommendation is:  scpf_resfact = sqrt(dx/dx_ref). where dx_ref = 12 km

         Version 1:    April 2016,  Frederick Chosson (ECCC)
                       This version is not "scale aware" and RHcrit is from Sundqvist RDPS
                       but without dependency on T (RHcriterion -RHoo- cst in free atm.)
                       This version have a very low optimisation level

         Version 2:    November 2016, Frederick Chosson (ECCC)
                       add minimum Cloud and Precipitation Fraction to  1%
                       add maximum Cloud and Precipitation Fraction to 99%

         Version 3:    June 2018, Caroline Jouan (ECCC)
                       Tests in GEM models

    JAX adaptation: the arguments are one column; ktop, kbot are zero-based.
    The loop from the top down (Loop_SCPF_k) is a lax.scan that carries the
    values at level k+kdir.

    Arguments:
        Qcond: Condensates mix.ratio that goes in the "Cloudy fraction"
        Qprec: Condensates mix.ratio that goes in the "Precip fraction"
        Qv: Water vapor mix.ratio (grid mean)
        Qsi: Saturation Water vapor mix.ratio w.r.t. ice or liq, dep. on T
        Pres: pressure in Pa
        ktop, kbot: indices of model top and bottom
        kdir: indice  for direction from bottom to top
        cldFrac_on: switch if you only need SCF or set it to 1.
        pfrac: precipitation fraction factor
        resfact: model resolution factor
        quick: switch if you only need SCF as output, not the rest (3rd call)

    Returns:
        (SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr)
    """
    if not cldFrac_on:
        SCF = jnp.ones_like(Qv)
        iSCF = jnp.ones_like(Qv)
        SPF = jnp.ones_like(Qv)
        iSPF = jnp.ones_like(Qv)
        SPF_clr = jnp.zeros_like(Qv)
        Qv_cld = Qv
        Qv_clr = jnp.zeros_like(Qv)
        return SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr

    if kdir == -1:
        # top-to-bottom level order: the same computation on the reversed column
        fields = compute_SCPF(Qcond[::-1], Qprec[::-1], Qv[::-1], Qsi[::-1], Pres[::-1],
                              kbot, ktop, 1, cldFrac_on, pfrac, resfact, quick)
        return tuple(field[::-1] for field in fields)

    SIG_min = _F(0.7)  # minimum of sigma level below wich RHoo start to increase
    SIG_max = _F(0.9)  # maximum of sigma level below wich RHoo stop  to increase
    xo = _F(1.0) - _F(1.0e-6)  # a number very close but less than 1.
    pfrac = _F(pfrac)
    resfact = _F(resfact)

    # initialise constants
    RHoo_min = _F(1.0) - (_F(1.0) - _F(0.85)) * resfact  # minimum of relative humidity criterion for dx ~ 12 km by default
    RHoo_max = _F(1.0) - (_F(1.0) - _F(0.975)) * resfact  # maximum of relative humidity criterion for dx ~ 12 km
    slope = (RHoo_max - RHoo_min) / (SIG_max - SIG_min)

    def level(above, xs):
        # Loop_SCPF_k body for level k; 'above' holds the values at level k+kdir
        C_up, SCF_up, SPF_up, SPF_clr_up, iSPF_up = above
        Qcond_k, Qprec_k, Qprec_up, Qv_k, Qsi_k, pres_k = xs

        sigma = pres_k / Pres[kbot]  # sigma level
        RHoo = RHoo_min + slope * (sigma - SIG_min)  # critical relative humidity
        RHoo = jnp.maximum(RHoo_min, jnp.minimum(RHoo_max, RHoo))  # bounded

        # ------------------------------------------------------------
        # COMPUTE CLOUD FRACTION AND in-FRACTIONS WATER VAPOR CONTENT
        # ------------------------------------------------------------
        Qtot = Qv_k + Qcond_k  # Total "Cloudy" mean water mixing ratio
        DELTA_Qtot = Qsi_k * (_F(1.0) - RHoo)  # half-width of Qtot subgrid PDF
        SCF_k = _F(0.5) * (Qtot + DELTA_Qtot - Qsi_k) / DELTA_Qtot  # subgrid cloud fraction

        l_clear = SCF_k < _F(0.01)  # minimum allowed Cloud fraction (below it is clear-sky)
        l_part = ~l_clear & (SCF_k < _F(0.99))
        iSCF_k = jnp.where(l_part, _F(1.0) / jnp.where(l_part, SCF_k, _F(1.0)),
                           jnp.where(l_clear, _F(0.0), _F(1.0)))  # beware: Could be big!
        Qv_cld_k = jnp.where(
            l_part, _F(0.5) * (Qtot + DELTA_Qtot + Qsi_k) - Qcond_k * iSCF_k,
            jnp.where(l_clear, _F(0.0), Qv_k))  # water vapour mix. ratio in Cloudy part
        Qv_clr_k = jnp.where(
            l_part, _F(0.5) * (Qtot - DELTA_Qtot + Qsi_k),
            jnp.where(l_clear, Qv_k, _F(0.0)))  # water vapour mix. ratio in Clear sky part
        SCF_k = jnp.where(l_clear, _F(0.0), jnp.where(l_part, SCF_k, _F(1.0)))

        # ------------------------------------------------------------
        # COMPUTE CLOUD AND PRECIPITATION FRACTIONS OVERLAPS
        # ------------------------------------------------------------
        if not quick:

            # This is the total max-random cloud-cover from top to level k
            C_k = _F(1.0) - (_F(1.0) - C_up) * (_F(1.0) - jnp.maximum(SCF_k, SCF_up)) / (
                _F(1.0) - jnp.minimum(SCF_up, xo))
            # Change in total cloud-cover: this part is never concerned by precips
            D_C = C_k - C_up
            # Cloudy precipitation fraction at level k+kdir (level above)
            SPF_cld_k_1 = SPF_up - SPF_clr_up
            # fraction for which cloudy precip. falls into clear air below
            D_A_cld2clr = SPF_cld_k_1 - jnp.minimum(SCF_k - D_C, SPF_cld_k_1)
            # fraction for which clear-sky precip. falls into cloudy air below
            D_A_clr2cld = jnp.maximum(_F(0.0), jnp.minimum(SPF_clr_up, SCF_k - D_C - SCF_up))
            # fraction of cloudy precips at level k
            SPF_cld = SPF_cld_k_1 + D_A_clr2cld - D_A_cld2clr
            SPF_cld = jnp.where(SPF_cld <= _F(0.0), SCF_k * pfrac, SPF_cld)
            # fraction of clear-sky precips at level k
            SPF_clr_k = SPF_clr_up - D_A_clr2cld + D_A_cld2clr
            # if there is no precips set precips areas to zero
            tmp7 = (SPF_clr_k + SPF_cld)

            l_noprec = (tmp7 > _F(0.0)) & (
                (Qprec_k / jnp.where(tmp7 > _F(0.0), tmp7, _F(1.0)) < qsmall)
                | (Qprec_up * iSPF_up < qsmall))
            SPF_cld = jnp.where(l_noprec, SCF_up * pfrac, SPF_cld)
            SPF_clr_k = jnp.where(l_noprec, _F(0.0), SPF_clr_k)

            SPF_k = (SPF_clr_k + SPF_cld)  # subgrid area of precipitation
            l_spf = SPF_k >= _F(0.01)
            l_slant = ~l_spf & (Qprec_k >= qsmall)
            SPF_k = jnp.where(l_spf, SPF_k,
                              jnp.where(l_slant, jnp.maximum(_F(0.01), SCF_up), _F(0.0)))  # in case of slant-wise rain precipitating
            SPF_clr_k = jnp.where(l_spf, SPF_clr_k, jnp.where(l_slant, SPF_k, _F(0.0)))  # assume at least 1% SPF in clear-sky
            iSPF_k = jnp.where(l_spf | l_slant,
                               _F(1.0) / jnp.where(l_spf | l_slant, SPF_k, _F(1.0)), _F(0.0))  # inverse of precip fraction

        else:
            C_k = C_up
            SPF_k = jnp.zeros_like(SCF_k)
            SPF_clr_k = jnp.zeros_like(SCF_k)
            iSPF_k = jnp.zeros_like(SCF_k)

        l_clip = (SCF_k < _F(0.01)) & (Qcond_k > qsmall)  # avoid bad clipping
        SCF_k = jnp.where(l_clip, jnp.maximum(_F(0.01), SCF_up), SCF_k)  # in case of cloudy species precipitating
        iSCF_k = jnp.where(l_clip, _F(1.0) / SCF_k, iSCF_k)  # into unsaturated layer
        Qv_cld_k = jnp.where(l_clip, Qv_k, Qv_cld_k)
        Qv_clr_k = jnp.where(l_clip, Qv_k, Qv_clr_k)
        SPF_clr_k = jnp.where(l_clip, jnp.maximum(SPF_k - SCF_k, _F(0.0)), SPF_clr_k)

        level_values = (SCF_k, iSCF_k, SPF_k, iSPF_k, SPF_clr_k, Qv_cld_k, Qv_clr_k)
        return (C_k, SCF_k, SPF_k, SPF_clr_k, iSPF_k), level_values

    # Initiate Cloud fractions overlaps to zero (the top level keeps these values)
    zero = _F(0.0)
    # Loop_SCPF_k: do k = ktop-kdir,kbot,-kdir
    xs = (Qcond[ktop - 1::-1], Qprec[ktop - 1::-1], Qprec[ktop:0:-1], Qv[ktop - 1::-1],
          Qsi[ktop - 1::-1], Pres[ktop - 1::-1])
    _, values = lax.scan(level, (zero, zero, zero, zero, zero), xs)
    SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr = (
        jnp.concatenate([field[::-1], jnp.zeros((1,), _F)]) for field in values)

    return SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr


# ==================================================================================================!
def p3_main(qc, nc, qr, nr, th_old, th, qv_old, qv, dt, qitot, qirim, nitot, birim, ssat, uzpl,
            pres, dzq, it, its, ite, kts, kte, nCat, n_diag_2d, n_diag_3d, log_predictNc,
            typeDiags_ON, model, clbfact_dep, clbfact_sub, debug_on, scpf_on, scpf_pfrac,
            scpf_resfact, prt_drzl=None, prt_rain=None, prt_crys=None, prt_snow=None,
            prt_grpl=None, prt_pell=None, prt_hail=None, prt_sndp=None, qi_type=None,
            zitot=None, diag_vis=None, diag_vis1=None, diag_vis2=None, diag_vis3=None,
            diag_dhmax=None, diag_lami=None, diag_mui=None, diss=None):
    """This is the main subroutine for the P3 microphysics scheme.  It is called from the
    wrapper subroutine ('MP_P3_WRAPPER') and is passed i,k slabs of all prognostic
    variables -- hydrometeor fields, potential temperature, and water vapor mixing ratio.
    Microphysical process rates are computed first.  These tendencies are then used to
    computed updated values of the prognostic variables.  The hydrometeor variables are
    then updated further due to sedimentation.

    Several diagnostic values are also computed and returned to the wrapper subroutine,
    including precipitation rates.

    The output-only arguments are returned, with the updated inout arguments,
    in a mapping under their Fortran names: qc, nc, qr, nr, th_old, th, qv_old,
    qv, qitot, qirim, nitot, birim, ssat, prt_liq, prt_sol, diag_ze, diag_effc,
    diag_effi, diag_vmi, diag_di, diag_rhoi, diag_2d, diag_3d, SCF_out, the
    optional outputs passed as True (diag_vis* and the prt_* precipitation
    types: (ncol,) or (nk, ncol); diag_dhmax, diag_lami, diag_mui:
    (nCat, nk, ncol); qi_type: (n_qiType, nk, ncol)), zitot if it is passed, and
    global_status (see the module description).

    Arguments:
        qc: cloud, mass mixing ratio [kg kg-1]
        nc: cloud, number mixing ratio [# kg-1]
        qr: rain, mass mixing ratio [kg kg-1]
        nr: rain, number mixing ratio [# kg-1]
        th_old: beginning of time step value of theta [K]
        th: potential temperature [K]
        qv_old: beginning of time step value of qv [kg kg-1]
        qv: water vapor mixing ratio [kg kg-1]
        dt: model time step [s]
        qitot: ice, total mass mixing ratio [kg kg-1]
        qirim: ice, rime mass mixing ratio [kg kg-1]
        nitot: ice, total number mixing ratio [# kg-1]
        birim: ice, rime volume mixing ratio [m3 kg-1]
        ssat: supersaturation (i.e., qv-qvs) [kg kg-1]
        uzpl: vertical air velocity [m s-1]
        pres: pressure [Pa]
        dzq: vertical grid spacing [m]
        it: time step counter NOTE: starts at 1 for first time step
        its, ite: array bounds (horizontal)
        kts, kte: array bounds (vertical)
        nCat: number of ice-phase categories
        n_diag_2d: number of 2D diagnostic fields
        n_diag_3d: number of 3D diagnostic fields
        log_predictNc: .T. (.F.) for prediction (specification) of Nc
        typeDiags_ON: for diagnostic hydrometeor/precip rate types
        model: driving model
        clbfact_dep: calibration factor for deposition
        clbfact_sub: calibration factor for sublimation
        debug_on: switch for internal debug checks
        scpf_on: Switch to activate SCPF
        scpf_pfrac: precipitation fraction factor (SCPF)
        scpf_resfact: model resolution factor (SCPF)
        prt_drzl: precip rate, drizzle [m s-1]
        prt_rain: precip rate, rain [m s-1]
        prt_crys: precip rate, ice cystals [m s-1]
        prt_snow: precip rate, snow [m s-1]
        prt_grpl: precip rate, graupel [m s-1]
        prt_pell: precip rate, ice pellets [m s-1]
        prt_hail: precip rate, hail [m s-1]
        prt_sndp: precip rate, unmelted snow [m s-1]
        qi_type: mass mixing ratio, diagnosed ice type [kg kg-1]
        zitot: ice, reflectivity mixing ratio [kg2 kg-1]
        diag_vis: visibility (total) [m]
        diag_vis1: visibility through fog [m]
        diag_vis2: visibility through rain [m]
        diag_vis3: visibility through snow [m]
        diag_dhmax: maximum hail size [m]
        diag_lami: lambda parameter for ice PSD [m-1]
        diag_mui: mu parameter for ice PSD
        diss: dissipation rate (needed for log_turbcoal) [m2 s-3]
    """
    model = model.strip()

    # direction of vertical leveling: the column function counts levels from the
    # bottom, so a top-to-bottom column ('GEM', 'KIN1D') is reversed on entry and return
    l_reverse = model in ("GEM", "KIN1D")

    if model == "GEM" and not typeDiags_ON:
        # If typeDiags_ON is .false., uninitialized arrays (prt_drzl, qi_type, etc.) will be passed back.
        # (The coding of this will be refined later)
        print("*** ERROR in P3_MAIN ***")
        print("* typeDiags_ON must be set to .TRUE. for GEM")
        return dict(qc=qc, nc=nc, qr=qr, nr=nr, th_old=th_old, th=th, qv_old=qv_old, qv=qv,
                    qitot=qitot, qirim=qirim, nitot=nitot, birim=birim, ssat=ssat,
                    global_status=jnp.asarray(STATUS_ERROR, _I))

    # Determine threshold size difference [m] as a function of nCat
    # (used for destination category upon ice initiation)
    # note -- this code could be moved to 'p3_init'
    if nCat == 1:
        deltaD_init = _F(999.0)  # not used if n_iceCat=1 (but should be defined)
    elif nCat == 2:
        deltaD_init = _F(500.0e-6)
    elif nCat == 3:
        deltaD_init = _F(400.0e-6)
    elif nCat == 4:
        deltaD_init = _F(235.0e-6)
    elif nCat == 5:
        deltaD_init = _F(175.0e-6)
    else:
        deltaD_init = _F(150.0e-6)

    # Note:  Code for prediction of supersaturation is available in current version.
    #        In the future 'log_predictSsat' will be a user-defined namelist key.
    log_predictSsat = False

    log_3momentIce = zitot is not None

    if log_turbcoal and diss is None:
        raise SystemExit("Stopping in P3_MAIN: turbulent coalescence (log_turbcoal) requires diss")

    log_hmossopOn = nCat > 1  # default: off for nCat=1, off for nCat>1

    prt_types = (prt_drzl, prt_rain, prt_crys, prt_snow, prt_grpl, prt_pell, prt_hail,
                 prt_sndp)
    l_type_args = all(prt is not None for prt in prt_types)
    if typeDiags_ON and not l_type_args:
        print("***  ABORT IN P3_MAIN ***")
        print("*  typeDiags_ON = .true. but prt_drzl, etc. are not passed into P3_MAIN")
        print("*************************")
    l_vis = diag_vis is not None  # it is assumed that all diag_vis{x} will either be present or all not present

    # The dissipation rate is used only with log_turbcoal; otherwise a zero
    # rate stands in for the absent argument.
    if diss is None:
        diss = jnp.zeros_like(qc)
    if zitot is None:
        zitot_in = jnp.zeros_like(qitot)
    else:
        zitot_in = zitot

    def levels(field):
        # reverse the level axis (second to last) of a top-to-bottom column
        return jnp.flip(field, axis=-2) if l_reverse else field

    def column(i, qc, nc, qr, nr, th_old, th, qv_old, qv, qitot, qirim, nitot, birim, zitot,
               ssat, pres, dzq, diss):
        """One column of i_loop_main."""
        return _p3_main_column(
            i, qc, nc, qr, nr, th_old, th, qv_old, qv, _F(dt), qitot, qirim, nitot, birim,
            zitot, ssat, pres, dzq, diss, it, nCat, n_diag_3d, log_predictNc,
            _F(clbfact_dep), _F(clbfact_sub), debug_on, scpf_on, _np_f(scpf_pfrac),
            _np_f(scpf_resfact), deltaD_init, log_predictSsat, log_3momentIce, log_hmossopOn,
            typeDiags_ON and l_type_args, qi_type is not None, l_vis,
        )

    out = jax.vmap(column, in_axes=-1, out_axes=-1)(
        jnp.arange(its, ite + 1), *(levels(jnp.asarray(field, _F)) for field in (
            qc, nc, qr, nr, th_old, th, qv_old, qv, qitot, qirim, nitot, birim, zitot_in, ssat,
            pres, dzq, diss)),
    )
    for name, value in out.items():
        if value.ndim >= 2:
            out[name] = levels(value)
    out["diag_2d"] = jnp.zeros((n_diag_2d, qc.shape[-1]), _F)

    # Save final microphysics values of theta and qv as old values for next time step
    #  note: This is not necessary for GEM, which already has these values available
    #        from the beginning of the model time step (TT_moins and HU_moins) when
    #        s/r 'p3_wrapper_gem' is called (from s/r 'condensation').
    if model == "WRF":
        out["th_old"] = out["th"]
        out["qv_old"] = out["qv"]
    else:
        out["th_old"] = th_old
        out["qv_old"] = qv_old

    if not log_3momentIce:
        del out["zitot"]
    for name, flag in (("diag_dhmax", diag_dhmax), ("diag_lami", diag_lami),
                       ("diag_mui", diag_mui)):
        if flag is None:
            del out[name]
    type_names = ("prt_drzl", "prt_rain", "prt_crys", "prt_snow", "prt_grpl", "prt_pell",
                  "prt_hail", "prt_sndp", "qi_type")
    if not (typeDiags_ON and l_type_args):
        for name in type_names:
            out.pop(name, None)
    elif qi_type is None:
        out.pop("qi_type", None)

    # A column error, or the missing type-diagnostic arguments, give an error status.
    status = jnp.min(out["global_status"])
    if typeDiags_ON and not l_type_args:
        status = jnp.asarray(STATUS_ERROR, _I)
    out["global_status"] = jnp.where(status != STATUS_OK, STATUS_ERROR, global_status)

    return out


def _p3_main_column(i, qc, nc, qr, nr, th_old, th, qv_old, qv, dt, qitot, qirim, nitot, birim,
                    zitot, ssat, pres, dzq, diss, it, nCat, n_diag_3d, log_predictNc,
                    clbfact_dep, clbfact_sub, debug_on, scpf_on, scpf_pfrac, scpf_resfact,
                    deltaD_init, log_predictSsat, log_3momentIce, log_hmossopOn, l_type_diags,
                    l_qi_type, l_vis):
    """Body of p3_main's i_loop_main for one column (vmap body), followed by the
    column's part of the hydrometeor type diagnostics.

    Levels are counted from the bottom (kbot = 0, kdir = 1). Level loops are
    array expressions over the column's levels; ice fields are lists over the
    categories. See the module description for the goto masks and the
    sedimentation loops.
    """
    nk = qc.shape[0]
    k = jnp.arange(nk)
    kbot = 0  # k of bottom level
    ktop = nk - 1  # k of top level
    kdir = 1  # (k: 1=bottom, nk=top)

    status = jnp.asarray(STATUS_OK, _I)

    # ice fields of category iice (1..nCat in the source, 0..nCat-1 here)
    qitot = [qitot[iice] for iice in range(nCat)]
    qirim = [qirim[iice] for iice in range(nCat)]
    nitot = [nitot[iice] for iice in range(nCat)]
    birim = [birim[iice] for iice in range(nCat)]
    zitot = [zitot[iice] for iice in range(nCat)] if log_3momentIce else None

    zero = jnp.zeros_like(qc)

    inv_dzq = _F(1.0) / dzq  # inverse of thickness of layers
    odt = _F(1.0) / dt  # inverse model time step

    # Compute time scale factor over which to apply soft rain lambda limiter
    # (used only by the soft rain lambda limiter, which is turned off below)

    prt_liq = _F(0.0)
    prt_sol = _F(0.0)
    mflux_r = zero
    mflux_i = zero
    mu_r = zero
    ze_ice = jnp.full_like(qc, 1.0e-22)
    ze_rain = jnp.full_like(qc, 1.0e-22)
    diag_effc = jnp.full_like(qc, 10.0e-6)  # default value
    diag_effi = [jnp.full_like(qc, 25.0e-6) for _ in range(nCat)]  # default value
    diag_vmi = [zero] * nCat
    diag_di = [zero] * nCat
    diag_rhoi = [zero] * nCat
    diag_dhmax = [zero] * nCat
    diag_lami = [zero] * nCat
    diag_mui = [zero] * nCat
    diag_3d = jnp.zeros((n_diag_3d,) + qc.shape, _F)

    tmparr1 = _powf(pres * _F(1.0e-5), rd * inv_cp)
    invexn = _F(1.0) / tmparr1  # inverse Exner function array
    t = th * tmparr1  # compute temperature from theta (value at beginning of microphysics step)
    t_old = th_old * tmparr1  # compute temperature from theta (value at beginning of model time step)
    qv = jnp.maximum(qv, _F(0.0))  # clip water vapor to prevent negative values passed in

    if debug_on:
        check_values(qv, t, qc, nc, qr, nr, qitot, qirim, nitot, birim, i, it, False, 100,
                     zitot)

    # ---------------------------------------------------------------------------------!
    # k_loop_1

    # calculate some time-varying atmospheric variables
    rho = pres / (rd * t)
    inv_rho = _F(1.0) / rho
    xxlv = jnp.full_like(qc, _F(3.1484e6) - _F(2370.0) * _F(273.15))  # t(i,k), use constant Lv
    xxls = xxlv + _F(0.3337e6)
    xlf = xxls - xxlv
    # max statement added below for first calculation when t_old is zero before t_old is set at end of p3 main
    qvs = qv_sat(jnp.maximum(t_old, _F(1.0)), pres, 0)
    qvi = qv_sat(jnp.maximum(t_old, _F(1.0)), pres, 1)

    if (not log_predictSsat) or it <= 1:
        # if supersaturation is not predicted or during the first time step, then diagnose from qv and T (qvs)
        ssat = qv_old - qvs
        sup = qv_old / qvs - _F(1.0)
        supi = qv_old / qvi - _F(1.0)
    else:
        # if supersaturation is predicted then diagnose sup and supi from ssat
        sup = ssat / qvs
        supi = (ssat + qvs - qvi) / qvi

    rhofacr = _powf(rhosur * inv_rho, _F(0.54))
    rhofaci = _powf(rhosui * inv_rho, _F(0.54))
    dum = _F(1.496e-6) * _powf(t, _F(1.5)) / (t + _F(120.0))  # this is mu
    acn = g * rhow / (_F(18.0) * dum)  # 'a' parameter for droplet fallspeed (Stokes' law)

    # specify cloud droplet number (for 1-moment version)
    if not log_predictNc:
        nc = nccnst * inv_rho

    # The test below is skipped if SCPF is not used since now, if SCF>0 somewhere, then nucleation is possible.
    # If there is the possibility of nucleation or droplet activation (i.e., if RH is relatively high)
    # then calculate microphysical processes even if there is no existing condensate
    # Note only theta is updated from clipping and not temp, though temp is used for subsequent calculations.
    # This change is tiny and therefore neglected.
    log_nucleationPossible = jnp.any(
        ((t < _F(273.15)) & (supi >= _F(-0.05)))
        | ((t >= _F(273.15)) & (sup >= _F(-0.05)) & (not scpf_on))
    )

    # --- apply mass clipping if dry and mass is sufficiently small
    #    (implying all mass is expected to evaporate/sublimate in one time step)

    l_clip = (qc < qsmall) | ((qc < _F(1.0e-8)) & (sup < _F(-0.1)))
    qv = jnp.where(l_clip, qv + qc, qv)
    th = jnp.where(l_clip, th - invexn * qc * xxlv * inv_cp, th)
    qc = jnp.where(l_clip, _F(0.0), qc)
    nc = jnp.where(l_clip, _F(0.0), nc)
    log_hydrometeorsPresent = jnp.any(~l_clip)  # updated further down

    l_clip = (qr < qsmall) | ((qr < _F(1.0e-8)) & (sup < _F(-0.1)))
    qv = jnp.where(l_clip, qv + qr, qv)
    th = jnp.where(l_clip, th - invexn * qr * xxlv * inv_cp, th)
    qr = jnp.where(l_clip, _F(0.0), qr)
    nr = jnp.where(l_clip, _F(0.0), nr)
    log_hydrometeorsPresent = log_hydrometeorsPresent | jnp.any(~l_clip)  # updated further down

    for iice in range(nCat):
        l_clip = (qitot[iice] < qsmall) | ((qitot[iice] < _F(1.0e-8)) & (supi < _F(-0.1)))
        qv = jnp.where(l_clip, qv + qitot[iice], qv)
        th = jnp.where(l_clip, th - invexn * qitot[iice] * xxls * inv_cp, th)
        qitot[iice] = jnp.where(l_clip, _F(0.0), qitot[iice])
        nitot[iice] = jnp.where(l_clip, _F(0.0), nitot[iice])
        qirim[iice] = jnp.where(l_clip, _F(0.0), qirim[iice])
        birim[iice] = jnp.where(l_clip, _F(0.0), birim[iice])
        log_hydrometeorsPresent = log_hydrometeorsPresent | jnp.any(~l_clip)  # final update

        l_melt = (qitot[iice] >= qsmall) & (qitot[iice] < _F(1.0e-8)) & (t >= _F(273.15))
        qr = jnp.where(l_melt, qr + qitot[iice], qr)
        th = jnp.where(l_melt, th - invexn * qitot[iice] * xlf * inv_cp, th)
        qitot[iice] = jnp.where(l_melt, _F(0.0), qitot[iice])
        nitot[iice] = jnp.where(l_melt, _F(0.0), nitot[iice])
        qirim[iice] = jnp.where(l_melt, _F(0.0), qirim[iice])
        birim[iice] = jnp.where(l_melt, _F(0.0), birim[iice])

    # zero out zitot if there is no qitot for triple moment
    if log_3momentIce:
        zitot = [jnp.where(qitot[iice] < qsmall, _F(0.0), zitot[iice]) for iice in range(nCat)]

    if debug_on:
        check_values(qv, th * tmparr1, qc, nc, qr, nr, qitot, qirim, nitot, birim, i, it, False,
                     200, zitot)

    # first call to compute_SCPF
    SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr = compute_SCPF(
        qc + _catsum(qitot), qr, qv, qvi, pres, ktop, kbot, kdir, scpf_on, scpf_pfrac,
        scpf_resfact, False,
    )
    SCF_333 = SCF

    if scpf_on:
        log_nucleationPossible = log_nucleationPossible | (jnp.sum(SCF) >= _F(0.01))

    # jump to end of i-loop if log_nucleationPossible=.false.  (i.e. skip everything)
    l_column_active = log_nucleationPossible | log_hydrometeorsPresent
    state_333 = dict(qc=qc, nc=nc, qr=qr, nr=nr, qitot=list(qitot), qirim=list(qirim),
                     nitot=list(nitot), birim=list(birim), zitot=zitot and list(zitot), qv=qv,
                     th=th)

    # ------------------------------------------------------------------------------------------!
    #   main k-loop (for processes):

    # if relatively dry and no hydrometeors at this level, skip to end of k-loop (i.e. skip this level)
    log_exitlevel = ~((qc >= qsmall) | (qr >= qsmall) | _any_cat([q >= qsmall for q in qitot]))
    # The test below is skipped if SCPF is used since now, if SCF>0 somewhere, then nucleation is possible
    if scpf_on:
        l_skip_555 = log_exitlevel & (SCF < _F(0.01))  # i.e. skip all process rates
    else:
        l_skip_555 = log_exitlevel & (
            ((t < _F(273.15)) & (supi < _F(-0.05))) | ((t >= _F(273.15)) & (sup < _F(-0.05)))
        )  # i.e. skip all process rates
    state_555 = dict(qc=qc, nc=nc, qr=qr, nr=nr, qitot=list(qitot), qirim=list(qirim),
                     nitot=list(nitot), birim=list(birim), zitot=zitot and list(zitot), qv=qv,
                     th=th)
    l_level = ~l_skip_555

    # ----------------------------------------------------------------------
    if log_predictSsat:

        # Adjust cloud water and thermodynamics to prognostic supersaturation
        # following the method in Grabowski and Morrison (2008).
        # Note that the effects of vertical motion are assumed to dominate the
        # production term for supersaturation, and the effects are sub-grid
        # scale mixing and radiation are not explicitly included.

        dqsdt = xxlv * qvs / (rv * t * t)
        ab = _F(1.0) + dqsdt * xxlv * inv_cp
        epsilon = (qv - qvs - ssat) / ab
        epsilon = jnp.maximum(epsilon, -qc)  # limit adjustment to available water
        # don't adjust upward if subsaturated
        # otherwise this could result in positive adjustment
        # (spurious generation ofcloud water) in subsaturated conditions
        epsilon = jnp.where(ssat < _F(0.0), jnp.minimum(_F(0.0), epsilon), epsilon)

        # now do the adjustment
        l_adj = l_level & (jnp.abs(epsilon) >= _F(1.0e-15))
        qc = jnp.where(l_adj, qc + epsilon, qc)
        qv = jnp.where(l_adj, qv - epsilon, qv)
        th = jnp.where(l_adj, th + epsilon * invexn * xxlv * inv_cp, th)
        # recalculate variables if there was adjustment
        t = jnp.where(l_adj, th * _powf(_F(1.0e-5) * pres, rd * inv_cp), t)
        qvs = jnp.where(l_adj, qv_sat(t, pres, 0), qvs)
        qvi = jnp.where(l_adj, qv_sat(t, pres, 1), qvi)
        sup = jnp.where(l_adj, qv / qvs - _F(1.0), sup)
        supi = jnp.where(l_adj, qv / qvi - _F(1.0), supi)
        ssat = jnp.where(l_adj, qv - qvs, ssat)

    # ----------------------------------------------------------------------

    # skip micro process calculations except nucleation/acvtivation if there no hydrometeors are present
    # (goto 444): l_proc masks the process calculations below
    log_exitlevel = ~((qc >= qsmall) | (qr >= qsmall) | _any_cat([q >= qsmall for q in qitot]))
    l_proc = l_level & ~log_exitlevel

    # time/space varying physical variables
    mu = _F(1.496e-6) * _powf(t, _F(1.5)) / (t + _F(120.0))
    dv = _F(8.794e-5) * _powf(t, _F(1.81)) / pres
    sc = mu / (rho * dv)
    dum = _F(1.0) / (rv * _sqr(t))
    dqsdt = xxlv * qvs * dum
    dqsidt = xxls * qvi * dum
    ab = _F(1.0) + dqsdt * xxlv * inv_cp
    abi = _F(1.0) + dqsidt * xxls * inv_cp
    kap = _F(1.414e3) * mu
    # very simple temperature dependent aggregation efficiency
    eii = jnp.where(
        t < _F(253.15),
        _F(0.1),
        jnp.where(t < _F(268.15), _F(0.1) + (t - _F(253.15)) * _F(0.06), _F(1.0)),
    )  # linear ramp from 0.1 to 1 between 253.15 and 268.15 K  [note: 0.06 = (1./15.)*0.9]

    nc_dsd, mu_c, nu, lamc, lammin, lammax, cdist, cdist1 = get_cloud_dsd2(qc, nc, rho, iSCF)
    nc = jnp.where(l_proc, nc_dsd, nc)

    nr_dsd, mu_r, lamr, cdistr, logn0r = get_rain_dsd2(qr, nr, mu_r, iSPF)
    nr = jnp.where(l_proc, nr_dsd, nr)

    # initialize inverse supersaturation relaxation timescale for combined ice categories
    epsi_tot = zero

    nitot = _where_cat(l_proc, impose_max_total_Ni(jnp.stack(nitot), max_total_Ni, inv_rho),
                       nitot)

    # ice-phase process rates of each category, and ice-ice collection between categories
    # (first index the collectee, second the collector)
    qccol, nccol, qcshd, ncshdc, qrcol, nrcol, nislf, qimlt, nimlt, qwgrth, nrshdr = (
        [zero] * nCat for _ in range(11))
    epsi, rhorime_c, Eii_fact, diam_ice = ([zero] * nCat for _ in range(4))
    log_wetgrowth = [jnp.zeros_like(qc, bool)] * nCat
    nicol = [[zero] * nCat for _ in range(nCat)]
    qicol = [[zero] * nCat for _ in range(nCat)]
    f1pr16_cat = [zero] * nCat
    f1pr16 = zero  # value from the last category with ice (used by the 3-moment update)

    l_qr = qr >= qsmall
    qsat0 = _F(0.622) * e0 / (pres - e0)

    for iice in range(nCat):  # iice_loop1

        l_qitot = l_proc & (qitot[iice] >= qsmall)

        # impose lower limits to prevent taking log of # < 0
        nitot[iice] = jnp.where(l_qitot, jnp.maximum(nitot[iice], nsmall), nitot[iice])
        nr = jnp.where(l_qitot, jnp.maximum(nr, nsmall), nr)

        # compute mean-mass ice diameters (estimated; rigorous approach to be implemented later)
        dum2 = _F(500.0)  # ice density
        diam_ice[iice] = jnp.where(
            l_qitot, _powf((qitot[iice] * _F(6.0)) / (nitot[iice] * dum2 * pi), thrd), _F(0.0)
        )

        qirim_rho, birim_rho, rhop = calc_bulkRhoRime(qitot[iice], qirim[iice], birim[iice])
        qirim[iice] = jnp.where(l_qitot, qirim_rho, qirim[iice])
        birim[iice] = jnp.where(l_qitot, birim_rho, birim[iice])

        dumi, dumjj, dumii, dum1, dum4, dum5 = find_lookupTable_indices_1a(
            isize, rimsize, densize, qitot[iice], nitot[iice], qirim[iice], rhop
        )

        dumj, dum3 = find_lookupTable_indices_1b(rcollsize, qr, nr)

        if not log_3momentIce:

            # call to lookup table interpolation subroutines to get process rates
            f1pr02 = access_lookup_table(dumjj, dumii, dumi, 2, dum1, dum4, dum5)
            f1pr03 = access_lookup_table(dumjj, dumii, dumi, 3, dum1, dum4, dum5)
            f1pr04 = access_lookup_table(dumjj, dumii, dumi, 4, dum1, dum4, dum5)
            f1pr05 = access_lookup_table(dumjj, dumii, dumi, 5, dum1, dum4, dum5)
            f1pr09 = access_lookup_table(dumjj, dumii, dumi, 7, dum1, dum4, dum5)
            f1pr10 = access_lookup_table(dumjj, dumii, dumi, 8, dum1, dum4, dum5)
            f1pr14 = access_lookup_table(dumjj, dumii, dumi, 10, dum1, dum4, dum5)

            # ice-rain collection processes
            f1pr07 = jnp.where(
                l_qr,
                access_lookup_table_coll(dumjj, dumii, dumj, dumi, 1, dum1, dum3, dum4, dum5),
                0.0,
            )
            f1pr08 = jnp.where(
                l_qr,
                access_lookup_table_coll(dumjj, dumii, dumj, dumi, 2, dum1, dum3, dum4, dum5),
                0.0,
            )

        else:  # 3-moment ice

            # get G indices

            # impose lower limits to prevent taking log of # < 0
            zitot[iice] = jnp.where(l_qitot, jnp.maximum(zitot[iice], zsmall), zitot[iice])

            dumzz, dum6 = find_lookupTable_indices_1c(zsize, qitot[iice], zitot[iice])

            # call to lookup table interpolation subroutines to get process rates
            def table(index):
                return access_lookup_table_3mom(dumzz, dumjj, dumii, dumi, index, dum1, dum4,
                                                dum5, dum6)

            f1pr02 = table(2)
            f1pr03 = table(3)
            f1pr04 = table(4)
            f1pr05 = table(5)
            f1pr09 = table(7)
            f1pr10 = table(8)
            f1pr14 = table(10)
            f1pr16_cat[iice] = table(12)

            # ice-rain collection processes
            f1pr07 = jnp.where(l_qr, access_lookup_table_coll_3mom(
                dumzz, dumjj, dumii, dumj, dumi, 1, dum1, dum3, dum4, dum5, dum6), 0.0)
            f1pr08 = jnp.where(l_qr, access_lookup_table_coll_3mom(
                dumzz, dumjj, dumii, dumj, dumi, 2, dum1, dum3, dum4, dum5, dum6), 0.0)

        # adjust Ni if needed to make sure mean size is in bounds (i.e. apply lambda limiters)
        #  note: the inv_Qmin (f1pr09) and inv_Qmax (f1pr10) are normalized, thus the
        #  max[min] values of nitot are obtained from multiplying these values by qitot.
        nitot[iice] = jnp.where(l_qitot, jnp.minimum(nitot[iice], f1pr09 * qitot[iice]),
                                nitot[iice])
        nitot[iice] = jnp.where(l_qitot, jnp.maximum(nitot[iice], f1pr10 * qitot[iice]),
                                nitot[iice])

        # adjust Zitot to make sure mu is in bounds
        # note that the Zmax and Zmin are normalized and thus need to be multiplied by existing Q
        if log_3momentIce:
            dum1 = _F(6.0) / (f1pr16_cat[iice] * pi) * qitot[iice]  # estimate of moment3
            tmp1 = G_of_mu(_F(0.0))
            tmp2 = G_of_mu(_F(20.0))
            zitot[iice] = jnp.where(
                l_qitot, jnp.minimum(zitot[iice], tmp1 * _sqr(dum1) / nitot[iice]), zitot[iice])
            zitot[iice] = jnp.where(
                l_qitot, jnp.maximum(zitot[iice], tmp2 * _sqr(dum1) / nitot[iice]), zitot[iice])
            f1pr16 = jnp.where(l_qitot, f1pr16_cat[iice], f1pr16)

        # Determine additional collection efficiency factor to be applied to ice-ice collection.
        # The computed values of qicol and nicol are multipiled by Eii_fact to gradually shut off collection
        # if the ice in iice is highly rimed.
        tmp1 = qirim[iice] / jnp.where(qitot[iice] > _F(0.0), qitot[iice], _F(1.0))  # rime mass fraction
        Eii_fact[iice] = jnp.where(
            qirim[iice] > _F(0.0),
            jnp.where(
                tmp1 < _F(0.6),
                _F(1.0),
                # linear ramp from 1 to 0 for Fr between 0.6 and 0.9
                jnp.where(tmp1 < _F(0.9), _F(1.0) - (tmp1 - _F(0.6)) / _F(0.3), _F(0.0)),
            ),
            _F(1.0),
        )

        # ----------------------------------------------------------------------
        # Begin calculations of microphysical processes

        # ......................................................................
        # ice processes
        # ......................................................................

        # .......................
        # collection of droplets

        # here we multiply rates by air density, air density fallspeed correction
        # factor, and collection efficiency since these parameters are not
        # included in lookup table calculations
        # for T < 273.15, assume collected cloud water is instantly frozen
        # note 'f1pr' values are normalized, so we need to multiply by N

        l_coll = l_qitot & (qc >= qsmall)
        collection = rhofaci * f1pr04 * qc * eci * rho * nitot[iice] * iSCF
        number_collection = rhofaci * f1pr04 * nc * eci * rho * nitot[iice] * iSCF
        qccol[iice] = jnp.where(l_coll & (t <= _F(273.15)), collection, 0.0)
        nccol[iice] = jnp.where(l_coll, number_collection, 0.0)

        # for T > 273.15, assume cloud water is collected and shed as rain drops
        # sink for cloud water mass and number, note qcshed is source for rain mass
        qcshd[iice] = jnp.where(l_coll & (t > _F(273.15)), collection, 0.0)
        # source for rain number, assume 1 mm drops are shed
        ncshdc[iice] = qcshd[iice] * _F(1.923e6)

        # ....................
        # collection of rain

        # here we multiply rates by air density, air density fallspeed correction
        # factor, collection efficiency, and n0r since these parameters are not
        # included in lookup table calculations

        # for T < 273.15, assume all collected rain mass freezes
        # note this is a sink for rain mass and number and a source
        # for ice mass

        # note 'f1pr' values are normalized, so we need to multiply by N

        # note: f1pr08 and logn0r are already calculated as log_10
        l_coll = l_qitot & l_qr
        qrcol[iice] = jnp.where(
            l_coll & (t <= _F(273.15)),
            _powf(_F(10.0), f1pr08 + logn0r) * rho * rhofaci * eri * nitot[iice] * iSCF
            * (SPF - SPF_clr),
            0.0,
        )
        # for T > 273.15, assume collected rain number is shed as
        # 1 mm drops
        # note that melting of ice number is scaled to the loss
        # rate of ice mass due to melting
        # collection of rain above freezing does not impact total rain mass
        # (rain number sink due to collection for both temperature ranges)
        nrcol[iice] = jnp.where(
            l_coll,
            _powf(_F(10.0), f1pr07 + logn0r) * rho * rhofaci * eri * nitot[iice] * iSCF
            * (SPF - SPF_clr),
            0.0,
        )
        # for now neglect shedding of ice collecting rain above freezing, since snow is
        # not expected to shed in these conditions (though more hevaily rimed ice would be
        # expected to lead to shedding)

        # ...................................
        # collection between ice categories

        if iice >= 1:

            for catcoll in range(iice):
                l_pair = l_qitot & (qitot[catcoll] >= qsmall)

                # first, calculate collection of catcoll category by iice category

                (dumi, dumii, dumjj, dumic, dumiic, dumjjc,
                 dum1, dum4, dum5, dum1c, dum4c, dum5c) = find_lookupTable_indices_2(
                    iisize, rimsize, densize, qitot[iice], qitot[catcoll], nitot[iice],
                    nitot[catcoll], qirim[iice], qirim[catcoll], birim[iice], birim[catcoll])

                f1pr17 = access_lookup_table_colli(dumjjc, dumiic, dumic, dumjj, dumii, dumi, 1,
                                                   dum1c, dum4c, dum5c, dum1, dum4, dum5)
                f1pr18 = access_lookup_table_colli(dumjjc, dumiic, dumic, dumjj, dumii, dumi, 2,
                                                   dum1c, dum4c, dum5c, dum1, dum4, dum5)

                # note: need to multiply by air density, air density fallspeed correction factor,
                #       and N of the collectee and collector categories for process rates nicol and qicol,
                #       first index is the collectee, second is the collector
                rate_n = f1pr17 * rhofaci * rhofaci * rho * nitot[catcoll] * nitot[iice] * iSCF
                rate_q = f1pr18 * rhofaci * rhofaci * rho * nitot[catcoll] * nitot[iice] * iSCF

                rate_n = eii * Eii_fact[iice] * rate_n
                rate_q = eii * Eii_fact[iice] * rate_q
                rate_n = jnp.minimum(rate_n, nitot[catcoll] * odt)
                rate_q = jnp.minimum(rate_q, qitot[catcoll] * odt)
                nicol[catcoll][iice] = jnp.where(l_pair, rate_n, nicol[catcoll][iice])
                qicol[catcoll][iice] = jnp.where(l_pair, rate_q, qicol[catcoll][iice])

                # second, calculate collection of iice category by catcoll category

                # needed to force consistency between qirim(catcoll) and birim(catcoll) (not for rhop)
                qirim_rho, birim_rho, rhop = calc_bulkRhoRime(qitot[catcoll], qirim[catcoll],
                                                              birim[catcoll])
                qirim[catcoll] = jnp.where(l_pair, qirim_rho, qirim[catcoll])
                birim[catcoll] = jnp.where(l_pair, birim_rho, birim[catcoll])

                (dumi, dumii, dumjj, dumic, dumiic, dumjjc,
                 dum1, dum4, dum5, dum1c, dum4c, dum5c) = find_lookupTable_indices_2(
                    iisize, rimsize, densize, qitot[catcoll], qitot[iice], nitot[catcoll],
                    nitot[iice], qirim[catcoll], qirim[iice], birim[catcoll], birim[iice])

                f1pr17 = access_lookup_table_colli(dumjjc, dumiic, dumic, dumjj, dumii, dumi, 1,
                                                   dum1c, dum4c, dum5c, dum1, dum4, dum5)

                f1pr18 = access_lookup_table_colli(dumjjc, dumiic, dumic, dumjj, dumii, dumi, 2,
                                                   dum1c, dum4c, dum5c, dum1, dum4, dum5)

                rate_n = f1pr17 * rhofaci * rhofaci * rho * nitot[iice] * nitot[catcoll] * iSCF
                rate_q = f1pr18 * rhofaci * rhofaci * rho * nitot[iice] * nitot[catcoll] * iSCF

                # note: Eii_fact applied to the collector category
                rate_n = eii * Eii_fact[catcoll] * rate_n
                rate_q = eii * Eii_fact[catcoll] * rate_q
                rate_n = jnp.minimum(rate_n, nitot[iice] * odt)
                rate_q = jnp.minimum(rate_q, qitot[iice] * odt)
                nicol[iice][catcoll] = jnp.where(l_pair, rate_n, nicol[iice][catcoll])
                qicol[iice][catcoll] = jnp.where(l_pair, rate_q, qicol[iice][catcoll])

        # .............................................
        # self-collection of ice (in a given category)

        # here we multiply rates by collection efficiency, air density,
        # and air density correction factor since these are not included
        # in the lookup table calculations
        # note 'f1pr' values are normalized, so we need to multiply by N

        nislf[iice] = jnp.where(
            l_qitot, f1pr03 * rho * eii * Eii_fact[iice] * rhofaci * nitot[iice], 0.0)

        # ............................................................
        # melting

        # need to add back accelerated melting due to collection of ice mass by rain (pracsw1)
        # note 'f1pr' values are normalized, so we need to multiply by N

        ventilation = f1pr05 + f1pr14 * _powf(sc, thrd) * _powf(rhofaci * rho / mu, _F(0.5))
        # currently enhanced melting from collision is neglected
        dum = _F(0.0)
        # include RH dependence
        rate = (
            ventilation
            * ((t - _F(273.15)) * kap - rho * xxlv * dv * (qsat0 - Qv_cld))
            * _F(2.0) * pi / xlf
            + dum
        ) * nitot[iice]
        l_melt = l_qitot & (t > _F(273.15))
        qimlt[iice] = jnp.where(l_melt, jnp.maximum(rate, _F(0.0)), 0.0)
        nimlt[iice] = jnp.where(
            l_melt, qimlt[iice] * (nitot[iice] / jnp.where(l_melt, qitot[iice], _F(1.0))), 0.0)

        # ............................................................
        # calculate wet growth

        # similar to Musil (1970), JAS
        # note 'f1pr' values are normalized, so we need to multiply by N

        l_wet = l_qitot & (qc + qr >= _F(1.0e-6)) & (t < _F(273.15))
        rate = (
            ventilation * _F(2.0) * pi
            * (rho * xxlv * dv * (qsat0 - Qv_cld) - (t - _F(273.15)) * kap)
            / (xlf + cpw * (t - _F(273.15)))
        ) * nitot[iice]
        qwgrth[iice] = jnp.where(l_wet, jnp.maximum(rate, _F(0.0)), 0.0)
        # calculate shedding for wet growth
        dum = jnp.maximum(_F(0.0), (qccol[iice] + qrcol[iice]) - qwgrth[iice])
        log_wetgrowth[iice] = l_wet & (dum >= _F(1.0e-10))
        nrshdr[iice] = jnp.where(log_wetgrowth[iice], nrshdr[iice] + dum * _F(1.923e6), 0.0)  # 1/5.2e-7, 5.2e-7 is the mass of a 1 mm raindrop
        l_shed = log_wetgrowth[iice] & ((qccol[iice] + qrcol[iice]) >= _F(1.0e-10))
        dum1 = _F(1.0) / jnp.where(l_shed, qccol[iice] + qrcol[iice], _F(1.0))
        qcshd[iice] = jnp.where(l_shed, qcshd[iice] + dum * qccol[iice] * dum1, qcshd[iice])
        qccol_shed = qccol[iice] - dum * qccol[iice] * dum1
        qrcol[iice] = jnp.where(l_shed, qrcol[iice] - dum * qrcol[iice] * dum1, qrcol[iice])
        qccol[iice] = jnp.where(l_shed, qccol_shed, qccol[iice])
        # densify due to wet growth: log_wetgrowth

        # -----------------------------
        # calcualte total inverse ice relaxation timescale combined for all ice categories
        # note 'f1pr' values are normalized, so we need to multiply by N
        epsi[iice] = jnp.where(
            l_qitot & (t < _F(273.15)), (ventilation * _F(2.0) * pi * rho * dv) * nitot[iice],
            0.0)
        epsi_tot = epsi_tot + epsi[iice]

        # .........................
        # calculate rime density

        # NOTE: Tc (ambient) is assumed for the surface temperature.  Technically,
        # we should diagose graupel surface temperature from heat balance equation.
        # (but the ambient temperature is a reasonable approximation; tests show
        # very little sensitivity to different assumed values, Milbrandt and Morrison 2012).

        # Compute rime density: (based on parameterization of Cober and List, 1993 [JAS])
        # for simplicty use mass-weighted ice and droplet/rain fallspeeds

        #  NOTE:  condition applicable for cloud only; modify when rain is added back
        # get mass-weighted mean ice fallspeed
        vtrmi1 = f1pr02 * rhofaci
        iTc = _F(1.0) / jnp.minimum(_F(-0.001), t - _F(273.15))

        # cloud:
        # droplet fall speed
        # (use Stokes' formulation (thus use analytic solution)
        Vt_qc = acn * _gammaf(_F(4.0) + bcn + mu_c) / (_powf(lamc, bcn) * _gammaf(mu_c + _F(4.0)))
        # use mass-weighted mean size
        D_c = (mu_c + _F(4.0)) / lamc
        V_impact = jnp.abs(vtrmi1 - Vt_qc)
        Ri = -(_F(0.5e6) * D_c) * V_impact * iTc
        Ri = jnp.maximum(_F(1.0), jnp.minimum(Ri, _F(12.0)))
        rhorime_cloud = jnp.where(
            Ri <= _F(8.0),
            (_F(0.051) + _F(0.114) * Ri - _F(0.0055) * _sqr(Ri)) * _F(1000.0),
            # for Ri > 8 assume a linear fit between 8 and 12,
            # rhorime = 900 kg m-3 at Ri = 12
            # this is somewhat ad-hoc but allows a smoother transition
            # in rime density up to wet growth
            _F(611.0) + _F(72.25) * (Ri - _F(8.0)),
        )
        # rain:
        # assume rime density for rain collecting ice is 900 kg/m3
        rhorime_c[iice] = jnp.where(
            (qccol[iice] >= qsmall) & (t < _F(273.15)) & (qc >= qsmall), rhorime_cloud,
            _F(400.0))

    # ............................................................
    # contact and immersion freezing droplets

    # contact freezing currently turned off
    l_frz = l_proc & (qc >= qsmall) & (t <= _F(269.15))
    # for future: calculate gamma(mu_c+4) in one place since its used multiple times
    dum = _F(1.0) / lamc
    dum = dum * dum * dum
    tmp1 = cdist1 * _expf(aimm * (_F(273.15) - t))
    Q_nuc = cons6 * _gammaf(_F(7.0) + mu_c) * tmp1 * (dum * dum)
    N_nuc = cons5 * _gammaf(mu_c + _F(4.0)) * tmp1 * dum

    if nCat > 1:
        # determine destination ice-phase category:
        dum1 = _F(900.0)  # density of new ice
        D_new = _powf((Q_nuc * _F(6.0)) / (pi * dum1 * N_nuc), thrd)
        iice_dest = icecat_destination([q * iSCF for q in qitot], diam_ice, D_new, deltaD_init)
    else:
        iice_dest = 0
    qcheti = [jnp.where(l_frz & (iice_dest == iice), Q_nuc, 0.0) for iice in range(nCat)]
    ncheti = [jnp.where(l_frz & (iice_dest == iice), N_nuc, 0.0) for iice in range(nCat)]

    # ............................................................
    # immersion freezing of rain
    # for future: get rid of log statements below for rain freezing

    l_frz = l_proc & (qr * iSPF >= qsmall) & (t <= _F(269.15))
    tmpdbl1 = jnp.exp(jnp.asarray(
        _logf(cdistr) + _logf(_gammaf(_F(7.0) + mu_r)) - _F(6.0) * _logf(lamr), _D))
    tmpdbl2 = jnp.exp(jnp.asarray(
        _logf(cdistr) + _logf(_gammaf(mu_r + _F(4.0))) - _F(3.0) * _logf(lamr), _D))
    tmpdbl3 = jnp.exp(jnp.asarray(aimm * (_F(273.15) - t), _D))
    Q_nuc = cons6 * (tmpdbl1 * tmpdbl3).astype(_F) * SPF
    N_nuc = cons5 * (tmpdbl2 * tmpdbl3).astype(_F) * SPF

    if nCat > 1:
        # determine destination ice-phase category:
        dum1 = _F(900.0)  # density of new ice
        D_new = _powf((Q_nuc * _F(6.0)) / (pi * dum1 * N_nuc), thrd)
        iice_dest = icecat_destination([q * iSCF for q in qitot], diam_ice, D_new, deltaD_init)
    else:
        iice_dest = 0
    qrheti = [jnp.where(l_frz & (iice_dest == iice), Q_nuc, 0.0) for iice in range(nCat)]
    nrheti = [jnp.where(l_frz & (iice_dest == iice), N_nuc, 0.0) for iice in range(nCat)]

    # ......................................
    # rime splintering (Hallet-Mossop 1974)

    qrmul = [zero] * nCat
    nimul = [zero] * nCat

    if log_hmossopOn:

        if nCat > 1:
            # determine destination ice-phase category
            D_new = jnp.full_like(qc, 10.0e-6)  # assumes ice crystals from rime splintering are tiny
            iice_dest = icecat_destination([q * iSCF for q in qitot], diam_ice, D_new,
                                           deltaD_init)
        else:
            iice_dest = 0

        for iice in range(nCat):  # iice_loop_HM

            # rime splintering occurs from accretion by large ice, assume a threshold
            # mean mass size of 4 mm (ad-hoc, could be modified)
            l_hm = (l_proc & (qitot[iice] >= qsmall) & (diam_ice[iice] >= _F(4000.0e-6))
                    & ((qccol[iice] > _F(0.0)) | (qrcol[iice] > _F(0.0))))

            dum = jnp.where(
                t > _F(270.15), _F(0.0),
                jnp.where(t > _F(268.15), (_F(270.15) - t) * _F(0.5),
                          jnp.where(t >= _F(265.15), (t - _F(265.15)) * thrd, _F(0.0))))

            # rime splintering from riming of large drops (> 25 microns diameter)
            # for simplicitly it is assumed that all accreted rain contributes to splintering,
            # but accreted cloud water does not - hence why the code is commented out above
            dum1 = _F(35.0e4) * qrcol[iice] * dum * _F(1000.0)  # 1000 is to convert kg to g
            dum2 = dum1 * piov6 * _F(900.0) * _cube(_F(10.0e-6))  # assume 10 micron splinters
            qrcol_hm = qrcol[iice] - dum2  # subtract splintering from rime mass transfer
            l_neg = qrcol_hm < _F(0.0)
            dum2 = jnp.where(l_neg, qrcol_hm, dum2)
            qrcol_hm = jnp.where(l_neg, _F(0.0), qrcol_hm)
            qrcol[iice] = jnp.where(l_hm, qrcol_hm, qrcol[iice])

            for dest in range(nCat):
                l_dest = l_hm & (iice_dest == dest)
                qrmul[dest] = jnp.where(l_dest, qrmul[dest] + dum2, qrmul[dest])
                nimul[dest] = jnp.where(
                    l_dest, nimul[dest] + dum2 / (piov6 * _F(900.0) * _cube(_F(10.0e-6))),
                    nimul[dest])

    # contact freezing is not used
    qchetc = [zero] * nCat
    nchetc = [zero] * nCat
    qrhetc = [zero] * nCat
    nrhetc = [zero] * nCat

    # ....................................................
    # condensation/evaporation and deposition/sublimation
    #   (use semi-analytic formulation)

    # calculate rain evaporation including ventilation
    revap = jnp.asarray(revap_table)
    dumii_r, dumjj_r, dum1, rdumii, rdumjj, inv_dum3 = find_lookupTable_indices_3(mu_r, lamr)
    # interpolate value at mu_r
    dum1 = revap[dumii_r - 1, dumjj_r - 1] + (rdumii - _real(dumii_r)) * (
        revap[dumii_r, dumjj_r - 1] - revap[dumii_r - 1, dumjj_r - 1]
    )
    # interoplate value at mu_r+1
    dum2 = revap[dumii_r - 1, dumjj_r] + (rdumii - _real(dumii_r)) * (
        revap[dumii_r, dumjj_r] - revap[dumii_r - 1, dumjj_r]
    )
    # final interpolation
    dum = dum1 + (rdumjj - _real(dumjj_r)) * (dum2 - dum1)

    epsr = jnp.where(
        qr * iSPF >= qsmall,
        _F(2.0) * pi * cdistr * rho * dv
        * (f1r * _gammaf(mu_r + _F(2.0)) / lamr
           + f2r * _powf(rho / mu, _F(0.5)) * _powf(sc, thrd) * dum),
        0.0,
    )

    epsc = jnp.where(qc >= qsmall, _F(2.0) * pi * rho * dv * cdist, 0.0)

    oabi = _F(1.0) / abi
    xx = jnp.where(
        t < _F(273.15),
        epsc + epsr + epsi_tot * (_F(1.0) + xxls * inv_cp * dqsdt) * oabi,
        epsc + epsr,
    )

    dumqvi = qvi  # no modification due to latent heating

    # 'A' term including ice (Bergeron process)
    # note: qv and T tendencies due to mixing and radiation are
    # currently neglected --> assumed to be much smaller than cooling
    # due to vertical motion which IS included

    # The equivalent vertical velocity is set to be consistent with dT/dt
    # since -g/cp*dum = dT/dt therefore dum = -cp/g*dT/dt
    # note this formulation for dT/dt is not exact since pressure
    # may change and t and t_old were both diagnosed using the current pressure
    # errors from this assumption are small
    dum = -cp / g * (t - t_old) * odt

    aaa = jnp.where(
        t < _F(273.15),
        (qv - qv_old) * odt - dqsdt * (-dum * g * inv_cp)
        - (qvs - dumqvi) * (_F(1.0) + xxls * inv_cp * dqsdt) * oabi * epsi_tot,
        (qv - qv_old) * odt - dqsdt * (-dum * g * inv_cp),
    )

    xx = jnp.maximum(_F(1.0e-20), xx)  # set lower bound on xx to prevent division by zero
    oxx = _F(1.0) / xx

    if not scpf_on:
        ssat_cld = ssat
        ssat_r = ssat
        sup_cld = sup
        sup_r = sup
        supi_cld = supi
    else:
        ssat_cld = Qv_cld - qvs  # in-cloud  sub/sur-saturation w.r.t. liq
        ssat_clr = Qv_clr - qvs  # clear-sky sub/sur-saturation w.r.t. liq
        # mix of in-cloud/clearsky sub/sur-saturation w.r.t. liqfor rain:
        ssat_r = ssat_cld * (SPF - SPF_clr) + ssat_clr * SPF_clr
        sup_r = ssat_r / qvs
        sup_cld = ssat_cld / qvs  # in-cloud  sub/sur-saturation w.r.t. liq in %
        supi_cld = Qv_cld / qvi - _F(1.0)  # in-cloud  sub/sur-saturation w.r.t. ice in %

    relax = _F(1.0) - jnp.exp(-jnp.asarray(xx * dt, _D)).astype(_F)
    qccon = jnp.where(
        qc >= qsmall,
        (aaa * epsc * oxx + (ssat_cld * SCF - aaa * oxx) * odt * epsc * oxx * relax) / ab,
        0.0,
    )
    qrcon = jnp.where(
        qr >= qsmall,
        (aaa * epsr * oxx + (ssat_r * SPF - aaa * oxx) * odt * epsr * oxx * relax) / ab,
        0.0,
    )

    # evaporate instantly for very small water contents
    qccon = jnp.where((sup_cld < _F(-0.001)) & (qc < _F(1.0e-12)), -qc * odt, qccon)
    qrcon = jnp.where((sup_r < _F(-0.001)) & (qr < _F(1.0e-12)), -qr * odt, qrcon)

    qcevp = jnp.where(qccon < _F(0.0), -qccon, 0.0)
    qccon = jnp.where(qccon < _F(0.0), _F(0.0), qccon)

    l_evap = qrcon < _F(0.0)
    qrevp = jnp.where(l_evap, -qrcon, 0.0)
    nrevp = jnp.where(l_evap, qrevp * (nr / jnp.where(l_evap, qr, _F(1.0))), 0.0)
    # nrevp = nrevp*exp(-0.2*mu_r(i,k))  !add mu dependence [Seifert (2008), neglecting size dependence]
    qrcon = jnp.where(l_evap, _F(0.0), qrcon)

    qidep = [zero] * nCat
    qisub = [zero] * nCat
    nisub = [zero] * nCat
    for iice in range(nCat):  # iice_loop_depsub

        # note: diffusional growth/decay rate: (stored as 'qidep' temporarily; may go to qisub below)
        rate = jnp.where(
            (qitot[iice] >= qsmall) & (t < _F(273.15)),
            (aaa * epsi[iice] * oxx
             + (ssat_cld * SCF - aaa * oxx) * odt * epsi[iice] * oxx * relax) * oabi
            + (qvs - dumqvi) * epsi[iice] * oabi,
            0.0,
        )

        # for very small ice contents in dry air, sublimate all ice instantly
        rate = jnp.where((supi_cld < _F(-0.001)) & (qitot[iice] < _F(1.0e-12)),
                         -qitot[iice] * odt, rate)

        # note: 'clbfact_dep' and 'clbfact_sub' calibration factors for ice deposition and sublimation
        #   These are adjustable ad hoc factors used to increase or decrease deposition and/or
        #   sublimation rates.  The representation of the ice capacitances are highly simplified
        #   and the appropriate values in the diffusional growth equation are uncertain.

        l_sub = rate < _F(0.0)
        # note: limit to saturation adjustment (for dep and subl) is applied later
        qisub[iice] = jnp.where(l_sub, jnp.minimum(-rate * clbfact_sub, qitot[iice] * dt), 0.0)
        nisub[iice] = jnp.where(
            l_sub, qisub[iice] * (nitot[iice] / jnp.where(l_sub, qitot[iice], _F(1.0))), 0.0)
        qidep[iice] = jnp.where(l_sub, _F(0.0), rate * clbfact_dep)

    # 444 continue: rates of the process section above are zero at skipped levels
    def proc_only(rates):
        return [jnp.where(l_proc, rate, 0.0) for rate in rates]

    qccol, nccol, qcshd, ncshdc, qrcol, nrcol, nislf, qimlt, nimlt, qwgrth, nrshdr = (
        proc_only(rates) for rates in (qccol, nccol, qcshd, ncshdc, qrcol, nrcol, nislf, qimlt,
                                       nimlt, qwgrth, nrshdr))
    qidep, qisub, nisub = (proc_only(rates) for rates in (qidep, qisub, nisub))
    nicol = [proc_only(rates) for rates in nicol]
    qicol = [proc_only(rates) for rates in qicol]
    qccon, qrcon, qcevp, qrevp, nrevp, epsi_tot = proc_only(
        (qccon, qrcon, qcevp, qrevp, nrevp, epsi_tot))
    log_wetgrowth = [l_proc & l_wet_cat for l_wet_cat in log_wetgrowth]
    rhorime_c = [jnp.where(l_proc, rho_c, _F(400.0)) for rho_c in rhorime_c]

    # ................................................................
    # deposition/condensation-freezing nucleation
    #   (allow ice nucleation if T < -15 C and > 5% ice supersaturation)

    if not scpf_on:
        sup_cld = sup
        supi_cld = supi
    else:
        supi_cld = Qv_cld / qvi - _F(1.0)  # in-cloud  sub/sur-saturation w.r.t. ice in %
        sup_cld = Qv_cld / qvs - _F(1.0)  # in-cloud  sub/sur-saturation w.r.t. liq in %

    l_nuc = (t < _F(258.15)) & (supi_cld >= _F(0.05))
    # dum = exp(-0.639+0.1296*100.*supi(i,k))*1000.*inv_rho(i,k)        !Meyers et al. (1992)
    dum = _F(0.005) * _expf(_F(0.304) * (_F(273.15) - t)) * _F(1000.0) * inv_rho  # Cooper (1986)
    dum = jnp.minimum(dum, _F(100.0e3) * inv_rho * SCF)
    N_nuc = jnp.maximum(_F(0.0), (dum - _catsum(nitot)) * odt)
    l_nuc = l_nuc & (N_nuc >= _F(1.0e-20))
    Q_nuc = jnp.maximum(_F(0.0), (dum - _catsum(nitot)) * mi0 * odt)
    if nCat > 1:
        # determine destination ice-phase category:
        dum1 = _F(900.0)  # density of new ice
        D_new = _powf((Q_nuc * _F(6.0)) / (pi * dum1 * N_nuc), thrd)
        iice_dest = icecat_destination([q * iSCF for q in qitot], diam_ice, D_new, deltaD_init)
    else:
        iice_dest = 0
    qinuc = [jnp.where(l_nuc & (iice_dest == iice), Q_nuc, 0.0) for iice in range(nCat)]
    ninuc = [jnp.where(l_nuc & (iice_dest == iice), N_nuc, 0.0) for iice in range(nCat)]

    # .................................................................
    # droplet activation

    qcnuc = zero
    ncnuc = zero

    # for specified Nc, make sure droplets are present if conditions are supersaturated
    # note that this is also applied at the first time step
    # this is not applied at the first time step, since saturation adjustment is applied at the first step

    if (not log_predictNc) and it > 1:
        l_act = sup_cld > _F(1.0e-6)
        dum = nccnst * inv_rho * cons7 - qc
        dum = jnp.maximum(_F(0.0), dum * iSCF)  # in-cloud value
        dumqvs = qv_sat(t, pres, 0)
        dqsdt_act = xxlv * dumqvs / (rv * t * t)
        ab_act = _F(1.0) + dqsdt_act * xxlv * inv_cp
        dum = jnp.minimum(dum, (Qv_cld - dumqvs) / ab_act)  # limit overdepletion of supersaturation
        qcnuc = jnp.where(l_act, dum * odt * SCF, qcnuc)

    if log_predictNc:
        # for predicted Nc, calculate activation explicitly from supersaturation
        # note that this is also applied at the first time step
        l_act = sup_cld > _F(1.0e-6)
        dum1 = _F(1.0) / _powf(bact, _F(0.5))
        sigvl = _F(0.0761) - _F(1.55e-4) * (t - _F(273.15))
        aact = _F(2.0) * mw / (rhow * rr * t) * sigvl
        sm1 = _F(2.0) * dum1 * _powf(aact * thrd * inv_rm1, _F(1.5))
        sm2 = _F(2.0) * dum1 * _powf(aact * thrd * inv_rm2, _F(1.5))
        sup_act = jnp.where(l_act, sup_cld, _F(1.0))
        uu1 = _F(2.0) * _logf(sm1 / sup_act) / (_F(4.242) * _logf(sig1))
        uu2 = _F(2.0) * _logf(sm2 / sup_act) / (_F(4.242) * _logf(sig2))
        dum1 = nanew1 * _F(0.5) * (_F(1.0) - DERF(uu1))  # activated number in kg-1 mode 1
        dum2 = nanew2 * _F(0.5) * (_F(1.0) - DERF(uu2))  # activated number in kg-1 mode 2
        # make sure this value is not greater than total number of aerosol
        dum2 = jnp.minimum((nanew1 + nanew2), dum1 + dum2)
        dum2 = (dum2 - nc * iSCF) * odt * SCF
        dum2 = jnp.maximum(_F(0.0), dum2)
        ncnuc = jnp.where(l_act, dum2, 0.0)
        # don't include mass increase from droplet activation during first time step
        # since this is already accounted for by saturation adjustment below
        if it <= 1:
            qcnuc = zero
        else:
            qcnuc = jnp.where(l_act, ncnuc * cons7, 0.0)

    # ................................................................
    # saturation adjustment to get initial cloud water

    # This is only called once at the beginning of the simulation
    # to remove any supersaturation in the intial conditions

    if it <= 1:
        dumt = th * _powf(pres * _F(1.0e-5), rd * inv_cp)
        dumqv = Qv_cld
        dumqvs = qv_sat(dumt, pres, 0)
        dums = dumqv - dumqvs
        qccon = dums / (_F(1.0) + _sqr(xxlv) * dumqvs / (cp * rv * _sqr(dumt))) * odt * SCF
        qccon = jnp.maximum(_F(0.0), qccon)
        qccon = jnp.where(qccon <= _F(1.0e-7), _F(0.0), qccon)
        # sensitivity, modify to adjust qv and T but don't add to cloud water
        qv = qv - qccon * dt
        th = th + invexn * qccon * xxlv * inv_cp * dt
        qccon = zero

    # ................................................................
    # cm4_project: Seifert and Onishi (2016) turbulence enhancement factors (=1 if off)

    fkcc = _F(1.0)
    eta_so16 = _F(1.0)
    if log_turbcoal:
        fkcc = so16_kcc_fac(qc, nc, nu, _F(so16_epsfac) * diss)
        eta_so16 = so16_eta(qr, nr, _F(so16_epsfac) * diss)
    if n_diag_3d >= n_p3diag_3d:
        diag_3d = diag_3d.at[0].set(jnp.where(qc >= _F(1.0e-8), fkcc, diag_3d[0]))
        diag_3d = diag_3d.at[1].set(jnp.where(qr >= qsmall, eta_so16, diag_3d[1]))

    # ................................................................
    # autoconversion

    qc_not_small_1 = qc >= _F(1.0e-8)
    qc_safe = jnp.where(qc_not_small_1, qc, _F(1.0))
    ncautr = zero

    if iparam == 1:

        # Seifert and Beheng (2001)
        dum = _F(1.0) - qc * iSCF / (qc * iSCF + qr * iSPF * (SPF - SPF_clr))
        dum1 = _F(600.0) * _powf(dum, _F(0.68)) * _cube(_F(1.0) - _powf(dum, _F(0.68)))
        # cm4_project: constant fixed from 1.9230769e-5 to 1.9230769e+5 = 1/(20 x*), with
        # x* = 2.6e-7 g in the cgs units used here (cf. SB2001 Eq. 4). The old value made
        # autoconversion 1e10 too small.
        qcaut = (
            kc * _F(1.9230769e5) * (nu + _F(2.0)) * (nu + _F(4.0)) / _sqr(nu + _F(1.0))
            * _pow4(rho * qc * iSCF * _F(1.0e-3))
            / _sqr(rho * nc * iSCF * _F(1.0e-6))
            * (_F(1.0) + dum1 / _sqr(_F(1.0) - dum))
            * _F(1000.0) * inv_rho * SCF
        )
        ncautc = qcaut * _F(7.6923076e9)
        # SO16 turbulence enhancement of kcc
        qcaut = qcaut * fkcc
        ncautc = ncautc * fkcc

    elif iparam == 2:

        # Beheng (1994)
        qcaut_low = (
            _F(6.0e28) * inv_rho * _powf(mu_c, _F(-1.7))
            * _powf(_F(1.0e-6) * rho * nc * iSCF, _F(-3.3))
            * _powf(_F(1.0e-3) * rho * qc * iSCF, _F(4.7))
            * SCF
        )
        # 2D interpolation of tabled logarithmic values
        dum = _F(41.46) + (nc * iSCF * _F(1.0e-6) * rho - _F(100.0)) * (_F(37.53) - _F(41.46)) * _F(5.0e-3)
        dum1 = _F(39.36) + (nc * iSCF * _F(1.0e-6) * rho - _F(100.0)) * (_F(30.72) - _F(39.36)) * _F(5.0e-3)
        qcaut = dum + (mu_c - _F(5.0)) * (dum1 - dum) * _F(0.1)
        # 1000/rho is for conversion from g cm-3/s to kg/kg
        qcaut = (
            _expf(qcaut) * _powf(_F(1.0e-3) * rho * qc * iSCF, _F(4.7))
            * _F(1000.0) * inv_rho * SCF
        )
        qcaut = jnp.where(nc * rho * _F(1.0e-6) < _F(100.0), qcaut_low, qcaut)
        ncautc = _F(7.7e9) * qcaut

    else:

        # Khroutdinov and Kogan (2000)
        dum = qc * iSCF
        qcaut = (
            _F(1350.0) * _powf(dum, _F(2.47))
            * _powf(nc * iSCF * _F(1.0e-6) * rho, _F(-1.79)) * SCF
        )
        # note: ncautr is change in Nr; ncautc is change in Nc
        ncautr = jnp.where(qc_not_small_1, qcaut * cons3, 0.0)
        ncautc = qcaut * nc / qc_safe

    ncautc = jnp.where(qcaut == _F(0.0), _F(0.0), ncautc)
    qcaut = jnp.where(ncautc == _F(0.0), _F(0.0), qcaut)
    qcaut = jnp.where(qc_not_small_1, qcaut, 0.0)
    ncautc = jnp.where(qc_not_small_1, ncautc, 0.0)

    # ............................
    # self-collection of droplets

    if iparam == 1:
        # Seifert and Beheng (2001)
        # cm4_project: the SB2001 autoconversion number sink (+ncautc) is added after the
        # (optional) SO16 enhancement so that it is counted only once
        ncslf_pure = (
            -kc * _sqr(_F(1.0e-3) * rho * qc * iSCF) * (nu + _F(2.0)) / (nu + _F(1.0))
            * _F(1.0e6) * inv_rho * SCF
        )
        if log_so16_scc:
            ncslf_pure = ncslf_pure * fkcc
        ncslf = ncslf_pure + ncautc
    elif iparam == 2:
        # Beheng (994)
        ncslf = (
            _F(-5.5e16) * inv_rho * _powf(mu_c, _F(-0.63))
            * _sqr(_F(1.0e-3) * rho * qc * iSCF) * SCF
        )
    else:
        # Khroutdinov and Kogan (2000)
        ncslf = zero
    ncslf = jnp.where(qc >= qsmall, ncslf, 0.0)

    # ............................
    # accretion of cloud by rain

    l_acc = l_qr & (qc >= qsmall)
    if iparam == 1:
        # Seifert and Beheng (2001)
        dum2 = SPF - SPF_clr  # in-cloud Precipitation fraction
        dum = _F(1.0) - qc * iSCF / (qc * iSCF + qr * iSPF)
        dum1 = _pow4(dum / (dum + _F(5.0e-4)))
        qcacc = kr * rho * _F(0.001) * qc * iSCF * qr * iSPF * dum1 * dum2
        ncacc = (
            qcacc * rho * _F(0.001) * (nc * rho * _F(1.0e-6))
            / (qc_safe * rho * _F(0.001)) * _F(1.0e6) * inv_rho
        )  # note: (nc*iSCF)/(qc*iSCF) = nc/qc
        # SO16 turbulence enhancement of accretion
        qcacc = qcacc * eta_so16
        ncacc = ncacc * eta_so16
    elif iparam == 2:
        # Beheng (994)
        dum2 = SPF - SPF_clr  # in-cloud Precipitation fraction
        dum = qc * iSCF * qr * iSPF
        qcacc = _F(6.0) * rho * dum * dum2
        ncacc = (
            qcacc * rho * _F(1.0e-3) * (nc * rho * _F(1.0e-6))
            / (qc_safe * rho * _F(1.0e-3)) * _F(1.0e6) * inv_rho
        )  # note: (nc*iSCF)/(qc*iSCF) = nc/qc
    else:
        # Khroutdinov and Kogan (2000)
        dum2 = SPF - SPF_clr  # in-cloud Precipitation fraction
        qcacc = _F(67.0) * _powf(qc * iSCF * qr * iSPF, _F(1.15)) * dum2
        ncacc = qcacc * nc / qc_safe

    ncacc = jnp.where(qcacc == _F(0.0), _F(0.0), ncacc)
    qcacc = jnp.where(ncacc == _F(0.0), _F(0.0), qcacc)
    qcacc = jnp.where(l_acc, qcacc, 0.0)
    ncacc = jnp.where(l_acc, ncacc, 0.0)

    # .....................................
    # self-collection and breakup of rain
    # (breakup following modified Verlinde and Cotton scheme)

    # include breakup
    dum1 = _F(280.0e-6)
    nr = jnp.where(l_qr, jnp.maximum(nr, nsmall), nr)
    # use mass-mean diameter (do this by using
    # the old version of lambda w/o mu dependence)
    # note there should be a factor of 6^(1/3), but we
    # want to keep breakup threshold consistent so 'dum'
    # is expressed in terms of lambda rather than mass-mean D
    dum2 = _powf(qr / (pi * rhow * nr), thrd)
    dum = jnp.where(dum2 < dum1, _F(1.0), _F(2.0) - _expf(_F(2300.0) * (dum2 - dum1)))

    if iparam == 1:
        nrslf = dum * kr * _F(1.0e-3) * qr * iSPF * nr * iSPF * rho * SPF
        # SO16 turbulence enhancement of rain self-collection (applied to the whole
        # term including breakup, as in the box model)
        nrslf = nrslf * eta_so16
    else:
        nrslf = dum * _F(5.78) * nr * iSPF * qr * iSPF * rho * SPF
    nrslf = jnp.where(l_qr, nrslf, 0.0)

    # .................................................................
    # conservation of water
    # .................................................................

    # The microphysical process rates are computed above, based on the environmental conditions.
    # The rates are adjusted here (where necessary) such that the sum of the sinks of mass cannot
    # be greater than the sum of the sources, thereby resulting in overdepletion.

    # -- Limit total condensation (incl. activation) and evaporation to saturation adjustment
    dumqvs = qv_sat(t, pres, 0)
    qcon_satadj = (
        (Qv_cld - dumqvs) / (_F(1.0) + _sqr(xxlv) * dumqvs / (cp * rv * _sqr(t))) * odt * SCF
    )
    tmp1 = qccon + qrcon + qcnuc
    l_con = (tmp1 > _F(0.0)) & (tmp1 > qcon_satadj)
    ratio = jnp.minimum(_F(1.0), jnp.maximum(_F(0.0), qcon_satadj) / jnp.where(l_con, tmp1, _F(1.0)))
    qccon = jnp.where(l_con, qccon * ratio, qccon)
    qrcon = jnp.where(l_con, qrcon * ratio, qrcon)
    qcnuc = jnp.where(l_con, qcnuc * ratio, qcnuc)
    ncnuc = jnp.where(l_con, ncnuc * ratio, ncnuc)
    l_evp = ~l_con & (qcevp + qrevp > _F(0.0))
    ratio = jnp.minimum(
        _F(1.0), jnp.maximum(_F(0.0), -qcon_satadj) / jnp.where(l_evp, qcevp + qrevp, _F(1.0))
    )
    qcevp = jnp.where(l_evp, qcevp * ratio, qcevp)
    qrevp = jnp.where(l_evp, qrevp * ratio, qrevp)
    nrevp = jnp.where(l_evp, nrevp * ratio, nrevp)

    # -- Limit ice process rates to prevent overdepletion of sources such that
    #   the subsequent adjustments are done with maximum possible rates for the
    #   time step.  (note: most ice rates are adjusted here since they must be done
    #   simultaneously (outside of iice-loops) to distribute reduction proportionally
    #   amongst categories.

    dumqvi = qv_sat(t, pres, 1)
    qdep_satadj = (
        (Qv_cld - dumqvi) / (_F(1.0) + _sqr(xxls) * dumqvi / (cp * rv * _sqr(t))) * odt * SCF
    )
    tmp1 = _catsum(qidep) + _catsum(qinuc)
    l_dep = (tmp1 > _F(0.0)) & (tmp1 > qdep_satadj)
    ratio = jnp.minimum(_F(1.0), jnp.maximum(_F(0.0), qdep_satadj) / jnp.where(l_dep, tmp1, _F(1.0)))
    qidep = [jnp.where(l_dep, rate * ratio, rate) for rate in qidep]
    qinuc = [jnp.where(l_dep, rate * ratio, rate) for rate in qinuc]
    for iice in range(nCat):
        dum = jnp.maximum(qisub[iice], _F(1.0e-20))
        qisub[iice] = qisub[iice] * jnp.minimum(
            _F(1.0), jnp.maximum(_F(0.0), -qdep_satadj) / jnp.maximum(_catsum(qisub), _F(1.0e-20))
        )  # optimized (avoids IF(qisub.gt.0.) )
        nisub[iice] = nisub[iice] * jnp.minimum(_F(1.0), qisub[iice] / dum)

    # vapor -- not needed, since all sinks already have limits imposed and the sum, therefore,
    #          cannot possibly overdeplete qv

    # cloud
    sinks = (qcaut + qcacc + _catsum(qccol) + qcevp + _catsum(qchetc) + _catsum(qcheti)
             + _catsum(qcshd)) * dt
    sources = qc + (qccon + qcnuc) * dt
    l_lim = (sinks > sources) & (sinks >= _F(1.0e-20))
    ratio = sources / jnp.where(l_lim, sinks, _F(1.0))
    qcaut = jnp.where(l_lim, qcaut * ratio, qcaut)
    qcacc = jnp.where(l_lim, qcacc * ratio, qcacc)
    qcevp = jnp.where(l_lim, qcevp * ratio, qcevp)
    qccol = [jnp.where(l_lim, rate * ratio, rate) for rate in qccol]
    qcheti = [jnp.where(l_lim, rate * ratio, rate) for rate in qcheti]
    qcshd = [jnp.where(l_lim, rate * ratio, rate) for rate in qcshd]
    if n_diag_3d >= n_p3diag_3d:
        diag_3d = diag_3d.at[2].set(qcaut)
        diag_3d = diag_3d.at[3].set(qcacc)

    # rain
    sinks = (qrevp + _catsum(qrcol) + _catsum(qrhetc) + _catsum(qrheti) + _catsum(qrmul)) * dt
    sources = qr + (qrcon + qcaut + qcacc + _catsum(qimlt) + _catsum(qcshd)) * dt
    l_lim = (sinks > sources) & (sinks >= _F(1.0e-20))
    ratio = sources / jnp.where(l_lim, sinks, _F(1.0))
    qrevp = jnp.where(l_lim, qrevp * ratio, qrevp)
    qrcol = [jnp.where(l_lim, rate * ratio, rate) for rate in qrcol]
    qrheti = [jnp.where(l_lim, rate * ratio, rate) for rate in qrheti]
    qrmul = [jnp.where(l_lim, rate * ratio, rate) for rate in qrmul]

    # ice
    for iice in range(nCat):
        sinks = (qisub[iice] + qimlt[iice]) * dt
        sources = qitot[iice] + (qidep[iice] + qinuc[iice] + qrcol[iice] + qccol[iice]
                                 + qrhetc[iice] + qrheti[iice] + qchetc[iice] + qcheti[iice]
                                 + qrmul[iice]) * dt
        for catcoll in range(nCat):
            # category interaction leading to source for iice category
            sources = sources + qicol[catcoll][iice] * dt
            # category interaction leading to sink for iice category
            sinks = sinks + qicol[iice][catcoll] * dt
        l_lim = (sinks > sources) & (sinks >= _F(1.0e-20))
        ratio = sources / jnp.where(l_lim, sinks, _F(1.0))
        qisub[iice] = jnp.where(l_lim, qisub[iice] * ratio, qisub[iice])
        qimlt[iice] = jnp.where(l_lim, qimlt[iice] * ratio, qimlt[iice])
        for catcoll in range(nCat):
            qicol[iice][catcoll] = jnp.where(l_lim, qicol[iice][catcoll] * ratio,
                                             qicol[iice][catcoll])

    # ------------------------------------------------------------------------------------------!
    # Update ice reflectivity

    # At this point, we have the values of prognostic variables at beginning of time step,
    # the value of all process rates for qitot and nitot

    if log_3momentIce:

        dumm3 = [zero] * nCat
        dumm0 = [zero] * nCat
        for iice in range(nCat):  # iice_loop_z

            # ----  Group 1 process rates (assume mu_i does not change)
            #
            #   upated value of zitot is computed for these processes

            # -- compute "updated" values of qitot and nitot (used here only)
            # NOTE: must add qicol in line below for combining 3-moment with multi-cat P3
            dumm3[iice] = qitot[iice] + (qidep[iice] + qrcol[iice] + qccol[iice] + qrmul[iice]
                                         - qisub[iice] - qimlt[iice]) * dt
            # NOTE: must add nicol in line below for combining 3-moment with multi-cat P3
            dumm0[iice] = nitot[iice] + (nimlt[iice] + nisub[iice] + nimul[iice]
                                         - nislf[iice]) * dt

            # update further due to category interactions:
            for catcoll in range(nCat):
                dumm3[catcoll] = dumm3[catcoll] - qicol[catcoll][iice] * dt
                dumm3[iice] = dumm3[iice] + qicol[catcoll][iice] * dt
                dumm0[catcoll] = dumm0[catcoll] - nicol[catcoll][iice] * dt
            # ==

            l_new = dumm3[iice] >= qsmall
            l_old = qitot[iice] >= qsmall

            # estimate moment3 from updated qitot (dum2).
            # need to use mean ice density (f1pr16) from beginning of step, since the updated value is not available
            # if there is no existing ice, assume an ice density of 900 kg m-3
            dumm3[iice] = jnp.where(
                l_new,
                jnp.where(l_old, _F(6.0) / (f1pr16 * pi) * dumm3[iice],
                          _F(6.0) / (_F(900.0) * pi) * dumm3[iice]),
                dumm3[iice])

            # solve or assign for mu_i (to be used to compute updated zitot)
            # solve for mu_i from values of mom0,mom3,mom6 at beginning of time step
            dum1 = _F(6.0) / (f1pr16 * pi) * qitot[iice]  # estimate of moment3
            mu_i_solved = compute_mu_3moment(nitot[iice], dum1, zitot[iice], mu_i_max)
            status = jnp.where(jnp.any(l_level & l_new & l_old & jnp.isnan(mu_i_solved)),
                               STATUS_ERROR, status)
            # no ice present, therefore assign an initial value
            mu_i = jnp.where(l_old, mu_i_solved, mu_i_initial)

            # compute zitot as a function of (old) mu_i and the "updated" moment_0 (dumm0) and moment_3 (dumm3)
            zitot[iice] = jnp.where(
                l_new, G_of_mu(mu_i) * _sqr(dumm3[iice]) / jnp.maximum(dumm0[iice], nsmall),
                _F(0.0))

            # ====

            # ----  Group 2 (initiation processes, where mu_i for the new ice resulting from that process (only) is assigned
            #              note: mu_i_new is the mu_i associated with the new added ice for that process

            # proceses with rain freezing:
            tmp2 = nrhetc[iice] + nrheti[iice]  # moment_0 tendency
            l_grp = tmp2 >= qsmall
            tmp1 = (qrhetc[iice] + qrheti[iice]) * _F(6.0) / (_F(900.0) * pi)  # estimate of moment_3 tendency
            mu_i_new = mu_r
            zitot[iice] = jnp.where(
                l_grp,
                zitot[iice] + G_of_mu(mu_i_new) * _sqr(tmp1) / jnp.where(l_grp, tmp2, _F(1.0)) * dt,
                zitot[iice])

            # proceses with cloud freezing:
            tmp2 = nchetc[iice] + ncheti[iice]  # moment_0 tendency
            l_grp = tmp2 >= qsmall
            tmp1 = (qchetc[iice] + qcheti[iice]) * _F(6.0) / (_F(900.0) * pi)  # estimate of moment_3 tendency
            mu_i_new = mu_c
            zitot[iice] = jnp.where(
                l_grp,
                zitot[iice] + G_of_mu(mu_i_new) * _sqr(tmp1) / jnp.where(l_grp, tmp2, _F(1.0)) * dt,
                zitot[iice])

            # proceses of deposition nucleation
            tmp2 = ninuc[iice]  # moment_0 tendency
            l_grp = tmp2 >= qsmall
            tmp1 = qinuc[iice] * _F(6.0) / (_F(900.0) * pi)  # estimate of moment_3 tendency
            mu_i_new = mu_i_initial  # estimated assigned value
            zitot[iice] = jnp.where(
                l_grp,
                zitot[iice] + G_of_mu(mu_i_new) * _sqr(tmp1) / jnp.where(l_grp, tmp2, _F(1.0)) * dt,
                zitot[iice])

            # ====

            # ----  Group 3 -- processes that we know how to do formally
            # FUTURE.  e.g. diffusional growth, riming, drop freezing
            # ====

    # at this point, zitot has been completely updated due to all process rates (except sedimentation)

    # ======================================================================================!

    # ---------------------------------------------------------------------------------
    # update prognostic microphysics and thermodynamics variables
    # ---------------------------------------------------------------------------------

    # -- ice-phase dependent processes:
    for iice in range(nCat):  # iice_loop2

        qc = qc + (-qchetc[iice] - qcheti[iice] - qccol[iice] - qcshd[iice]) * dt
        if log_predictNc:
            nc = nc + (-nccol[iice] - nchetc[iice] - ncheti[iice]) * dt

        qr = qr + (-qrcol[iice] + qimlt[iice] - qrhetc[iice] - qrheti[iice] + qcshd[iice]
                   - qrmul[iice]) * dt
        # apply factor to source for rain number from melting of ice, (ad-hoc
        # but accounts for rapid evaporation of small melting ice particles)
        nr = nr + (-nrcol[iice] - nrhetc[iice] - nrheti[iice] + nmltratio * nimlt[iice]
                   + nrshdr[iice] + ncshdc[iice]) * dt

        # add sink terms, assume density stays constant for sink terms
        l_qitot = qitot[iice] >= qsmall
        qitot_safe = jnp.where(l_qitot, qitot[iice], _F(1.0))
        birim[iice] = jnp.where(
            l_qitot, birim[iice] - ((qisub[iice] + qimlt[iice]) / qitot_safe) * dt * birim[iice],
            birim[iice])
        qirim[iice] = jnp.where(
            l_qitot, qirim[iice] - ((qisub[iice] + qimlt[iice]) * qirim[iice] / qitot_safe) * dt,
            qirim[iice])
        qitot[iice] = jnp.where(l_qitot, qitot[iice] - (qisub[iice] + qimlt[iice]) * dt,
                                qitot[iice])

        dum = (qrcol[iice] + qccol[iice] + qrhetc[iice] + qrheti[iice] + qchetc[iice]
               + qcheti[iice] + qrmul[iice]) * dt
        qitot[iice] = qitot[iice] + (qidep[iice] + qinuc[iice]) * dt + dum
        qirim[iice] = qirim[iice] + dum
        birim[iice] = birim[iice] + (
            qrcol[iice] * inv_rho_rimeMax + qccol[iice] / rhorime_c[iice]
            + (qrhetc[iice] + qrheti[iice] + qchetc[iice] + qcheti[iice] + qrmul[iice])
            * inv_rho_rimeMax
        ) * dt
        nitot[iice] = nitot[iice] + (
            ninuc[iice] - nimlt[iice] - nisub[iice] - nislf[iice] + nrhetc[iice] + nrheti[iice]
            + nchetc[iice] + ncheti[iice] + nimul[iice]
        ) * dt

        for catcoll in range(nCat):  # interactions_loop
            # add ice-ice category interaction collection tendencies
            # note: nicol is a sink for the collectee category, but NOT a source for collector

            qitot[catcoll] = qitot[catcoll] - qicol[catcoll][iice] * dt
            nitot[catcoll] = nitot[catcoll] - nicol[catcoll][iice] * dt
            qitot[iice] = qitot[iice] + qicol[catcoll][iice] * dt
            # now modify rime mass and density, assume collection does not modify rime mass
            # fraction or density of the collectee, consistent with the assumption that
            # these are constant over the PSD
            l_cat = qitot[catcoll] >= qsmall
            qitot_cat = jnp.where(l_cat, qitot[catcoll], _F(1.0))
            # source for collector category
            qirim[iice] = jnp.where(
                l_cat, qirim[iice] + qicol[catcoll][iice] * dt * qirim[catcoll] / qitot_cat,
                qirim[iice])
            birim[iice] = jnp.where(
                l_cat, birim[iice] + qicol[catcoll][iice] * dt * birim[catcoll] / qitot_cat,
                birim[iice])
            # sink for collectee category
            qirim[catcoll] = jnp.where(
                l_cat, qirim[catcoll] - qicol[catcoll][iice] * dt * qirim[catcoll] / qitot_cat,
                qirim[catcoll])
            birim[catcoll] = jnp.where(
                l_cat, birim[catcoll] - qicol[catcoll][iice] * dt * birim[catcoll] / qitot_cat,
                birim[catcoll])

        l_neg = qirim[iice] < _F(0.0)
        qirim[iice] = jnp.where(l_neg, _F(0.0), qirim[iice])
        birim[iice] = jnp.where(l_neg, _F(0.0), birim[iice])

        # densify ice during wet growth (assume total soaking)
        qirim[iice] = jnp.where(log_wetgrowth[iice], qitot[iice], qirim[iice])
        birim[iice] = jnp.where(log_wetgrowth[iice], qirim[iice] * inv_rho_rimeMax, birim[iice])

        # densify rimed ice during melting (tend rime density towards solid ice [917 kg m-3])
        l_dens = (qitot[iice] >= qsmall) & (qirim[iice] >= qsmall) & (qimlt[iice] > _F(0.0))
        tmp1 = qirim[iice] / jnp.where(l_dens, birim[iice], _F(1.0))  # rho_i before densification
        tmp2 = qitot[iice] + qimlt[iice] * dt  # qitot before melting (but after all other updates)
        birim[iice] = jnp.where(
            l_dens,
            qirim[iice] / (tmp1 + (_F(917.0) - tmp1) * qimlt[iice] * dt
                           / jnp.where(l_dens, tmp2, _F(1.0))),
            birim[iice],
        )

        # densify in above freezing conditions and melting
        # -- future work --
        #   Ideally, this will be treated with the predicted liquid fraction in ice.
        #   Alternatively, it can be simplified by tending qirim -- qitot
        #   and birim such that rho_rim (qirim/birim) --> rho_liq during melting.
        # ==

        qv = qv + (-qidep[iice] + qisub[iice] - qinuc[iice]) * dt

        # Update theta. Note temperature is not updated here even though it is used below for
        # the homogeneous freezing threshold. This is done for simplicity - the error will be
        # very small and the homogeneous temp. freezing threshold is approximate anyway.
        th = th + invexn * (
            (qidep[iice] - qisub[iice] + qinuc[iice]) * xxls * inv_cp
            + (qrcol[iice] + qccol[iice] + qchetc[iice] + qcheti[iice] + qrhetc[iice]
               + qrheti[iice] + qrmul[iice] - qimlt[iice]) * xlf * inv_cp
        ) * dt

    # -- warm-phase only processes:
    qc = qc + (-qcacc - qcaut + qcnuc + qccon - qcevp) * dt
    qr = qr + (qcacc + qcaut + qrcon - qrevp) * dt

    if log_predictNc:
        nc = nc + (-ncacc - ncautc + ncslf + ncnuc) * dt
    else:
        nc = nccnst * inv_rho
    if iparam == 1 or iparam == 2:
        nr = nr + (_F(0.5) * ncautc - nrslf - nrevp) * dt
    else:
        nr = nr + (ncautr - nrslf - nrevp) * dt

    qv = qv + (-qcnuc - qccon - qrcon + qcevp + qrevp) * dt
    th = th + invexn * ((qcnuc + qccon + qrcon - qcevp - qrevp) * xxlv * inv_cp) * dt

    # clipping for small hydrometeor values
    l_clip = qc < qsmall
    qv = jnp.where(l_clip, qv + qc, qv)
    th = jnp.where(l_clip, th - invexn * qc * xxlv * inv_cp, th)
    qc = jnp.where(l_clip, _F(0.0), qc)
    nc = jnp.where(l_clip, _F(0.0), nc)
    l_present = ~l_clip

    l_clip = qr < qsmall
    qv = jnp.where(l_clip, qv + qr, qv)
    th = jnp.where(l_clip, th - invexn * qr * xxlv * inv_cp, th)
    qr = jnp.where(l_clip, _F(0.0), qr)
    nr = jnp.where(l_clip, _F(0.0), nr)
    l_present = l_present | ~l_clip

    for iice in range(nCat):
        l_clip = qitot[iice] < qsmall
        qv = jnp.where(l_clip, qv + qitot[iice], qv)
        th = jnp.where(l_clip, th - invexn * qitot[iice] * xxls * inv_cp, th)
        qitot[iice] = jnp.where(l_clip, _F(0.0), qitot[iice])
        nitot[iice] = jnp.where(l_clip, _F(0.0), nitot[iice])
        qirim[iice] = jnp.where(l_clip, _F(0.0), qirim[iice])
        birim[iice] = jnp.where(l_clip, _F(0.0), birim[iice])
        l_present = l_present | ~l_clip

    nitot = _unstack(impose_max_total_Ni(jnp.stack(nitot), max_total_Ni, inv_rho))

    # 555 continue: skipped levels keep their state
    state = dict(qc=qc, nc=nc, qr=qr, nr=nr, qitot=qitot, qirim=qirim, nitot=nitot,
                 birim=birim, zitot=zitot, qv=qv, th=th)
    state = _select_state(l_level, state, state_555)
    diag_3d = jnp.where(l_level[None, :], diag_3d, _F(0.0))
    log_hydrometeorsPresent = jnp.any(l_level & l_present)
    qc, nc, qr, nr = state["qc"], state["nc"], state["qr"], state["nr"]
    qitot, qirim, nitot, birim = state["qitot"], state["qirim"], state["nitot"], state["birim"]
    zitot, qv, th = state["zitot"], state["qv"], state["th"]

    # zero out zitot if there is no qitot for triple moment
    if log_3momentIce:
        zitot = [jnp.where(qitot[iice] < qsmall, _F(0.0), zitot[iice]) for iice in range(nCat)]

    # NOTE: At this point, it is possible to have negative (but small) nc, nr, nitot.  This is not
    #      a problem; those values get clipped to zero in the sedimentation section (if necessary).
    #      (This is not done above simply for efficiency purposes.)

    if debug_on:
        check_values(qv, th * tmparr1, qc, nc, qr, nr, qitot, qirim, nitot, birim, i, it, False,
                     300, zitot, l_column_active)

    # second call to compute_SCPF
    SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr = compute_SCPF(
        qc + _catsum(qitot), qr, qv, qvi, pres, ktop, kbot, kdir, scpf_on, scpf_pfrac,
        scpf_resfact, False,
    )
    SCF_2 = SCF

    # Sedimentation and the final diagnostics run only for a column with hydrometeors
    # (if .not. log_hydrometeorsPresent: goto 333)
    l_sedi = l_column_active & log_hydrometeorsPresent

    # ------------------------------------------------------------------------------------------!
    # End of main microphysical processes section
    # ==========================================================================================!

    # ==========================================================================================!
    # Sedimentation:

    def find_range(l_qx):
        # find top, determine qxpresent; find bottom
        log_qxpresent = l_sedi & jnp.any(l_qx)
        k_qxtop = jnp.max(jnp.where(l_qx, k, kbot))
        k_qxbot = jnp.min(jnp.where(l_qx, k, ktop))
        return log_qxpresent, k_qxtop, k_qxbot

    def substep(Co_max, dt_left, k_qxbot):
        # -- compute dt_sub
        tmpint1 = _int(Co_max + _F(1.0))  # number of substeps remaining if dt_sub were constant
        dt_sub = jnp.minimum(dt_left, dt_left / _real(tmpint1))
        k_temp = jnp.where(k_qxbot == kbot, k_qxbot, k_qxbot - kdir)
        return dt_sub, k_temp

    def fluxdiv(flux, k_qxtop):
        # for top level only (since flux is 0 above), then the levels below
        return jnp.where(k == k_qxtop, -flux * inv_dzq, (_shift_down(flux) - flux) * inv_dzq)

    # ------------------------------------------------------------------------------------------!
    # Cloud sedimentation:  (adaptivive substepping)

    log_qxpresent, k_qxtop, k_qxbot = find_range(qc * iSCF >= qsmall)

    def cloud_sedi_body(carry):
        qc, nc, k_qxbot, dt_left = carry["qc"], carry["nc"], carry["k_qxbot"], carry["dt_left"]

        l_range = (k >= k_qxbot) & (k <= k_qxtop)
        l_sed = l_range & (qc * iSCF > qsmall)
        nc_dsd, mu_c, nu, lamc, lammin, lammax, tmp1, tmp2 = get_cloud_dsd2(qc, nc, rho, iSCF)
        nc = jnp.where(l_sed, nc_dsd, nc)
        dum = _F(1.0) / _powf(lamc, bcn)
        V_qc = jnp.where(
            l_sed, acn * _gammaf(_F(4.0) + bcn + mu_c) * dum / (_gammaf(mu_c + _F(4.0))), 0.0
        )

        Co_max = jnp.max(jnp.where(l_range, V_qc * dt_left * inv_dzq, _F(0.0)))
        dt_sub, k_temp = substep(Co_max, dt_left, k_qxbot)

        # -- calculate fluxes
        flux_qx = V_qc * qc * rho

        # accumulated precip during time step
        prt_accum = carry["prt_accum"] + jnp.where(k_qxbot == kbot, flux_qx[kbot] * dt_sub, 0.0)

        l_update = (k >= k_temp) & (k <= k_qxtop)
        qc = jnp.where(l_update, qc + fluxdiv(flux_qx, k_qxtop) * dt_sub * inv_rho, qc)

        if log_predictNc:  # 2-moment cloud:
            V_nc = jnp.where(
                l_sed, acn * _gammaf(_F(1.0) + bcn + mu_c) * dum / (_gammaf(mu_c + _F(1.0))),
                0.0)
            flux_nx = V_nc * nc * rho
            nc = jnp.where(l_update, nc + fluxdiv(flux_nx, k_qxtop) * dt_sub * inv_rho, nc)

        dt_left = dt_left - dt_sub  # update time remaining for sedimentation
        k_qxbot = jnp.where(k_qxbot != kbot, k_qxbot - kdir, k_qxbot)

        return dict(qc=qc, nc=nc, k_qxbot=k_qxbot, dt_left=dt_left, prt_accum=prt_accum)

    carry = lax.while_loop(
        _sedi_cond, cloud_sedi_body,
        dict(qc=qc, nc=nc, k_qxbot=k_qxbot, dt_left=jnp.where(log_qxpresent, dt, _F(0.0)),
             prt_accum=_F(0.0)),
    )
    qc, nc = carry["qc"], carry["nc"]
    prt_liq = jnp.where(log_qxpresent, carry["prt_accum"] * inv_rhow * odt, prt_liq)  # note, contribution from rain is added below

    # ------------------------------------------------------------------------------------------!
    # Rain sedimentation:  (adaptivive substepping)

    log_qxpresent, k_qxtop, k_qxbot = find_range(qr * iSPF >= qsmall)

    def rain_sedi_body(carry):
        qr, nr, mu_r, mflux_r = carry["qr"], carry["nr"], carry["mu_r"], carry["mflux_r"]
        k_qxbot, dt_left = carry["k_qxbot"], carry["dt_left"]

        l_range = (k >= k_qxbot) & (k <= k_qxtop)
        qr_not_small_1 = l_range & (qr * iSPF > qsmall)

        # Compute Vq, Vn:
        nr = jnp.where(qr_not_small_1, jnp.maximum(nr, nsmall), nr)
        nr_dsd, mu_r_dsd, lamr, cdistr, logn0r = get_rain_dsd2(qr, nr, mu_r, iSPF)
        nr = jnp.where(qr_not_small_1, nr_dsd, nr)
        mu_r = jnp.where(qr_not_small_1, mu_r_dsd, mu_r)

        dumii, dumjj, dum1, rdumii, rdumjj, inv_dum3 = find_lookupTable_indices_3(mu_r, lamr)
        vm = jnp.asarray(vm_table)
        vn = jnp.asarray(vn_table)
        # mass-weighted fall speed:
        dum1 = vm[dumii - 1, dumjj - 1] + (rdumii - _real(dumii)) * (
            vm[dumii, dumjj - 1] - vm[dumii - 1, dumjj - 1]
        )  # at mu_r
        dum2 = vm[dumii - 1, dumjj] + (rdumii - _real(dumii)) * (
            vm[dumii, dumjj] - vm[dumii - 1, dumjj]
        )  # at mu_r+1

        V_qr = dum1 + (rdumjj - _real(dumjj)) * (dum2 - dum1)  # interpolated
        V_qr = jnp.where(qr_not_small_1, V_qr * rhofacr, 0.0)  # corrected for air density

        # number-weighted fall speed:
        dum1 = vn[dumii - 1, dumjj - 1] + (rdumii - _real(dumii)) * (
            vn[dumii, dumjj - 1] - vn[dumii - 1, dumjj - 1]
        )  # at mu_r
        dum2 = vn[dumii - 1, dumjj] + (rdumii - _real(dumii)) * (
            vn[dumii, dumjj] - vn[dumii - 1, dumjj]
        )  # at mu_r+1

        V_nr = dum1 + (rdumjj - _real(dumjj)) * (dum2 - dum1)  # interpolated
        V_nr = jnp.where(qr_not_small_1, V_nr * rhofacr, 0.0)  # corrected for air density

        Co_max = jnp.max(jnp.where(l_range, V_qr * dt_left * inv_dzq, _F(0.0)))
        dt_sub, k_temp = substep(Co_max, dt_left, k_qxbot)

        # -- calculate fluxes
        flux_qx = V_qr * qr * rho
        flux_nx = V_nr * nr * rho
        l_update = (k >= k_temp) & (k <= k_qxtop)
        mflux_r = jnp.where(l_update, flux_qx, mflux_r)  # store mass flux for use in visibility diagnostic)

        # accumulated precip during time step
        prt_accum = carry["prt_accum"] + jnp.where(k_qxbot == kbot, flux_qx[kbot] * dt_sub, 0.0)

        # -- update prognostic variables
        qr = jnp.where(l_update, qr + fluxdiv(flux_qx, k_qxtop) * dt_sub * inv_rho, qr)
        nr = jnp.where(l_update, nr + fluxdiv(flux_nx, k_qxtop) * dt_sub * inv_rho, nr)

        dt_left = dt_left - dt_sub  # update time remaining for sedimentation
        k_qxbot = jnp.where(k_qxbot != kbot, k_qxbot - kdir, k_qxbot)

        return dict(qr=qr, nr=nr, mu_r=mu_r, mflux_r=mflux_r, k_qxbot=k_qxbot, dt_left=dt_left,
                    prt_accum=prt_accum)

    carry = lax.while_loop(
        _sedi_cond, rain_sedi_body,
        dict(qr=qr, nr=nr, mu_r=mu_r, mflux_r=mflux_r, k_qxbot=k_qxbot,
             dt_left=jnp.where(log_qxpresent, dt, _F(0.0)), prt_accum=_F(0.0)),
    )
    qr, nr, mu_r, mflux_r = carry["qr"], carry["nr"], carry["mu_r"], carry["mflux_r"]
    prt_liq = jnp.where(log_qxpresent, prt_liq + carry["prt_accum"] * inv_rhow * odt, prt_liq)

    # ------------------------------------------------------------------------------------------!
    # Ice sedimentation:  (adaptivive substepping)

    for iice in range(nCat):  # iice_loop_sedi_ice

        # note: this applies to ice category 'iice' only
        log_qxpresent, k_qxtop, k_qxbot = find_range(qitot[iice] >= qsmall)

        def ice_sedi_body(carry, k_qxtop=k_qxtop):
            qitot_c, qirim_c, birim_c, nitot_c = (carry["qitot"], carry["qirim"], carry["birim"],
                                                  carry["nitot"])
            zitot_c = carry["zitot"]
            k_qxbot, dt_left = carry["k_qxbot"], carry["dt_left"]

            l_range = (k >= k_qxbot) & (k <= k_qxtop)
            # -- compute Vq, Vn (get values from lookup table)
            qi_notsmall = l_range & (qitot_c > qsmall)

            # --Compute Vq, Vn:
            nitot_c = jnp.where(qi_notsmall, jnp.maximum(nitot_c, nsmall), nitot_c)  # impose lower limits to prevent log(<0)
            qirim_rho, birim_rho, rhop = calc_bulkRhoRime(qitot_c, qirim_c, birim_c)
            qirim_c = jnp.where(qi_notsmall, qirim_rho, qirim_c)
            birim_c = jnp.where(qi_notsmall, birim_rho, birim_c)
            dumi, dumjj, dumii, dum1, dum4, dum5 = find_lookupTable_indices_1a(
                isize, rimsize, densize, qitot_c, nitot_c, qirim_c, rhop
            )
            if not log_3momentIce:
                f1pr01 = access_lookup_table(dumjj, dumii, dumi, 1, dum1, dum4, dum5)
                f1pr02 = access_lookup_table(dumjj, dumii, dumi, 2, dum1, dum4, dum5)
                f1pr09 = access_lookup_table(dumjj, dumii, dumi, 7, dum1, dum4, dum5)
                f1pr10 = access_lookup_table(dumjj, dumii, dumi, 8, dum1, dum4, dum5)
            else:
                # get Z_norm indices

                # impose lower limits to prevent taking log of # < 0
                zitot_c = jnp.where(qi_notsmall, jnp.maximum(zitot_c, zsmall), zitot_c)

                dumzz, dum6 = find_lookupTable_indices_1c(zsize, qitot_c, zitot_c)

                def table(index):
                    return access_lookup_table_3mom(dumzz, dumjj, dumii, dumi, index, dum1, dum4,
                                                    dum5, dum6)

                f1pr01 = table(1)
                f1pr02 = table(2)
                f1pr09 = table(7)
                f1pr10 = table(8)
                f1pr19 = table(13)

            # -impose mean ice size bounds (i.e. apply lambda limiters)
            nitot_c = jnp.where(qi_notsmall, jnp.minimum(nitot_c, f1pr09 * qitot_c), nitot_c)
            nitot_c = jnp.where(qi_notsmall, jnp.maximum(nitot_c, f1pr10 * qitot_c), nitot_c)
            V_qit = jnp.where(qi_notsmall, f1pr02 * rhofaci, 0.0)  # mass-weighted  fall speed (with density factor)
            V_nit = jnp.where(qi_notsmall, f1pr01 * rhofaci, 0.0)  # number-weighted    fall speed (with density factor)

            if not log_3momentIce:
                Co_max = jnp.max(jnp.where(l_range, V_qit * dt_left * inv_dzq, _F(0.0)))
            else:
                V_zit = jnp.where(qi_notsmall, f1pr19 * rhofaci, 0.0)  # reflectivity-weighted fall speed (with density factor)
                # use V_zit for calculating sub-stepping since it is larger than V_qit
                Co_max = jnp.max(jnp.where(l_range, V_zit * dt_left * inv_dzq, _F(0.0)))

            dt_sub, k_temp = substep(Co_max, dt_left, k_qxbot)

            # -- calculate fluxes
            flux_qit = V_qit * qitot_c * rho
            flux_nit = V_nit * nitot_c * rho
            flux_qir = V_qit * qirim_c * rho
            flux_bir = V_qit * birim_c * rho
            l_update = (k >= k_temp) & (k <= k_qxtop)
            mflux_i = jnp.where(l_update, flux_qit, carry["mflux_i"])  # store mass flux for use in visibility diagnostic)

            # accumulated precip during time step
            prt_accum = carry["prt_accum"] + jnp.where(k_qxbot == kbot, flux_qit[kbot] * dt_sub,
                                                       0.0)

            # -- update prognostic variables
            qitot_c = jnp.where(l_update, qitot_c + fluxdiv(flux_qit, k_qxtop) * dt_sub * inv_rho,
                                qitot_c)
            qirim_c = jnp.where(l_update, qirim_c + fluxdiv(flux_qir, k_qxtop) * dt_sub * inv_rho,
                                qirim_c)
            birim_c = jnp.where(l_update, birim_c + fluxdiv(flux_bir, k_qxtop) * dt_sub * inv_rho,
                                birim_c)
            nitot_c = jnp.where(l_update, nitot_c + fluxdiv(flux_nit, k_qxtop) * dt_sub * inv_rho,
                                nitot_c)
            if log_3momentIce:
                flux_zit = V_zit * zitot_c * rho
                zitot_c = jnp.where(
                    l_update, zitot_c + fluxdiv(flux_zit, k_qxtop) * dt_sub * inv_rho, zitot_c)

            dt_left = dt_left - dt_sub  # update time remaining for sedimentation
            k_qxbot = jnp.where(k_qxbot != kbot, k_qxbot - kdir, k_qxbot)

            return dict(qitot=qitot_c, qirim=qirim_c, birim=birim_c, nitot=nitot_c,
                        zitot=zitot_c, mflux_i=mflux_i, k_qxbot=k_qxbot, dt_left=dt_left,
                        prt_accum=prt_accum)

        carry = lax.while_loop(
            _sedi_cond, ice_sedi_body,
            dict(qitot=qitot[iice], qirim=qirim[iice], birim=birim[iice], nitot=nitot[iice],
                 zitot=zitot[iice] if log_3momentIce else zero, mflux_i=mflux_i,
                 k_qxbot=k_qxbot, dt_left=jnp.where(log_qxpresent, dt, _F(0.0)),
                 prt_accum=_F(0.0)),
        )
        qitot[iice], qirim[iice] = carry["qitot"], carry["qirim"]
        birim[iice], nitot[iice] = carry["birim"], carry["nitot"]
        if log_3momentIce:
            zitot[iice] = carry["zitot"]
        mflux_i = carry["mflux_i"]
        prt_sol = jnp.where(log_qxpresent, prt_sol + carry["prt_accum"] * inv_rhow * odt,
                            prt_sol)

    # ------------------------------------------------------------------------------------------!
    # End of sedimentation section
    # ==========================================================================================!

    # third and last call to compute_SCPF
    SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr = compute_SCPF(
        qc + _catsum(qitot), qr, qv, qvi, pres, ktop, kbot, kdir, scpf_on, scpf_pfrac,
        scpf_resfact, True,
    )

    # .......................................
    # homogeneous freezing of cloud and rain (k_loop_fz)

    # compute mean-mass ice diameters (estimated; rigorous approach to be implemented later)
    diam_ice = []
    for iice in range(nCat):
        dum1 = jnp.maximum(nitot[iice], nsmall)
        dum2 = _F(500.0)  # ice density
        diam_ice.append(jnp.where(
            qitot[iice] >= qsmall, _powf((qitot[iice] * _F(6.0)) / (dum1 * dum2 * pi), thrd),
            _F(0.0)))

    qc_not_small_2 = l_sedi & (qc >= qsmall) & (t < _F(233.15))
    Q_nuc = qc
    nc = jnp.where(qc_not_small_2, jnp.maximum(nc, nsmall), nc)
    N_nuc = nc

    if nCat > 1:
        # determine destination ice-phase category:
        dum1 = _F(900.0)  # density of new ice
        D_new = _powf((Q_nuc * _F(6.0)) / (pi * dum1 * N_nuc), thrd)
        iice_dest = icecat_destination([q * iSCF for q in qitot], diam_ice, D_new, deltaD_init)
    else:
        iice_dest = 0

    for iice in range(nCat):
        l_dest = qc_not_small_2 & (iice_dest == iice)
        qirim[iice] = jnp.where(l_dest, qirim[iice] + Q_nuc, qirim[iice])
        qitot[iice] = jnp.where(l_dest, qitot[iice] + Q_nuc, qitot[iice])
        birim[iice] = jnp.where(l_dest, birim[iice] + Q_nuc * inv_rho_rimeMax, birim[iice])
        nitot[iice] = jnp.where(l_dest, nitot[iice] + N_nuc, nitot[iice])
    # Z-tendency for triple-moment ice
    #  note:  this could be optimized by moving this conditional block outside of loop k_loop_fz
    #         (would need to save values of iice_dest -- ditto for homo freezing of rain)
    if log_3momentIce:
        l_z = qc_not_small_2 & (N_nuc >= nsmall)
        tmp1 = Q_nuc * _F(6.0) / (_F(900.0) * pi)  # estimate of moment_3 tendency
        nc_dsd, mu_c_fz, nu_fz, lamc_fz, lammin, lammax, cdist_fz, cdist1_fz = get_cloud_dsd2(
            qc, nc, rho, iSCF)
        mu_i_new = mu_c_fz
        for iice in range(nCat):
            l_dest = l_z & (iice_dest == iice)
            zitot[iice] = jnp.where(
                l_dest,
                zitot[iice] + G_of_mu(mu_i_new) * _sqr(tmp1) / jnp.where(l_dest, N_nuc, _F(1.0)),
                zitot[iice])
    # update theta. Note temperature is NOT updated here, but currently not used after
    th = jnp.where(qc_not_small_2, th + invexn * Q_nuc * xlf * inv_cp, th)
    qc = jnp.where(qc_not_small_2, _F(0.0), qc)  # != qc(i,k) - Q_nuc
    nc = jnp.where(qc_not_small_2, _F(0.0), nc)  # != nc(i,k) - N_nuc

    qr_not_small_2 = l_sedi & (qr >= qsmall) & (t < _F(233.15))
    Q_nuc = qr
    nr = jnp.where(qr_not_small_2, jnp.maximum(nr, nsmall), nr)
    N_nuc = nr
    if nCat > 1:
        # determine destination ice-phase category:
        dum1 = _F(900.0)  # density of new ice
        D_new = _powf((Q_nuc * _F(6.0)) / (pi * dum1 * N_nuc), thrd)
        iice_dest = icecat_destination([q * iSCF for q in qitot], diam_ice, D_new, deltaD_init)
    else:
        iice_dest = 0

    for iice in range(nCat):
        l_dest = qr_not_small_2 & (iice_dest == iice)
        qirim[iice] = jnp.where(l_dest, qirim[iice] + Q_nuc, qirim[iice])
        qitot[iice] = jnp.where(l_dest, qitot[iice] + Q_nuc, qitot[iice])
        birim[iice] = jnp.where(l_dest, birim[iice] + Q_nuc * inv_rho_rimeMax, birim[iice])
        nitot[iice] = jnp.where(l_dest, nitot[iice] + N_nuc, nitot[iice])
    # z tendency for triple moment ice
    if log_3momentIce:
        l_z = qr_not_small_2 & (N_nuc >= qsmall)
        tmp1 = Q_nuc * _F(6.0) / (_F(900.0) * pi)  # estimate of moment_3 tendency
        mu_i_new = mu_r
        for iice in range(nCat):
            l_dest = l_z & (iice_dest == iice)
            zitot[iice] = jnp.where(
                l_dest,
                zitot[iice] + G_of_mu(mu_i_new) * _sqr(tmp1) / jnp.where(l_dest, N_nuc, _F(1.0)),
                zitot[iice])
    # update theta. Note temperature is NOT updated here, but currently not used after
    th = jnp.where(qr_not_small_2, th + invexn * Q_nuc * xlf * inv_cp, th)
    qr = jnp.where(qr_not_small_2, _F(0.0), qr)  # = qr(i,k) - Q_nuc
    nr = jnp.where(qr_not_small_2, _F(0.0), nr)  # = nr(i,k) - N_nuc

    # ...................................................
    # final checks to ensure consistency of mass/number
    # and compute diagnostic fields for output (k_loop_final_diagnostics)

    # cloud:
    l_cld = qc * iSCF >= qsmall
    nc_dsd, mu_c, nu, lamc, lammin, lammax, tmp1, tmp2 = get_cloud_dsd2(qc, nc, rho, iSCF)
    diag_effc_final = jnp.where(l_cld, _F(0.5) * (mu_c + _F(3.0)) / lamc, diag_effc)
    nc_final = jnp.where(l_cld, nc_dsd, _F(0.0))
    qv_final = jnp.where(l_cld, qv, qv + qc)
    th_final = jnp.where(l_cld, th, th - invexn * qc * xxlv * inv_cp)
    qc_final = jnp.where(l_cld, qc, _F(0.0))

    # rain:
    l_rain = qr >= qsmall
    nr_dsd, mu_r, lamr, tmp1, tmp2 = get_rain_dsd2(qr, nr, mu_r, _F(1.0))
    nr_final = jnp.where(l_rain, nr_dsd, _F(0.0))
    # hm, turn off soft lambda limiter
    # non-exponential rain:
    lamr6 = lamr * lamr * lamr
    lamr6 = lamr6 * lamr6
    ze_rain = jnp.where(
        l_rain,
        jnp.maximum(
            nr_final * (mu_r + _F(6.0)) * (mu_r + _F(5.0)) * (mu_r + _F(4.0))
            * (mu_r + _F(3.0)) * (mu_r + _F(2.0)) * (mu_r + _F(1.0)) / lamr6,
            _F(1.0e-22),
        ),
        ze_rain,
    )
    qv_final = jnp.where(l_rain, qv_final, qv_final + qr)
    th_final = jnp.where(l_rain, th_final, th_final - invexn * qr * xxlv * inv_cp)
    qr_final = jnp.where(l_rain, qr, _F(0.0))

    # ice:

    nitot = _unstack(impose_max_total_Ni(jnp.stack(nitot), max_total_Ni, inv_rho))

    qitot_final, qirim_final, nitot_final, birim_final = ([None] * nCat for _ in range(4))
    zitot_final = [None] * nCat if log_3momentIce else None
    diag_effi_final, diag_vmi_final, diag_di_final, diag_rhoi_final = (
        [None] * nCat for _ in range(4))
    diag_lami_final, diag_mui_final, diag_dhmax_final = ([None] * nCat for _ in range(3))
    for iice in range(nCat):  # iice_loop_final_diagnostics
        qi_not_small = qitot[iice] >= qsmall

        # impose lower limits to prevent taking log of # < 0
        nitot[iice] = jnp.where(qi_not_small, jnp.maximum(nitot[iice], nsmall), nitot[iice])
        nr_final = jnp.where(qi_not_small, jnp.maximum(nr_final, nsmall), nr_final)

        qirim_rho, birim_rho, rhop = calc_bulkRhoRime(qitot[iice], qirim[iice], birim[iice])
        qirim[iice] = jnp.where(qi_not_small, qirim_rho, qirim[iice])
        birim[iice] = jnp.where(qi_not_small, birim_rho, birim[iice])

        dumi, dumjj, dumii, dum1, dum4, dum5 = find_lookupTable_indices_1a(
            isize, rimsize, densize, qitot[iice], nitot[iice], qirim[iice], rhop
        )

        if not log_3momentIce:

            f1pr02 = access_lookup_table(dumjj, dumii, dumi, 2, dum1, dum4, dum5)
            f1pr06 = access_lookup_table(dumjj, dumii, dumi, 6, dum1, dum4, dum5)
            f1pr09 = access_lookup_table(dumjj, dumii, dumi, 7, dum1, dum4, dum5)
            f1pr10 = access_lookup_table(dumjj, dumii, dumi, 8, dum1, dum4, dum5)
            f1pr13 = access_lookup_table(dumjj, dumii, dumi, 9, dum1, dum4, dum5)
            f1pr15 = access_lookup_table(dumjj, dumii, dumi, 11, dum1, dum4, dum5)
            f1pr16 = access_lookup_table(dumjj, dumii, dumi, 12, dum1, dum4, dum5)
            f1pr22 = access_lookup_table(dumjj, dumii, dumi, 13, dum1, dum4, dum5)  # lambda_i
            f1pr23 = access_lookup_table(dumjj, dumii, dumi, 14, dum1, dum4, dum5)  # mu_i

        else:  # triple moment ice

            # get Znorm indices

            # impose lower limits to prevent taking log of # < 0
            zitot[iice] = jnp.where(qi_not_small, jnp.maximum(zitot[iice], zsmall), zitot[iice])

            dumzz, dum6 = find_lookupTable_indices_1c(zsize, qitot[iice], zitot[iice])

            def table(index):
                return access_lookup_table_3mom(dumzz, dumjj, dumii, dumi, index, dum1, dum4,
                                                dum5, dum6)

            f1pr02 = table(2)
            f1pr06 = table(6)
            f1pr09 = table(7)
            f1pr10 = table(8)
            f1pr13 = table(9)
            f1pr15 = table(11)
            f1pr16 = table(12)
            f1pr22 = table(16)  # lambda_i
            f1pr23 = table(17)  # mu_i

        # impose mean ice size bounds (i.e. apply lambda limiters)
        nitot[iice] = jnp.where(qi_not_small, jnp.minimum(nitot[iice], f1pr09 * qitot[iice]),
                                nitot[iice])
        nitot[iice] = jnp.where(qi_not_small, jnp.maximum(nitot[iice], f1pr10 * qitot[iice]),
                                nitot[iice])

        # adjust Zitot to make sure mu is in bounds
        # note that the Zmax and Zmin are normalized and thus need to be multiplied by existing Q
        if log_3momentIce:
            dum1 = _F(6.0) / (f1pr16 * pi) * qitot[iice]  # estimate of moment3
            tmp1 = G_of_mu(_F(0.0))
            tmp2 = G_of_mu(_F(20.0))
            zitot[iice] = jnp.where(
                qi_not_small, jnp.minimum(zitot[iice], tmp1 * _sqr(dum1) / nitot[iice]),
                zitot[iice])
            zitot[iice] = jnp.where(
                qi_not_small, jnp.maximum(zitot[iice], tmp2 * _sqr(dum1) / nitot[iice]),
                zitot[iice])

        # --this should already be done in s/r 'calc_bulkRhoRime'
        l_norime = qi_not_small & (qirim[iice] < qsmall)
        qirim[iice] = jnp.where(l_norime, _F(0.0), qirim[iice])
        birim[iice] = jnp.where(l_norime, _F(0.0), birim[iice])

        # note that reflectivity from lookup table is normalized, so we need to multiply by N
        diag_vmi_final[iice] = jnp.where(qi_not_small, f1pr02 * rhofaci, diag_vmi[iice])
        diag_effi_final[iice] = jnp.where(qi_not_small, f1pr06, diag_effi[iice])  # units are in m
        diag_di_final[iice] = jnp.where(qi_not_small, f1pr15, _F(0.0))
        diag_rhoi_final[iice] = jnp.where(qi_not_small, f1pr16, diag_rhoi[iice])
        diag_lami_final[iice] = jnp.where(qi_not_small, f1pr22, diag_lami[iice])
        diag_mui_final[iice] = jnp.where(qi_not_small, f1pr23, diag_mui[iice])
        diag_dhmax_final[iice] = jnp.where(
            qi_not_small,
            maxHailSize(rho, qitot[iice], qirim[iice], nitot[iice], rhofaci, f1pr22, f1pr23),
            diag_dhmax[iice])

        # note factor of air density below is to convert from m^6/kg to m^6/m^3
        ze_ice = jnp.where(
            qi_not_small,
            jnp.maximum(ze_ice + _F(0.1892) * f1pr13 * nitot[iice] * rho, _F(1.0e-22)),
            ze_ice,
        )  # sum contribution from each ice category (note: 0.1892 = 0.176/0.93)

        qv_final = jnp.where(qi_not_small, qv_final, qv_final + qitot[iice])
        th_final = jnp.where(qi_not_small, th_final,
                             th_final - invexn * qitot[iice] * xxls * inv_cp)
        qitot_final[iice] = jnp.where(qi_not_small, qitot[iice], _F(0.0))
        nitot_final[iice] = jnp.where(qi_not_small, nitot[iice], _F(0.0))
        qirim_final[iice] = jnp.where(qi_not_small, qirim[iice], _F(0.0))
        birim_final[iice] = jnp.where(qi_not_small, birim[iice], _F(0.0))
        if log_3momentIce:
            zitot_final[iice] = jnp.where(qi_not_small, zitot[iice], _F(0.0))

    # sum ze components and convert to dBZ
    diag_ze_final = _F(10.0) * _log10f((ze_rain + ze_ice) * _F(1.0e18))

    # if qr is very small then set Nr to 0 (needs to be done here after call
    # to ice lookup table because a minimum Nr of nsmall will be set otherwise even if qr=0)
    nr_final = jnp.where(qr_final < qsmall, _F(0.0), nr_final)

    if debug_on:
        check_values(qv_final, t, qc_final, nc_final, qr_final, nr_final, qitot_final,
                     qirim_final, nitot_final, birim_final, i, it, False, 800, zitot_final,
                     l_sedi)

    # ..............................................
    # merge ice categories with similar properties

    #   note:  this should be relocated to above, such that the diagnostic
    #          ice properties are computed after merging

    if nCat > 1:

        for iice in range(nCat - 1, 0, -1):

            # simility condition (similar mean sizes); note, this condition must be the same as below (for 3-moment ice)
            tmp1 = jnp.abs(diag_di_final[iice] - diag_di_final[iice - 1])
            l_merge = ((tmp1 <= deltaD_init) & (qitot_final[iice] > _F(0.0))
                       & (qitot_final[iice - 1] > _F(0.0)))
            for field in (qitot_final, nitot_final, qirim_final, birim_final):
                field[iice - 1] = jnp.where(l_merge, field[iice - 1] + field[iice],
                                            field[iice - 1])
            for field in (qitot_final, nitot_final, qirim_final, birim_final):
                field[iice] = jnp.where(l_merge, _F(0.0), field[iice])

        if log_3momentIce:
            for iice in range(nCat - 1, 0, -1):
                # simility condition (similar mean sizes); note, this condition must be the same as above
                tmp1 = jnp.abs(diag_di_final[iice] - diag_di_final[iice - 1])
                l_merge = ((tmp1 <= deltaD_init) & (qitot_final[iice] > _F(0.0))
                           & (qitot_final[iice - 1] > _F(0.0)))
                zitot_final[iice - 1] = jnp.where(
                    l_merge, zitot_final[iice - 1] + zitot_final[iice], zitot_final[iice - 1])
                zitot_final[iice] = jnp.where(l_merge, _F(0.0), zitot_final[iice])

    # The final checks run only after sedimentation (l_sedi); otherwise the column
    # keeps its state after the process loop (if not log_hydrometeorsPresent: goto 333).
    final = dict(qc=qc_final, nc=nc_final, qr=qr_final, nr=nr_final, qitot=qitot_final,
                 qirim=qirim_final, nitot=nitot_final, birim=birim_final, zitot=zitot_final,
                 qv=qv_final, th=th_final)
    after_processes = dict(qc=qc, nc=nc, qr=qr, nr=nr, qitot=qitot, qirim=qirim, nitot=nitot,
                           birim=birim, zitot=zitot, qv=qv, th=th)
    state = _select_state(l_sedi, final, after_processes)
    diag_effc = jnp.where(l_sedi, diag_effc_final, diag_effc)
    diag_effi = [jnp.where(l_sedi, a, b) for a, b in zip(diag_effi_final, diag_effi)]
    diag_vmi = [jnp.where(l_sedi, a, b) for a, b in zip(diag_vmi_final, diag_vmi)]
    diag_di = [jnp.where(l_sedi, a, b) for a, b in zip(diag_di_final, diag_di)]
    diag_rhoi = [jnp.where(l_sedi, a, b) for a, b in zip(diag_rhoi_final, diag_rhoi)]
    diag_lami = [jnp.where(l_sedi, a, b) for a, b in zip(diag_lami_final, diag_lami)]
    diag_mui = [jnp.where(l_sedi, a, b) for a, b in zip(diag_mui_final, diag_mui)]
    diag_dhmax = [jnp.where(l_sedi, a, b) for a, b in zip(diag_dhmax_final, diag_dhmax)]
    diag_ze = jnp.where(l_sedi, diag_ze_final, _F(-99.0))
    SCF_used = jnp.where(l_sedi, SCF, SCF_2)

    # .....................................................

    # 333 continue: a column without hydrometeors or possible nucleation keeps
    # its state from before the process loop
    state = _select_state(l_column_active, state, state_333)
    diag_3d = jnp.where(l_column_active, diag_3d, _F(0.0))
    SCF_used = jnp.where(l_column_active, SCF_used, SCF_333)
    mflux_r = jnp.where(l_column_active, mflux_r, _F(0.0))
    mflux_i = jnp.where(l_column_active, mflux_i, _F(0.0))
    qc, nc, qr, nr = state["qc"], state["nc"], state["qr"], state["nr"]
    qitot, qirim, nitot, birim = state["qitot"], state["qirim"], state["nitot"], state["birim"]
    zitot, qv, th = state["zitot"], state["qv"], state["th"]

    # ......................................
    # zero out zitot if there is no qitot for triple moment
    if log_3momentIce:
        zitot = [jnp.where(qitot[iice] < qsmall, _F(0.0), zitot[iice]) for iice in range(nCat)]
    # .......................................

    if log_predictSsat:
        # recalculate supersaturation from T and qv
        t = th * _powf(_F(1.0e-5) * pres, rd * inv_cp)
        dum = qv_sat(t, pres, 0)
        ssat = qv - dum

    # calculate 'binary' cloud fraction (0 or 1) (diagnostic  only; used in GEM radiation interface)
    if scpf_on:
        SCF_out = SCF_used
    else:
        SCF_out = jnp.where(
            (qc >= qsmall) | _any_cat([q >= qsmall for q in qitot]), _F(1.0), _F(0.0))

    if debug_on:
        check_values(qv, th * tmparr1, qc, nc, qr, nr, qitot, qirim, nitot, birim, i, it, False,
                     900, zitot)

    out = dict(qc=qc, nc=nc, qr=qr, nr=nr, qv=qv, th=th, qitot=jnp.stack(qitot),
               qirim=jnp.stack(qirim), nitot=jnp.stack(nitot), birim=jnp.stack(birim),
               zitot=jnp.stack(zitot) if log_3momentIce else jnp.zeros((nCat, nk), _F),
               ssat=ssat, prt_liq=prt_liq, prt_sol=prt_sol, diag_ze=diag_ze,
               diag_effc=diag_effc, diag_effi=jnp.stack(diag_effi),
               diag_vmi=jnp.stack(diag_vmi), diag_di=jnp.stack(diag_di),
               diag_rhoi=jnp.stack(diag_rhoi), diag_dhmax=jnp.stack(diag_dhmax),
               diag_lami=jnp.stack(diag_lami), diag_mui=jnp.stack(diag_mui), diag_3d=diag_3d,
               SCF_out=SCF_out)

    # ..............................................
    # Diagnostics -- visibility:

    if l_vis:

        diag_vis = jnp.full_like(qc, 3.0 * maxVIS)
        diag_vis1 = jnp.full_like(qc, 3.0 * maxVIS)
        diag_vis2 = jnp.full_like(qc, 3.0 * maxVIS)
        diag_vis3 = jnp.full_like(qc, 3.0 * maxVIS)

        # VIS1:  component through liquid cloud (fog); based on Gultepe and Milbrandt, 2007)
        tmp1 = qc * rho * _F(1.0e3)  # LWC [g m-3]
        tmp2 = nc * rho * _F(1.0e-6)  # Nc  [cm-3]
        diag_vis1 = jnp.where(
            (tmp1 > _F(0.005)) & (tmp2 > _F(1.0)),
            jnp.maximum(minVIS, _F(1000.0) * (_F(1.13) * _powf(tmp1 * tmp2, _F(-0.51)))),
            diag_vis1)  # based on FRAM [GM2007, eqn (4)

        # VIS2: component through rain;  based on Gultepe and Milbrandt, 2008, Table 2 eqn (1)
        tmp1 = mflux_r * inv_rhow * _F(3.6e6)  # rain rate [mm h-1]
        diag_vis2 = jnp.where(
            tmp1 > _F(0.01),
            jnp.maximum(minVIS, _F(1000.0) * (_F(-4.12) * _powf(tmp1, _F(0.176)) + _F(9.01))),
            diag_vis2)  # [m]

        # VIS3: component through snow;  based on Gultepe and Milbrandt, 2008, Table 2 eqn (6)
        tmp1 = mflux_i * inv_rhow * _F(3.6e6)  # snow rate, liq-eq [mm h-1]
        diag_vis3 = jnp.where(
            tmp1 > _F(0.01),
            jnp.maximum(minVIS, _F(1000.0) * (_F(1.10) * _powf(tmp1, _F(-0.701)))),
            diag_vis3)  # [m]

        # VIS:  visibility due to reduction from all components 1, 2, and 3
        #      (based on sum of extinction coefficients and Koschmieders's Law)
        diag_vis = jnp.minimum(maxVIS, _F(1.0) / (_F(1.0) / diag_vis1 + _F(1.0) / diag_vis2
                                                 + _F(1.0) / diag_vis3))
        diag_vis1 = jnp.minimum(maxVIS, diag_vis1)
        diag_vis2 = jnp.minimum(maxVIS, diag_vis2)
        diag_vis3 = jnp.minimum(maxVIS, diag_vis3)

        out.update(diag_vis=diag_vis, diag_vis1=diag_vis1, diag_vis2=diag_vis2,
                   diag_vis3=diag_vis3)

    # ...........................................................................................
    # Compute diagnostic hydrometeor types for output as 3D fields and
    # for partitioning into corresponding surface precipitation rates.

    if l_type_diags:
        type_diags, type_status = _p3_type_diags(
            qr, nr, qitot, qirim, out["diag_di"], out["diag_rhoi"], prt_liq, prt_sol, dt, it,
            kbot, ktop, nCat, l_qi_type)
        out.update(type_diags)
        status = jnp.where(type_status != STATUS_OK, type_status, status)

    out["global_status"] = status
    return out


def _p3_type_diags(qr, nr, qitot, qirim, diag_di, diag_rhoi, prt_liq, prt_sol, dt, it, kbot,
                   ktop, nCat, l_qi_type):
    """compute_type_diags block at the end of p3_main, for one column.

    Returns the precipitation rates by type, qi_type (n_qiType, nk) and the
    status (STATUS_ERROR for an unrealistic rime fraction).
    """
    freq3DtypeDiag = _np_f(1.0)  # frequency (min) for full-column diagnostics
    thres_raindrop = _F(100.0e-6)  # size threshold for drizzle vs. rain
    k = jnp.arange(qr.shape[0])
    status = jnp.asarray(STATUS_OK, _I)

    prt_drzl = prt_rain = prt_crys = prt_snow = _F(0.0)
    prt_grpl = prt_pell = prt_hail = prt_sndp = _F(0.0)
    qi_type = jnp.zeros((n_qiType,) + qr.shape, _F)

    if freq3DtypeDiag > 0.0 and np.fmod(_np_f(it) * _np_f(dt), freq3DtypeDiag * _np_f(60.0)) == 0.0:
        # diagnose hydrometeor types for full columns
        ktop_typeDiag = ktop
    else:
        # diagnose hydrometeor types at bottom level only (for specific precip rates)
        ktop_typeDiag = kbot
    l_levels = k <= ktop_typeDiag

    # -- rain vs. drizzle:
    # note:  these can be broken down further (outside of microphysics) into
    #       liquid rain (drizzle) vs. freezing rain (drizzle) based on sfc temp.
    l_rain = l_levels & (qr > qsmall) & (nr > nsmall)
    tmp1 = _powf(qr / (pi * rhow * jnp.where(l_rain, nr, _F(1.0))), thrd)  # mean-mass diameter
    Q_drizzle = jnp.where(l_rain & (tmp1 < thres_raindrop), qr, _F(0.0))
    Q_rain = jnp.where(l_rain & ~(tmp1 < thres_raindrop), qr, _F(0.0))

    prt_drzl = jnp.where(Q_drizzle[kbot] > _F(0.0), prt_liq, prt_drzl)
    prt_rain = jnp.where(~(Q_drizzle[kbot] > _F(0.0)) & (Q_rain[kbot] > _F(0.0)), prt_liq,
                         prt_rain)

    # -- ice-phase:
    Q_types = []
    for iice in range(nCat):  # iice_loop_diag

        # Note: The following partitioning of ice into types is subjective.  However,
        #      this is a diagnostic only; it does not affect the model solution.

        l_ice = l_levels & (qitot[iice] > qsmall)
        tmp1 = qirim[iice] / jnp.where(l_ice, qitot[iice], _F(1.0))  # rime mass fraction
        l_trace = tmp1 < _F(0.1)  # zero or trace rime:
        l_light = (tmp1 >= _F(0.1)) & (tmp1 < _F(0.6))  # lightly rimed:
        l_heavy = (tmp1 >= _F(0.6)) & (tmp1 <= _F(1.0))  # moderate-to-heavily rimed:
        l_dense = diag_rhoi[iice] >= _F(700.0)
        Q_crystals = jnp.where(l_ice & l_trace & (diag_di[iice] < _F(150.0e-6)), qitot[iice], 0.0)
        Q_ursnow = jnp.where(l_ice & l_trace & ~(diag_di[iice] < _F(150.0e-6)), qitot[iice], 0.0)
        Q_lrsnow = jnp.where(l_ice & l_light, qitot[iice], 0.0)
        Q_grpl = jnp.where(l_ice & l_heavy & ~l_dense, qitot[iice], 0.0)
        Q_pellets = jnp.where(l_ice & l_heavy & l_dense & (diag_di[iice] < _F(1.0e-3)),
                              qitot[iice], 0.0)
        Q_hail = jnp.where(l_ice & l_heavy & l_dense & ~(diag_di[iice] < _F(1.0e-3)),
                           qitot[iice], 0.0)
        # STOP -- unrealistic rime fraction
        l_bad = l_ice & ~(l_trace | l_light | l_heavy)
        status = jnp.where(jnp.any(l_bad), STATUS_ERROR, status)
        Q_types.append((Q_crystals, Q_ursnow, Q_lrsnow, Q_grpl, Q_hail, Q_pellets))

        # diagnostics for sfc precipitation rates: (liquid-equivalent volume flux, m s-1)
        #  note: these are summed for all ice categories
        l_crys = Q_crystals[kbot] > _F(0.0)
        l_ur = ~l_crys & (Q_ursnow[kbot] > _F(0.0))
        l_lr = ~l_crys & ~l_ur & (Q_lrsnow[kbot] > _F(0.0))
        l_gr = ~l_crys & ~l_ur & ~l_lr & (Q_grpl[kbot] > _F(0.0))
        l_pe = ~l_crys & ~l_ur & ~l_lr & ~l_gr & (Q_pellets[kbot] > _F(0.0))
        l_ha = ~l_crys & ~l_ur & ~l_lr & ~l_gr & ~l_pe & (Q_hail[kbot] > _F(0.0))
        prt_crys = jnp.where(l_crys, prt_crys + prt_sol, prt_crys)  # precip rate of small crystals
        prt_snow = jnp.where(l_ur | l_lr, prt_snow + prt_sol, prt_snow)  # precip rate of unrimed + lightly rimed snow
        prt_grpl = jnp.where(l_gr, prt_grpl + prt_sol, prt_grpl)  # precip rate of graupel
        prt_pell = jnp.where(l_pe, prt_pell + prt_sol, prt_pell)  # precip rate of ice pellets
        prt_hail = jnp.where(l_ha, prt_hail + prt_sol, prt_hail)  # precip rate of hail

        # precip rate of unmelted total "snow":
        #  For now, an instananeous solid-to-liquid ratio (tmp1) is assumed and is multiplied
        #  by the total liquid-equivalent precip rates of snow (small crystals + lightly-rime + ..)
        #  Later, this can be computed explicitly as the volume flux of unmelted ice.
        tmp1 = _F(1000.0) / jnp.maximum(_F(1.0), _F(5.0) * diag_rhoi[iice][kbot])
        prt_sndp = prt_sndp + tmp1 * (prt_crys + prt_snow + prt_grpl)

    # - for output of 3D fields of diagnostic ice-phase hydrometeor type
    if ktop_typeDiag == ktop and l_qi_type:
        for ii in range(nCat):
            qi_type = qi_type + jnp.stack(Q_types[ii])

    type_diags = dict(prt_drzl=prt_drzl, prt_rain=prt_rain, prt_crys=prt_crys,
                      prt_snow=prt_snow, prt_grpl=prt_grpl, prt_pell=prt_pell,
                      prt_hail=prt_hail, prt_sndp=prt_sndp, qi_type=qi_type)
    return type_diags, status


def _sedi_cond(carry):
    # do while (dt_left.gt.1.e-4)
    return carry["dt_left"] > _F(1.0e-4)


def _catsum(fields):
    # Fortran sum over the category dimension, in category order
    total = fields[0]
    for field in fields[1:]:
        total = total + field
    return total


def _any_cat(conditions):
    # a condition holding for any ice category
    result = conditions[0]
    for condition in conditions[1:]:
        result = result | condition
    return result


def _unstack(stacked):
    return [stacked[iice] for iice in range(stacked.shape[0])]


def _where_cat(mask, stacked, fields):
    # per-category select between a stacked update and the category list
    return [jnp.where(mask, stacked[iice], field) for iice, field in enumerate(fields)]


def _select_state(mask, state_true, state_false):
    # select a state dictionary of level arrays and category lists by a mask
    selected = {}
    for name, value in state_true.items():
        other = state_false[name]
        if value is None:
            selected[name] = None
        elif isinstance(value, list):
            selected[name] = [jnp.where(mask, a, b) for a, b in zip(value, other)]
        else:
            selected[name] = jnp.where(mask, value, other)
    return selected


def _shift_down(flux):
    # flux(k+kdir), with zero flux above the top level
    return jnp.concatenate([flux[1:], jnp.zeros_like(flux[:1])])


def _sqr(x):
    # Fortran x**2
    return x * x


def _cube(x):
    # Fortran x**3
    return x * x * x


def _pow4(x):
    # Fortran x**4
    x2 = x * x
    return x2 * x2


# ==========================================================================================!
def access_lookup_table(dumjj, dumii, dumi, index, dum1, dum4, dum5):
    """Interpolate a quantity of the ice lookup table at the indices and
    weights from find_lookupTable_indices_1a.

    Returns:
        proc
    """
    table = jnp.asarray(itab[..., index - 1])

    def tab(jj, ii, i):
        return table[jj - 1, ii - 1, i - 1]

    # get value at current density index

    # first interpolate for current rimed fraction index

    iproc1 = tab(dumjj, dumii, dumi) + (dum1 - _real(dumi)) * (
        tab(dumjj, dumii, dumi + 1) - tab(dumjj, dumii, dumi)
    )

    # linearly interpolate to get process rates for rimed fraction index + 1

    gproc1 = tab(dumjj, dumii + 1, dumi) + (dum1 - _real(dumi)) * (
        tab(dumjj, dumii + 1, dumi + 1) - tab(dumjj, dumii + 1, dumi)
    )

    tmp1 = iproc1 + (dum4 - _real(dumii)) * (gproc1 - iproc1)

    # get value at density index + 1

    # first interpolate for current rimed fraction index

    iproc1 = tab(dumjj + 1, dumii, dumi) + (dum1 - _real(dumi)) * (
        tab(dumjj + 1, dumii, dumi + 1) - tab(dumjj + 1, dumii, dumi)
    )

    # linearly interpolate to get process rates for rimed fraction index + 1

    gproc1 = tab(dumjj + 1, dumii + 1, dumi) + (dum1 - _real(dumi)) * (
        tab(dumjj + 1, dumii + 1, dumi + 1) - tab(dumjj + 1, dumii + 1, dumi)
    )

    tmp2 = iproc1 + (dum4 - _real(dumii)) * (gproc1 - iproc1)

    # get final process rate
    proc = tmp1 + (dum5 - _real(dumjj)) * (tmp2 - tmp1)

    return proc


# ------------------------------------------------------------------------------------------!
def access_lookup_table_coll(dumjj, dumii, dumj, dumi, index, dum1, dum3, dum4, dum5):
    """This subroutine interpolates lookup table values for rain/ice collection processes

    Returns:
        proc
    """
    table = jnp.asarray(itabcoll[..., index - 1])

    def tab(jj, ii, i, j):
        return table[jj - 1, ii - 1, i - 1, j - 1]

    # current density index

    # current rime fraction index
    dproc1 = tab(dumjj, dumii, dumi, dumj) + (dum1 - _real(dumi)) * (
        tab(dumjj, dumii, dumi + 1, dumj) - tab(dumjj, dumii, dumi, dumj)
    )

    dproc2 = tab(dumjj, dumii, dumi, dumj + 1) + (dum1 - _real(dumi)) * (
        tab(dumjj, dumii, dumi + 1, dumj + 1) - tab(dumjj, dumii, dumi, dumj + 1)
    )

    iproc1 = dproc1 + (dum3 - _real(dumj)) * (dproc2 - dproc1)

    # rime fraction index + 1

    dproc1 = tab(dumjj, dumii + 1, dumi, dumj) + (dum1 - _real(dumi)) * (
        tab(dumjj, dumii + 1, dumi + 1, dumj) - tab(dumjj, dumii + 1, dumi, dumj)
    )

    dproc2 = tab(dumjj, dumii + 1, dumi, dumj + 1) + (dum1 - _real(dumi)) * (
        tab(dumjj, dumii + 1, dumi + 1, dumj + 1) - tab(dumjj, dumii + 1, dumi, dumj + 1)
    )

    gproc1 = dproc1 + (dum3 - _real(dumj)) * (dproc2 - dproc1)
    tmp1 = iproc1 + (dum4 - _real(dumii)) * (gproc1 - iproc1)

    # density index + 1

    # current rime fraction index

    dproc1 = tab(dumjj + 1, dumii, dumi, dumj) + (dum1 - _real(dumi)) * (
        tab(dumjj + 1, dumii, dumi + 1, dumj) - tab(dumjj + 1, dumii, dumi, dumj)
    )

    dproc2 = tab(dumjj + 1, dumii, dumi, dumj + 1) + (dum1 - _real(dumi)) * (
        tab(dumjj + 1, dumii, dumi + 1, dumj + 1) - tab(dumjj + 1, dumii, dumi, dumj + 1)
    )

    iproc1 = dproc1 + (dum3 - _real(dumj)) * (dproc2 - dproc1)

    # rime fraction index + 1

    dproc1 = tab(dumjj + 1, dumii + 1, dumi, dumj) + (dum1 - _real(dumi)) * (
        tab(dumjj + 1, dumii + 1, dumi + 1, dumj) - tab(dumjj + 1, dumii + 1, dumi, dumj)
    )

    dproc2 = tab(dumjj + 1, dumii + 1, dumi, dumj + 1) + (dum1 - _real(dumi)) * (
        tab(dumjj + 1, dumii + 1, dumi + 1, dumj + 1) - tab(dumjj + 1, dumii + 1, dumi, dumj + 1)
    )

    gproc1 = dproc1 + (dum3 - _real(dumj)) * (dproc2 - dproc1)
    tmp2 = iproc1 + (dum4 - _real(dumii)) * (gproc1 - iproc1)

    # interpolate over density to get final values
    proc = tmp1 + (dum5 - _real(dumjj)) * (tmp2 - tmp1)

    return proc


# ------------------------------------------------------------------------------------------!
def access_lookup_table_colli(dumjjc, dumiic, dumic, dumjj, dumii, dumi, index, dum1c, dum4c,
                              dum5c, dum1, dum4, dum5):
    """Interpolate an ice-ice collection quantity of lookup table 2 (index 1:
    itabcolli1, 2: itabcolli2) at the indices and weights from
    find_lookupTable_indices_2; the 'c' indices are those of the collectee.

    JAX adaptation: the 64-point interpolation, written out in the source, is
    built by nested functions with the same order of operations (over dumic,
    dumi, dumii, dumjj, dumiic and finally dumjjc).

    Returns:
        proc
    """
    table = jnp.asarray(itabcolli1 if index == 1 else itabcolli2)

    def tab(ic, iic, jjc, i, ii, jj):
        return table[ic - 1, iic - 1, jjc - 1, i - 1, ii - 1, jj - 1]

    def over_i(iic, jjc, ii, jj):
        dproc11 = tab(dumic, iic, jjc, dumi, ii, jj) + (dum1c - _real(dumic)) * (
            tab(dumic + 1, iic, jjc, dumi, ii, jj) - tab(dumic, iic, jjc, dumi, ii, jj))
        dproc12 = tab(dumic, iic, jjc, dumi + 1, ii, jj) + (dum1c - _real(dumic)) * (
            tab(dumic + 1, iic, jjc, dumi + 1, ii, jj) - tab(dumic, iic, jjc, dumi + 1, ii, jj))
        return dproc11 + (dum1 - _real(dumi)) * (dproc12 - dproc11)

    def over_ii(iic, jjc, jj):
        iproc1 = over_i(iic, jjc, dumii, jj)
        iproc2 = over_i(iic, jjc, dumii + 1, jj)
        return iproc1 + (dum4 - _real(dumii)) * (iproc2 - iproc1)

    def over_jj(iic, jjc):
        tmp1 = over_ii(iic, jjc, dumjj)
        tmp2 = over_ii(iic, jjc, dumjj + 1)
        return tmp1 + (dum5 - _real(dumjj)) * (tmp2 - tmp1)

    def over_iic(jjc):
        gproc1 = over_jj(dumiic, jjc)
        gproc2 = over_jj(dumiic + 1, jjc)
        return gproc1 + (dum4c - _real(dumiic)) * (gproc2 - gproc1)

    rproc1 = over_iic(dumjjc)
    rproc2 = over_iic(dumjjc + 1)
    proc = rproc1 + (dum5c - _real(dumjjc)) * (rproc2 - rproc1)

    return proc


# ------------------------------------------------------------------------------------------!
def access_lookup_table_3mom(dumzz, dumjj, dumii, dumi, index, dum1, dum4, dum5, dum6):
    """Interpolate a quantity of the 3-moment ice lookup table at the indices
    and weights from find_lookupTable_indices_1a and _1c.

    Returns:
        proc
    """
    table = jnp.asarray(itab_3mom[..., index - 1])

    def tab(zz, jj, ii, i):
        return table[zz - 1, jj - 1, ii - 1, i - 1]

    def at_G(zz):
        # get value at current density index

        # first interpolate for current rimed fraction index
        iproc1 = tab(zz, dumjj, dumii, dumi) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj, dumii, dumi + 1) - tab(zz, dumjj, dumii, dumi))

        # linearly interpolate to get process rates for rimed fraction index + 1
        gproc1 = tab(zz, dumjj, dumii + 1, dumi) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj, dumii + 1, dumi + 1) - tab(zz, dumjj, dumii + 1, dumi))

        tmp1 = iproc1 + (dum4 - _real(dumii)) * (gproc1 - iproc1)

        # get value at density index + 1

        # first interpolate for current rimed fraction index
        iproc1 = tab(zz, dumjj + 1, dumii, dumi) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj + 1, dumii, dumi + 1) - tab(zz, dumjj + 1, dumii, dumi))

        # linearly interpolate to get process rates for rimed fraction index + 1
        gproc1 = tab(zz, dumjj + 1, dumii + 1, dumi) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj + 1, dumii + 1, dumi + 1) - tab(zz, dumjj + 1, dumii + 1, dumi))

        tmp2 = iproc1 + (dum4 - _real(dumii)) * (gproc1 - iproc1)

        # get process rate
        return tmp1 + (dum5 - _real(dumjj)) * (tmp2 - tmp1)

    # get value at current G index
    rproc1 = at_G(dumzz)

    # .............................................................
    # get value at G index + 1
    rproc2 = at_G(dumzz + 1)

    # get final process rate
    proc = rproc1 + (dum6 - _real(dumzz)) * (rproc2 - rproc1)

    return proc


# ------------------------------------------------------------------------------------------!
def access_lookup_table_coll_3mom(dumzz, dumjj, dumii, dumj, dumi, index, dum1, dum3, dum4, dum5,
                                  dum6):
    """This subroutine interpolates lookup table values for rain/ice collection processes

    Returns:
        proc
    """
    table = jnp.asarray(itabcoll_3mom[..., index - 1])

    def tab(zz, jj, ii, i, j):
        return table[zz - 1, jj - 1, ii - 1, i - 1, j - 1]

    def at_G(zz):
        # current density index

        # current rime fraction index
        dproc1 = tab(zz, dumjj, dumii, dumi, dumj) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj, dumii, dumi + 1, dumj) - tab(zz, dumjj, dumii, dumi, dumj))
        dproc2 = tab(zz, dumjj, dumii, dumi, dumj + 1) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj, dumii, dumi + 1, dumj + 1) - tab(zz, dumjj, dumii, dumi, dumj + 1))
        iproc1 = dproc1 + (dum3 - _real(dumj)) * (dproc2 - dproc1)

        # rime fraction index + 1
        dproc1 = tab(zz, dumjj, dumii + 1, dumi, dumj) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj, dumii + 1, dumi + 1, dumj) - tab(zz, dumjj, dumii + 1, dumi, dumj))
        dproc2 = tab(zz, dumjj, dumii + 1, dumi, dumj + 1) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj, dumii + 1, dumi + 1, dumj + 1)
            - tab(zz, dumjj, dumii + 1, dumi, dumj + 1))
        gproc1 = dproc1 + (dum3 - _real(dumj)) * (dproc2 - dproc1)
        tmp1 = iproc1 + (dum4 - _real(dumii)) * (gproc1 - iproc1)

        # density index + 1

        # current rime fraction index
        dproc1 = tab(zz, dumjj + 1, dumii, dumi, dumj) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj + 1, dumii, dumi + 1, dumj) - tab(zz, dumjj + 1, dumii, dumi, dumj))
        dproc2 = tab(zz, dumjj + 1, dumii, dumi, dumj + 1) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj + 1, dumii, dumi + 1, dumj + 1)
            - tab(zz, dumjj + 1, dumii, dumi, dumj + 1))
        iproc1 = dproc1 + (dum3 - _real(dumj)) * (dproc2 - dproc1)

        # rime fraction index + 1
        dproc1 = tab(zz, dumjj + 1, dumii + 1, dumi, dumj) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj + 1, dumii + 1, dumi + 1, dumj)
            - tab(zz, dumjj + 1, dumii + 1, dumi, dumj))
        dproc2 = tab(zz, dumjj + 1, dumii + 1, dumi, dumj + 1) + (dum1 - _real(dumi)) * (
            tab(zz, dumjj + 1, dumii + 1, dumi + 1, dumj + 1)
            - tab(zz, dumjj + 1, dumii + 1, dumi, dumj + 1))
        gproc1 = dproc1 + (dum3 - _real(dumj)) * (dproc2 - dproc1)
        tmp2 = iproc1 + (dum4 - _real(dumii)) * (gproc1 - iproc1)

        # interpolate over density
        return tmp1 + (dum5 - _real(dumjj)) * (tmp2 - tmp1)

    # current G index
    rproc1 = at_G(dumzz)

    # .....................................................................................
    # G index + 1
    rproc2 = at_G(dumzz + 1)

    # get final process rate by interpolation over G
    proc = rproc1 + (dum6 - _real(dumzz)) * (rproc2 - rproc1)

    return proc


# ------------------------------------------------------------------------------------------!
def polysvp1(T, i_type):
    """COMPUTE SATURATION VAPOR PRESSURE
    POLYSVP1 RETURNED IN UNITS OF PA.
    T IS INPUT IN UNITS OF K.
    i_type REFERS TO SATURATION WITH RESPECT TO LIQUID (0) OR ICE (1)

    Returns:
        polysvp1
    """
    # REPLACE GOFF-GRATCH WITH FASTER FORMULATION FROM FLATAU ET AL. 1992, TABLE 4 (RIGHT-HAND COLUMN)

    # ice
    a0i, a1i, a2i, a3i, a4i, a5i, a6i, a7i, a8i = (
        _F(6.11147274), _F(0.503160820), _F(0.188439774e-1),
        _F(0.420895665e-3), _F(0.615021634e-5), _F(0.602588177e-7),
        _F(0.385852041e-9), _F(0.146898966e-11), _F(0.252751365e-14),
    )

    # liquid
    # V1.7
    a0, a1, a2, a3, a4, a5, a6, a7, a8 = (
        _F(6.11239921), _F(0.443987641), _F(0.142986287e-1),
        _F(0.264847430e-3), _F(0.302950461e-5), _F(0.206739458e-7),
        _F(0.640689451e-10), _F(-0.952447341e-13), _F(-0.976195544e-15),
    )

    t = jnp.asarray(T, _F)
    dt = t - _F(273.15)

    # ICE
    # hm 11/16/20, use Goff-Gratch for T < 195.8 K and Flatau et al. equal or above 195.8 K
    ice_flatau = (
        a0i + dt * (a1i + dt * (a2i + dt * (a3i + dt * (a4i + dt * (a5i + dt * (a6i + dt * (a7i + a8i * dt)))))))
    ) * _F(100.0)
    ice_goff = _powf(
        _F(10.0),
        _F(-9.09718) * (_F(273.16) / t - _F(1.0))
        - _F(3.56654) * _log10f(_F(273.16) / t)
        + _F(0.876793) * (_F(1.0) - t / _F(273.16))
        + _log10f(_F(6.1071)),
    ) * _F(100.0)
    ice = jnp.where(t >= _F(195.8), ice_flatau, ice_goff)

    # LIQUID
    # hm 11/16/20, use Goff-Gratch for T < 202.0 K and Flatau et al. equal or above 202.0 K
    liq_flatau = (
        a0 + dt * (a1 + dt * (a2 + dt * (a3 + dt * (a4 + dt * (a5 + dt * (a6 + dt * (a7 + a8 * dt)))))))
    ) * _F(100.0)
    # note: uncertain below -70 C, but produces physical values (non-negative) unlike flatau
    liq_goff = _powf(
        _F(10.0),
        _F(-7.90298) * (_F(373.16) / t - _F(1.0))
        + _F(5.02808) * _log10f(_F(373.16) / t)
        - _F(1.3816e-7) * (_powf(_F(10.0), _F(11.344) * (_F(1.0) - t / _F(373.16))) - _F(1.0))
        + _F(8.1328e-3) * (_powf(_F(10.0), _F(-3.49149) * (_F(373.16) / t - _F(1.0))) - _F(1.0))
        + _log10f(_F(1013.246)),
    ) * _F(100.0)
    liq = jnp.where(t >= _F(202.0), liq_flatau, liq_goff)

    if i_type == 1:
        polysvp1 = jnp.where(t < _F(273.15), ice, liq)
    else:
        polysvp1 = liq

    return polysvp1


# ------------------------------------------------------------------------------------------!
_DERF_A = np.array([
    0.00000000005958930743E0, -0.00000000113739022964E0,
    0.00000001466005199839E0, -0.00000016350354461960E0,
    0.00000164610044809620E0, -0.00001492559551950604E0,
    0.00012055331122299265E0, -0.00085483269811296660E0,
    0.00522397762482322257E0, -0.02686617064507733420E0,
    0.11283791670954881569E0, -0.37612638903183748117E0,
    1.12837916709551257377E0,
    0.00000000002372510631E0, -0.00000000045493253732E0,
    0.00000000590362766598E0, -0.00000006642090827576E0,
    0.00000067595634268133E0, -0.00000621188515924000E0,
    0.00005103883009709690E0, -0.00037015410692956173E0,
    0.00233307631218880978E0, -0.01254988477182192210E0,
    0.05657061146827041994E0, -0.21379664776456006580E0,
    0.84270079294971486929E0,
    0.00000000000949905026E0, -0.00000000018310229805E0,
    0.00000000239463074000E0, -0.00000002721444369609E0,
    0.00000028045522331686E0, -0.00000261830022482897E0,
    0.00002195455056768781E0, -0.00016358986921372656E0,
    0.00107052153564110318E0, -0.00608284718113590151E0,
    0.02986978465246258244E0, -0.13055593046562267625E0,
    0.67493323603965504676E0,
    0.00000000000382722073E0, -0.00000000007421598602E0,
    0.00000000097930574080E0, -0.00000001126008898854E0,
    0.00000011775134830784E0, -0.00000111992758382650E0,
    0.00000962023443095201E0, -0.00007404402135070773E0,
    0.00050689993654144881E0, -0.00307553051439272889E0,
    0.01668977892553165586E0, -0.08548534594781312114E0,
    0.56909076642393639985E0,
    0.00000000000155296588E0, -0.00000000003032205868E0,
    0.00000000040424830707E0, -0.00000000471135111493E0,
    0.00000005011915876293E0, -0.00000048722516178974E0,
    0.00000430683284629395E0, -0.00003445026145385764E0,
    0.00024879276133931664E0, -0.00162940941748079288E0,
    0.00988786373932350462E0, -0.05962426839442303805E0,
    0.49766113250947636708E0,
], dtype=np.float32)
_DERF_B = np.array([
    -0.00000000029734388465E0, 0.00000000269776334046E0,
    -0.00000000640788827665E0, -0.00000001667820132100E0,
    -0.00000021854388148686E0, 0.00000266246030457984E0,
    0.00001612722157047886E0, -0.00025616361025506629E0,
    0.00015380842432375365E0, 0.00815533022524927908E0,
    -0.01402283663896319337E0, -0.19746892495383021487E0,
    0.71511720328842845913E0,
    -0.00000000001951073787E0, -0.00000000032302692214E0,
    0.00000000522461866919E0, 0.00000000342940918551E0,
    -0.00000035772874310272E0, 0.00000019999935792654E0,
    0.00002687044575042908E0, -0.00011843240273775776E0,
    -0.00080991728956032271E0, 0.00661062970502241174E0,
    0.00909530922354827295E0, -0.20160072778491013140E0,
    0.51169696718727644908E0,
    0.00000000003147682272E0, -0.00000000048465972408E0,
    0.00000000063675740242E0, 0.00000003377623323271E0,
    -0.00000015451139637086E0, -0.00000203340624738438E0,
    0.00001947204525295057E0, 0.00002854147231653228E0,
    -0.00101565063152200272E0, 0.00271187003520095655E0,
    0.02328095035422810727E0, -0.16725021123116877197E0,
    0.32490054966649436974E0,
    0.00000000002319363370E0, -0.00000000006303206648E0,
    -0.00000000264888267434E0, 0.00000002050708040581E0,
    0.00000011371857327578E0, -0.00000211211337219663E0,
    0.00000368797328322935E0, 0.00009823686253424796E0,
    -0.00065860243990455368E0, -0.00075285814895230877E0,
    0.02585434424202960464E0, -0.11637092784486193258E0,
    0.18267336775296612024E0,
    -0.00000000000367789363E0, 0.00000000020876046746E0,
    -0.00000000193319027226E0, -0.00000000435953392472E0,
    0.00000018006992266137E0, -0.00000078441223763969E0,
    -0.00000675407647949153E0, 0.00008428418334440096E0,
    -0.00017604388937031815E0, -0.00239729611435071610E0,
    0.02064129023876022970E0, -0.06905562880005864105E0,
    0.09084526782065478489E0,
], dtype=np.float32)


def DERF(X):
    """Error function in single precision, from piecewise polynomial fits
    (the coefficient tables are those of the source DATA statements).

    Returns:
        DERF
    """
    A = jnp.asarray(_DERF_A)
    B = jnp.asarray(_DERF_B)

    W = jnp.abs(X)

    # W < 2.2D0
    T = W * W
    K = _int(T)
    T = T - _real(K)
    K = jnp.clip(K * 13, 0, 52)
    Y_small = A[K]
    for j in range(1, 13):
        Y_small = Y_small * T + A[K + j]
    Y_small = Y_small * W

    # W < 6.9D0
    K = _int(W)
    T = W - _real(K)
    K = jnp.clip(13 * (K - 2), 0, 52)
    Y_mid = B[K]
    for j in range(1, 13):
        Y_mid = Y_mid * T + B[K + j]
    Y_mid = Y_mid * Y_mid
    Y_mid = Y_mid * Y_mid
    Y_mid = Y_mid * Y_mid
    Y_mid = _F(1.0) - Y_mid * Y_mid

    W_dp = jnp.asarray(W, _D)
    Y = jnp.where(W_dp < 2.2, Y_small, jnp.where(W_dp < 6.9, Y_mid, _F(1.0)))
    Y = jnp.where(X < _F(0.0), -Y, Y)
    DERF = Y

    return DERF


# ==========================================================================================!
def isnan(arg1):
    """True where arg1 is not a number.

    Returns:
        isnan
    """
    isnan = arg1 != arg1

    return isnan


# ==========================================================================================!
def icecat_destination(Qi, Di, D_nuc, deltaD_init):
    """Returns the index of the destination ice category into which new ice is nucleated.

    New ice will be nucleated into the category in which the existing ice is
    closest in size to the ice being nucleated.  The exception is that if the
    size difference between the nucleated ice and existing ice exceeds a threshold
    value for all categories, then ice is initiated into a new category.

    D_nuc        = mean diameter of new particles being added to a category
    D(i)         = mean diameter of particles in category i
    diff(i)      = |D(i) - D_nuc|
    deltaD_init  = threshold size difference to consider a new (empty) category
    mindiff      = minimum of all diff(i) (for non-empty categories)

    POSSIBLE CASES                      DESTINATION CATEGORY
    ---------------                      --------------------
    case 1:  all empty                  category 1
    case 2:  all full                   category with smallest diff
    case 3:  partly full
     case 3a:  mindiff <  diff_thrs     category with smallest diff
     case 3b:  mindiff >= diff_thrs     first empty category

    JAX adaptation: Qi and Di are lists over the categories of level arrays,
    and the result is the zero-based category index at each level. The error
    branch at the end of the source cannot be reached and is omitted.

    Arguments:
        Qi: ice mass mixing ratio of each category
        Di: mean diameter of each category
        D_nuc: mean diameter of the new particles
        deltaD_init: threshold size difference to consider a new (empty) category

    Returns:
        iice_dest
    """
    qsmall_loc = _F(1.0e-14)

    n_cat = len(Qi)

    all_full = jnp.ones_like(Qi[0], bool)
    mindiff = jnp.full_like(Qi[0], 9.0e9)
    i_mindiff = jnp.zeros_like(Qi[0], _I)
    i_firstEmptyCategory = jnp.full_like(Qi[0], -1, _I)
    for iice in range(n_cat):
        l_full = Qi[iice] >= qsmall_loc
        diff = jnp.abs(Di[iice] - D_nuc)
        l_closer = l_full & (diff < mindiff)
        mindiff = jnp.where(l_closer, diff, mindiff)
        i_mindiff = jnp.where(l_closer, iice, i_mindiff)
        all_full = all_full & l_full
        i_firstEmptyCategory = jnp.where(~l_full & (i_firstEmptyCategory < 0), iice,
                                         i_firstEmptyCategory)

    iice_dest = jnp.where(
        _catsum(Qi) < qsmall_loc,
        0,  # case 1:
        jnp.where(
            all_full,
            i_mindiff,  # case 2:
            jnp.where(mindiff < deltaD_init, i_mindiff,  # case 3a:
                      i_firstEmptyCategory),  # case 3b:
        ),
    )

    return iice_dest


# ==========================================================================================!
def find_lookupTable_indices_1a(isize, rimsize, densize, qitot, nitot, qirim, rhop):
    """Finds indices in 3D ice (only) lookup table.
     - used for P3 v4

    Returns:
        (dumi, dumjj, dumii, dum1, dum4, dum5)
    """
    # find index for qi (normalized ice mass mixing ratio = qitot/nitot)

    # we are inverting this equation from the lookup table to solve for i:
    # qitot/nitot=800**((i+10)*0.1)*1.e-18, for lookup table beta >= 9
    # dum1 = (alog10(qitot/nitot)+18.)/(0.1*alog10(800.)) - 10.
    dum1 = (_log10f(qitot / nitot) + _F(18.0)) * _F(3.444606) - _F(10.0)  # optimized
    dumi = _int(dum1)
    # set limits (to make sure the calculated index doesn't exceed range of lookup table)
    dum1 = jnp.minimum(dum1, _real(isize))
    dum1 = jnp.maximum(dum1, _F(1.0))
    dumi = jnp.maximum(1, dumi)
    dumi = jnp.minimum(isize - 1, dumi)

    # find index for rime mass fraction
    dum4 = (qirim / qitot) * _F(3.0) + _F(1.0)
    dumii = _int(dum4)
    # set limits
    dum4 = jnp.minimum(dum4, _real(rimsize))
    dum4 = jnp.maximum(dum4, _F(1.0))
    dumii = jnp.maximum(1, dumii)
    dumii = jnp.minimum(rimsize - 1, dumii)

    # find index for bulk rime density
    # (account for uneven spacing in lookup table for density)
    dum5 = jnp.where(
        rhop <= _F(650.0),
        (rhop - _F(50.0)) * _F(0.005) + _F(1.0),
        (rhop - _F(650.0)) * _F(0.004) + _F(4.0),
    )
    dumjj = _int(dum5)
    # set limits
    dum5 = jnp.minimum(dum5, _real(densize))
    dum5 = jnp.maximum(dum5, _F(1.0))
    dumjj = jnp.maximum(1, dumjj)
    dumjj = jnp.minimum(densize - 1, dumjj)

    return dumi, dumjj, dumii, dum1, dum4, dum5


# ======================================================================================!
def find_lookupTable_indices_1b(rcollsize, qr, nr):
    """Finds indices in 3D rain lookup table, for 2-moment and 3-moment ice

    Returns:
        (dumj, dum3)
    """
    # find index for scaled mean rain size
    # if no rain, then just choose dumj = 1 and do not calculate rain-ice collection processes
    l_rain = (qr >= qsmall) & (nr > _F(0.0))
    # calculate scaled mean size for consistency with ice lookup table
    dumlr = _powf(qr / (pi * rhow * jnp.where(l_rain, nr, _F(1.0))), thrd)
    dum3 = (_log10f(_F(1.0) * dumlr) + _F(5.0)) * _F(10.70415)
    dumj = _int(dum3)
    # set limits
    dum3 = jnp.minimum(dum3, real_rcollsize)
    dum3 = jnp.maximum(dum3, _F(1.0))
    dumj = jnp.maximum(1, dumj)
    dumj = jnp.minimum(rcollsize - 1, dumj)

    dumj = jnp.where(l_rain, dumj, 1)
    dum3 = jnp.where(l_rain, dum3, _F(1.0))

    return dumj, dum3


# ======================================================================================!
def find_lookupTable_indices_1c(zsize, qitot, zitot):
    """Finds indices for G index in 3-moment ice lookup table

    Returns:
        (dumzz, dum6)
    """
    # find index for normalized Z (Z/Q)
    l_ice = qitot >= qsmall
    # we are inverting this equation from the lookup table to solve for i:
    # use new formula for beta >= 9 lookup table
    # zitot/qitot=2.1^(i)*1.e-23
    #    dum6  = (alog10(zitot/qitot)+23.)/alog10(2.1)
    dum6 = (_log10f(zitot / jnp.where(l_ice, qitot, _F(1.0))) + _F(23.0)) * _F(3.10347652)  # optimization
    dumzz = _int(dum6)
    dum6 = jnp.minimum(dum6, _real(zsize))
    dum6 = jnp.maximum(dum6, _F(1.0))
    dumzz = jnp.maximum(1, dumzz)
    dumzz = jnp.minimum(zsize - 1, dumzz)

    dumzz = jnp.where(l_ice, dumzz, 1)
    dum6 = jnp.where(l_ice, dum6, _F(1.0))

    return dumzz, dum6


# ======================================================================================!
def find_lookupTable_indices_2(iisize, rimsize, densize, qitot_1, qitot_2, nitot_1, nitot_2,
                               qirim_1, qirim_2, birim_1, birim_2):
    """Finds indices in ice-ice interaction lookup table (2)

    Returns:
        (dumi, dumii, dumjj, dumic, dumiic, dumjjc, dum1, dum4, dum5, dum1c, dum4c, dum5c)
    """
    # find index in lookup table for collector category

    # find index for qi (total ice mass mixing ratio)
    # replace with new inversion for new lookup table 2 w/ reduced dimensionality
    # dum1 = (alog10(qitot_1/nitot_1)+18.)/(0.2*alog10(261.7))-5. !orig
    dum1 = (_log10f(qitot_1 / nitot_1) + _F(18.0)) * (_F(2.06799)) - _F(5.0)  # optimization
    dumi = _int(dum1)
    dum1 = jnp.minimum(dum1, _real(iisize))
    dum1 = jnp.maximum(dum1, _F(1.0))
    dumi = jnp.maximum(1, dumi)
    dumi = jnp.minimum(iisize - 1, dumi)

    # note that the code below for finding rime mass fraction and density index is
    # redundant with code for main ice lookup table and can probably be omitted
    # for efficiency; for now it is left in

    # find index for rime mass fraction
    dum4 = qirim_1 / qitot_1 * _F(3.0) + _F(1.0)
    dumii = _int(dum4)
    dum4 = jnp.minimum(dum4, _real(rimsize))
    dum4 = jnp.maximum(dum4, _F(1.0))
    dumii = jnp.maximum(1, dumii)
    dumii = jnp.minimum(rimsize - 1, dumii)

    # find index for bulk rime density
    # (account for uneven spacing in lookup table for density)
    # bulk rime density
    l_rime = birim_1 >= bsmall
    drhop = jnp.where(l_rime, qirim_1 / jnp.where(l_rime, birim_1, _F(1.0)), _F(0.0))

    dum5 = jnp.where(
        drhop <= _F(650.0),
        (drhop - _F(50.0)) * _F(0.005) + _F(1.0),
        (drhop - _F(650.0)) * _F(0.004) + _F(4.0),
    )
    dumjj = _int(dum5)
    dum5 = jnp.minimum(dum5, _real(densize))
    dum5 = jnp.maximum(dum5, _F(1.0))
    dumjj = jnp.maximum(1, dumjj)
    dumjj = jnp.minimum(densize - 1, dumjj)

    # find index in lookup table for collectee category, here 'q' is a scaled q/N
    # find index for qi (total ice mass mixing ratio)
    # dum1c = (alog10(qitot_2/nitot_2)+18.)/(0.2*alog10(261.7))-5. !orig
    dum1c = (_log10f(qitot_2 / nitot_2) + _F(18.0)) / (_F(0.483561)) - _F(5.0)  # for computational efficiency
    dumic = _int(dum1c)
    dum1c = jnp.minimum(dum1c, _real(iisize))
    dum1c = jnp.maximum(dum1c, _F(1.0))
    dumic = jnp.maximum(1, dumic)
    dumic = jnp.minimum(iisize - 1, dumic)

    # find index for rime mass fraction
    dum4c = qirim_2 / qitot_2 * _F(3.0) + _F(1.0)
    dumiic = _int(dum4c)
    dum4c = jnp.minimum(dum4c, _real(rimsize))
    dum4c = jnp.maximum(dum4c, _F(1.0))
    dumiic = jnp.maximum(1, dumiic)
    dumiic = jnp.minimum(rimsize - 1, dumiic)
    # calculate predicted bulk rime density
    l_rime = birim_2 >= _F(1.0e-15)  # *** NOTE:  change to 'bsmall'
    drhop = jnp.where(l_rime, qirim_2 / jnp.where(l_rime, birim_2, _F(1.0)), _F(0.0))

    # find index for bulk rime density
    # (account for uneven spacing in lookup table for density)
    dum5c = jnp.where(
        drhop <= _F(650.0),
        (drhop - _F(50.0)) * _F(0.005) + _F(1.0),
        (drhop - _F(650.0)) * _F(0.004) + _F(4.0),
    )
    dumjjc = _int(dum5c)
    dum5c = jnp.minimum(dum5c, _real(densize))
    dum5c = jnp.maximum(dum5c, _F(1.0))
    dumjjc = jnp.maximum(1, dumjjc)
    dumjjc = jnp.minimum(densize - 1, dumjjc)

    return dumi, dumii, dumjj, dumic, dumiic, dumjjc, dum1, dum4, dum5, dum1c, dum4c, dum5c


# ======================================================================================!
def find_lookupTable_indices_3(mu_r, lamr):
    """Finds indices in rain lookup table (3)

    Returns:
        (dumii, dumjj, dum1, rdumii, rdumjj, inv_dum3)
    """
    # find location in scaled mean size space
    dum1 = (mu_r + _F(1.0)) / lamr
    l_small = dum1 <= _F(195.0e-6)
    inv_dum3 = jnp.where(l_small, _F(0.1), thrd * _F(0.1))  # i.e. 1/30 for the larger sizes
    rdumii = jnp.where(
        l_small,
        jnp.minimum(jnp.maximum((dum1 * _F(1.0e6) + _F(5.0)) * inv_dum3, _F(1.0)), _F(20.0)),
        jnp.minimum(
            jnp.maximum((dum1 * _F(1.0e6) - _F(195.0)) * inv_dum3 + _F(20.0), _F(20.0)),
            _F(300.0),
        ),
    )
    dumii = _int(rdumii)
    dumii = jnp.where(
        l_small,
        jnp.minimum(jnp.maximum(dumii, 1), 20),
        jnp.minimum(jnp.maximum(dumii, 20), 299),
    )

    # find location in mu_r space
    rdumjj = mu_r + _F(1.0)
    rdumjj = jnp.maximum(rdumjj, _F(1.0))
    rdumjj = jnp.minimum(rdumjj, _F(10.0))
    dumjj = _int(rdumjj)
    dumjj = jnp.maximum(dumjj, 1)
    dumjj = jnp.minimum(dumjj, 9)

    return dumii, dumjj, dum1, rdumii, rdumjj, inv_dum3


# ===========================================================================================
def so16_kcc_fac(qc, nc, nu_m, diss):
    """cm4_project: ratio kcc/kcc_0 by which turbulence multiplies the SB2001 autoconversion
    coefficient, Seifert and Onishi (2016) Eqs. 13-16:

      kcc/kcc_0 = 1 + eps*Re_lambda**p*[alpha_cc(nu)*exp(-((rc-r_cc(nu))/sig_cc(nu))**2)
                                        + beta_cc]

    with eps in cm2 s-3, rc the radius of the mean droplet mass (um), nu the mass-space shape
    parameter, and Re_lambda from the cumulus closure (u' = 2.02 (eps/0.04 m2 s-3)**(1/3),
    Re_lambda = sqrt(15) u'**2/u_k**2, as in CM1-SDM; ~1.67x the SO16 LES closure
    Re_lambda = 1e4*(eps/1e-2 m2 s-3)**(1/6), which is kept commented out in the code).
    Re_lambda**p is not normalized, as written in the paper. Limits as in the box model
    (box-model-sdm, mp_2cat.f90): nu clipped to the fit range [0,4] for the fit only, rc not
    clipped, and f >= 1. eps is capped at so16_epsmax = 1000 cm2 s-3 (upper limit of the SO16
    fits), also in Re_lambda. qc and nc are grid-mean values; qc/nc is the same in-cloud.

    The source's early returns (f = 1 where qc <= qsmall, nc <= nsmall or
    diss <= 0) become a mask; safe operands keep the masked levels finite.

    Arguments:
        qc: cloud mass mixing ratio [kg kg-1]
        nc: cloud number mixing ratio [kg-1]
        nu_m: mass-space shape parameter (from get_cloud_dsd2)
        diss: dissipation rate [m2 s-3]

    Returns:
        f: kcc/kcc_0 [-]
    """
    nu_air = _F(1.41e-5)  # kinematic viscosity of air (m2 s-1), as in CM1-SDM

    l_turb = (qc > qsmall) & (nc > nsmall) & (diss > _F(0.0))
    qc = jnp.where(l_turb, qc, _F(1.0))
    nc = jnp.where(l_turb, nc, _F(1.0))
    diss = jnp.where(l_turb, diss, _F(1.0))

    kk = iso16_kern - 1
    eps = jnp.minimum(diss, so16_epsmax)  # cap at the upper limit of the SO16 fits
    # Re_lambda closure for cumulus (default), as in the CM1-SDM Ayala-Wang kernel
    # (sdm_coalescence, commented-out option there): u' = 2.02 m s-1 (eps/0.04 m2 s-3)**(1/3),
    # Re_lambda = sqrt(15) u'**2/u_k**2, u_k = (nu_air*eps)**(1/4) the Kolmogorov velocity.
    # Same eps**(1/6) dependence as the SO16 LES closure below, but ~1.67x larger.
    u_rms = _F(2.02) * _powf(eps / _F(0.04), thrd)
    u_kol = _powf(nu_air * eps, _F(0.25))
    re_lambda = jnp.sqrt(_F(15.0)) * _sqr(u_rms) / _sqr(u_kol)
    # Previous closure, as in the SO16 LES (Wyszogrodzki et al. 2013):
    # re_lambda = 1.e+4*(eps*1.e+2)**sxth
    nu = jnp.minimum(jnp.maximum(nu_m, _F(0.0)), _F(4.0))
    rc_um = _powf(qc / nc / (piov3 * _F(4.0) * rhow), thrd) * _F(1.0e6)
    eps_cgs = eps * _F(1.0e4)  # m2 s-3 -> cm2 s-3

    alp = (so16_a1[kk] + so16_a2[kk] * nu) / (_F(1.0) + so16_a3[kk] * nu)
    rcc = (so16_b1[kk] + so16_b2[kk] * nu) / (_F(1.0) + so16_b3[kk] * nu)
    sig = (so16_c1[kk] + so16_c2[kk] * nu) / (_F(1.0) + so16_c3[kk] * nu)

    z = (rc_um - rcc) / sig
    f = _F(1.0) + eps_cgs * _powf(re_lambda, so16_p[kk]) * (alp * _expf(-z * z) + so16_bcc[kk])
    f = jnp.maximum(f, _F(1.0))

    f = jnp.where(l_turb, f, _F(1.0))
    return f


# ==========================================================================================!
def so16_eta(qr, nr, diss):
    """cm4_project: turbulence enhancement of accretion and rain self-collection, Seifert and
    Onishi (2016) Eqs. 19-20 (eta_ac = eta_sc):
      Ayala-Wang:  eta = 1 + 0.05*eps**(1/4)
      Onishi:      eta = 1 + 0.8e-3*eps*min(x*/xr,1)**(2/3)
    with eps in cm2 s-3 and xr = qr/nr the mean raindrop mass. The cap min(x*/xr,1) is not in
    the paper; it follows the box model (box-model-sdm, mp_2cat.f90) and is equivalent to
    limiting the mean raindrop mass to xr >= x* as in Seifert and Beheng (2006).
    eps is capped at so16_epsmax (1000 cm2 s-3), the upper limit of the SO16 fits.

    The source's early returns (eta = 1 where diss <= 0, and for the Onishi
    kernel where qr <= qsmall or nr <= nsmall) become a mask; safe operands
    keep the masked levels finite.

    Arguments:
        qr: rain mass mixing ratio [kg kg-1]
        nr: rain number mixing ratio [kg-1]
        diss: dissipation rate [m2 s-3]

    Returns:
        eta: enhancement factor [-]
    """
    l_turb = diss > _F(0.0)
    if iso16_kern != 1:
        l_turb = l_turb & (qr > qsmall) & (nr > nsmall)
    qr = jnp.where(l_turb, qr, _F(1.0))
    nr = jnp.where(l_turb, nr, _F(1.0))
    diss = jnp.where(l_turb, diss, _F(1.0))

    eps_cgs = jnp.minimum(diss, so16_epsmax) * _F(1.0e4)  # capped, m2 s-3 -> cm2 s-3

    if iso16_kern == 1:
        eta = _F(1.0) + so16_cr_aw * _powf(eps_cgs, _F(0.25))
    else:
        eta = (
            _F(1.0) + so16_cr_on * eps_cgs
            * _powf(jnp.minimum(so16_xstar * nr / qr, _F(1.0)), _F(2.0) / _F(3.0))
        )

    eta = jnp.where(l_turb, eta, _F(1.0))
    return eta


# ===========================================================================================
def get_cloud_dsd2(qc_grd, nc_grd, rho, iSCF):
    """Computes and returns the cloud droplet size distribution parameters and
    applies the lambda limiters, which can modify the grid-mean droplet number.

    nu is set only for iparam = 1; otherwise it is returned as zero (the source
    leaves it undefined). lammin and lammax are returned; the source declares
    them as arguments but uses them only within the routine.

    Returns:
        (nc_grd, mu_c, nu, lamc, lammin, lammax, cdist, cdist1)
    """
    qc = qc_grd * iSCF  # in-cloud value

    l_cloud = qc >= qsmall

    nc = nc_grd * iSCF  # in-cloud value

    # set minimum nc to prevent floating point error
    nc = jnp.maximum(nc, nsmall)
    mu_c = _F(0.0005714) * (nc * _F(1.0e-6) * rho) + _F(0.2714)
    mu_c = _F(1.0) / (mu_c * mu_c) - _F(1.0)
    mu_c = jnp.maximum(mu_c, _F(2.0))
    mu_c = jnp.minimum(mu_c, _F(15.0))

    # interpolate for mass distribution spectral shape parameter (for SB warm processes)
    if iparam == 1:
        dumi = _int(mu_c)
        dnu_tab = jnp.asarray(dnu)
        nu = dnu_tab[dumi - 1] + (dnu_tab[dumi] - dnu_tab[dumi - 1]) * (mu_c - _real(dumi))
    else:
        nu = jnp.zeros_like(mu_c)

    # calculate lamc
    qc_safe = jnp.where(l_cloud, qc, _F(1.0))
    lamc = _powf(cons1 * nc * (mu_c + _F(3.0)) * (mu_c + _F(2.0)) * (mu_c + _F(1.0)) / qc_safe,
                 thrd)

    # apply lambda limiters
    lammin = (mu_c + _F(1.0)) * _F(2.5e4)  # min: 40 micron mean diameter
    lammax = (mu_c + _F(1.0)) * _F(1.0e6)  # max:  1 micron mean diameter

    l_limit = (lamc < lammin) | (lamc > lammax)
    lamc = jnp.where(lamc < lammin, lammin, jnp.where(lamc > lammax, lammax, lamc))
    nc = jnp.where(
        l_limit,
        _F(6.0) * _cube(lamc) * qc
        / (pi * rhow * (mu_c + _F(3.0)) * (mu_c + _F(2.0)) * (mu_c + _F(1.0))),
        nc,
    )

    cdist = nc * (mu_c + _F(1.0)) / lamc
    cdist1 = nc / _gammaf(mu_c + _F(1.0))
    nc_new = nc / iSCF  # compute modified grid-mean value

    nc_grd = jnp.where(l_cloud, nc_new, nc_grd)
    mu_c = jnp.where(l_cloud, mu_c, _F(0.0))
    lamc = jnp.where(l_cloud, lamc, _F(0.0))
    cdist = jnp.where(l_cloud, cdist, _F(0.0))
    cdist1 = jnp.where(l_cloud, cdist1, _F(0.0))
    nu = jnp.where(l_cloud, nu, _F(0.0))

    return nc_grd, mu_c, nu, lamc, lammin, lammax, cdist, cdist1


# ===========================================================================================
def get_rain_dsd2(qr_grd, nr_grd, mu_r, iSPF):
    """Computes and returns rain size distribution parameters

    mu_r is an input as well: the source leaves it unchanged without rain.

    Returns:
        (nr_grd, mu_r, lamr, cdistr, logn0r)
    """
    qr = qr_grd * iSPF  # in-cloud value

    l_rain = qr >= qsmall

    nr = nr_grd * iSPF  # in-cloud value

    # use lookup table to get mu
    # mu-lambda relationship is from Cao et al. (2008), eq. (7)

    # find spot in lookup table
    # (scaled N/q for lookup table parameter space_
    nr = jnp.maximum(nr, nsmall)
    qr_safe = jnp.where(l_rain, qr, _F(1.0))

    # apply constant mu_r:
    mu_r_rain = jnp.full_like(qr, mu_r_constant)

    lamr = _powf(
        cons1 * nr * (mu_r_rain + _F(3.0)) * (mu_r_rain + _F(2.0)) * (mu_r_rain + _F(1.0)) / qr_safe,
        thrd,
    )  # recalculate slope based on mu_r

    # apply lambda limiters for rain
    lammax = (mu_r_rain + _F(1.0)) * _F(1.0e5)
    lammin = (mu_r_rain + _F(1.0)) * inv_Drmax
    l_limit = (lamr < lammin) | (lamr > lammax)
    lamr = jnp.where(lamr < lammin, lammin, jnp.where(lamr > lammax, lammax, lamr))
    nr = jnp.where(
        l_limit,
        _expf(
            _F(3.0) * _logf(lamr) + _logf(qr_safe) + _logf(_gammaf(mu_r_rain + _F(1.0)))
            - _logf(_gammaf(mu_r_rain + _F(4.0)))
        ) / cons1,
        nr,
    )

    logn0r = (
        _log10f(nr) + (mu_r_rain + _F(1.0)) * _log10f(lamr)
        - _log10f(_gammaf(mu_r_rain + _F(1.0)))
    )  # note: logn0r is calculated as log10(n0r)
    cdistr = nr / _gammaf(mu_r_rain + _F(1.0))
    nr_new = nr / iSPF  # compute modified grid-mean value (passed back)

    nr_grd = jnp.where(l_rain, nr_new, nr_grd)
    mu_r = jnp.where(l_rain, mu_r_rain, mu_r)
    lamr = jnp.where(l_rain, lamr, _F(0.0))
    cdistr = jnp.where(l_rain, cdistr, _F(0.0))
    logn0r = jnp.where(l_rain, logn0r, _F(0.0))

    return nr_grd, mu_r, lamr, cdistr, logn0r


# ===========================================================================================
def calc_bulkRhoRime(qi_tot, qi_rim, bi_rim):
    """Calculates and returns the bulk rime density from the prognostic ice variables
    and adjusts qirim and birim appropriately.

    Returns:
        (qi_rim, bi_rim, rho_rime)
    """
    l_rime = bi_rim >= _F(1.0e-15)
    rho_rime = qi_rim / jnp.where(l_rime, bi_rim, _F(1.0))
    # impose limits on rho_rime;  adjust bi_rim if needed
    l_min = l_rime & (rho_rime < rho_rimeMin)
    l_max = l_rime & ~l_min & (rho_rime > rho_rimeMax)
    rho_rime = jnp.where(l_min, rho_rimeMin, jnp.where(l_max, rho_rimeMax, rho_rime))
    bi_rim = jnp.where(l_min | l_max, qi_rim / rho_rime, bi_rim)
    qi_rim = jnp.where(l_rime, qi_rim, _F(0.0))
    bi_rim = jnp.where(l_rime, bi_rim, _F(0.0))
    rho_rime = jnp.where(l_rime, rho_rime, _F(0.0))

    # set upper constraint qi_rim <= qi_tot
    l_upper = (qi_rim > qi_tot) & (rho_rime > _F(0.0))
    qi_rim = jnp.where(l_upper, qi_tot, qi_rim)
    bi_rim = jnp.where(l_upper, qi_rim / jnp.where(l_upper, rho_rime, _F(1.0)), bi_rim)

    # impose consistency
    l_small = qi_rim < qsmall
    qi_rim = jnp.where(l_small, _F(0.0), qi_rim)
    bi_rim = jnp.where(l_small, _F(0.0), bi_rim)

    return qi_rim, bi_rim, rho_rime


# ===========================================================================================
def impose_max_total_Ni(nitot_local, max_total_Ni, inv_rho_local):
    """Impose maximum total ice number concentration (total of all ice categories).
    If the sum of all nitot(:) exceeds maximum allowable, each category to preserve
    ratio of number between categories.

    nitot_local has a leading category axis.

    Returns:
        nitot_local
    """
    total = nitot_local[0]  # sum over categories, in order
    for iice in range(1, nitot_local.shape[0]):
        total = total + nitot_local[iice]
    l_ice = total >= _F(1.0e-20)
    dum = max_total_Ni * inv_rho_local / jnp.where(l_ice, total, _F(1.0))
    nitot_local = jnp.where(
        l_ice[None, ...], nitot_local * jnp.minimum(dum, _F(1.0))[None, ...], nitot_local
    )

    return nitot_local


# ===========================================================================================
def qv_sat(t_atm, p_atm, i_wrt):
    """Calls polysvp1 to obtain the saturation vapor pressure, and then computes
    and returns the saturation mixing ratio, with respect to either liquid or ice,
    depending on value of 'i_wrt'

    Returns:
        qv_sat
    """
    e_pres = polysvp1(t_atm, i_wrt)
    qv_sat = ep_2 * e_pres / jnp.maximum(_F(1.0e-3), (p_atm - e_pres))

    return qv_sat


# ===========================================================================================
def check_values(Qv, T, Qc, Nc, Qr, Nr, Qitot, Qirim, Nitot, Birim, i, timestepcount,
                 force_abort_in, source_ind, Zitot=None, l_active=True):
    """Checks current values of prognotic variables for reasonable values and
    stops and prints values if they are out of specified allowable ranges.

    'check_consistency' means include trap for inconsistency in moments;
    otherwise, only trap for Q, T, and negative Qx, etc.  This option is here
    to allow for Q<qsmall.and.N>nsmall or Q>qsmall.and.N<small which can be produced
    at the leading edges due to sedimentation and whose values are accpetable
    since lambda limiters are later imposed after SEDI (so one does not necessarily
    want to trap for inconsistency after sedimentation has been called).

    The value 'source_ind' indicates the approximate location in 'p3_main'
    from where 'check_values' was called before it resulted in a trap.

    JAX adaptation: one column, with Qitot etc. as lists over the categories.
    The warnings are printed through jax.debug.callback. l_active is false
    where the source does not reach the call (a column that skipped that part
    of p3_main). An abort (force_abort_in) is not supported; p3_main never
    requests one, because debug_ABORT is .false.

    Arguments:
        Qv, T, Qc, Nc, Qr, Nr: column values
        Qitot, Qirim, Nitot, Birim: ice values of each category
        i: column index
        timestepcount: time step counter
        force_abort_in: .TRUE. = forces abort if value violation is detected
        source_ind: location in p3_main
        Zitot: ice reflectivity of each category (3-moment ice)
        l_active: whether the source reaches this call
    """
    if force_abort_in:
        raise NotImplementedError("check_values: an abort (force_abort_in) is not supported")

    T_low = _F(173.0)
    T_high = _F(323.0)
    Q_high = _F(60.0e-3)
    N_high = _F(1.0e20)
    B_high = Q_high * _F(5.0e-3)

    nCat = len(Qitot)

    # check unrealistic values T and Qv
    bad_T = ~((T > T_low) & (T < T_high))
    bad_Qv = ~((Qv >= _F(0.0)) & (Qv < Q_high))
    # check for NANs:
    bad_A = ((T != T) | (Qv != Qv) | (Qc != Qc) | (Nc != Nc) | (Qr != Qr) | (Nr != Nr))
    bad_B = [((Qitot[iice] != Qitot[iice]) | (Qirim[iice] != Qirim[iice])
              | (Nitot[iice] != Nitot[iice]) | (Birim[iice] != Birim[iice]))
             for iice in range(nCat)]
    l_trap = source_ind not in (100, 200, 300)  # skip trap for this source_ind

    def unrealistic(Q, N):
        # check unrealistic values Qx,Nx (ignore for all zeroes)
        return (~((Q == _F(0.0)) & (N == _F(0.0)))
                & (((Q > _F(0.0)) & (N <= _F(0.0))) | ((Q <= _F(0.0)) & (N > _F(0.0)))
                   | (Q < _F(0.0)) | (Q > Q_high) | (N < _F(0.0)) | (N > N_high))
                & l_trap)

    bad_Cc = unrealistic(Qc, Nc)
    bad_Cr = unrealistic(Qr, Nr)
    bad_D = []
    bad_E = []
    for iice in range(nCat):
        q, qr_, n, b = Qitot[iice], Qirim[iice], Nitot[iice], Birim[iice]
        bad_D.append(
            ~((q == _F(0.0)) & (qr_ == _F(0.0)) & (n == _F(0.0)) & (b == _F(0.0)))
            & (((q > _F(0.0)) & (n <= _F(0.0))) | ((q <= _F(0.0)) & (n > _F(0.0)))
               | (q < _F(0.0)) | (q > Q_high) | (qr_ < _F(0.0)) | (qr_ > Q_high)
               | (n < _F(0.0)) | (n > N_high) | (b < _F(0.0)) | (b > B_high))
            & l_trap)
        if Zitot is not None and source_ind != 100 and source_ind != 200:
            z = Zitot[iice]
            bad_E.append(~((q == _F(0.0)) & (n == _F(0.0)) & (z == _F(0.0)))
                         & ~((q > _F(0.0)) & (n > _F(0.0)) & (z > _F(0.0))))
        else:
            bad_E.append(jnp.zeros_like(q, bool))

    def report(i, l_active, bad_T, bad_Qv, bad_A, bad_B, bad_Cc, bad_Cr, bad_D, bad_E, T, Qv,
               Qc, Nc, Qr, Nr, Qitot, Qirim, Nitot, Birim, Zitot):
        if not l_active:
            return
        step = timestepcount
        for k in range(len(T)):
            if bad_T[k]:
                print(f"** WARNING IN P3_MAIN -- src,i,k,step,T: {source_ind:5d}{i:5d}{k + 1:5d}"
                      f"{step:5d}{T[k]:15.6e}")
            if bad_Qv[k]:
                print(f"** WARNING IN P3_MAIN -- src,i,k,step,Qv: {source_ind:5d}{i:5d}{k + 1:5d}"
                      f"{step:5d}{Qv[k]:15.6e}")
            if bad_A[k]:
                print(f"*A WARNING IN P3_MAIN -- src,i,k,step,T,Qv,Qc,Nc,Qr,Nr: {source_ind:5d}"
                      f"{i:5d}{k + 1:5d}{step:5d}" + "".join(
                          f"{v[k]:15.6e}" for v in (T, Qv, Qc, Nc, Qr, Nr)))
            for iice in range(len(Qitot)):
                if bad_B[iice][k]:
                    print("*B WARNING IN P3_MAIN -- src,i,k,step,iice,Qitot,Qirim,Nitot,Birim: "
                          f"{source_ind:5d}{i:5d}{k + 1:5d}{step:5d}{iice + 1:5d}" + "".join(
                              f"{v[iice][k]:15.6e}" for v in (Qitot, Qirim, Nitot, Birim)))
            if bad_Cc[k]:
                print(f"*C WARNING IN P3_MAIN -- src,i,k,stepQc,Nc: {source_ind:5d}{i:5d}"
                      f"{k + 1:5d}{step:5d}{Qc[k]:15.6e}{Nc[k]:15.6e}")
            if bad_Cr[k]:
                print(f"*C WARNING IN P3_MAIN -- src,i,k,stepQr,Nr: {source_ind:5d}{i:5d}"
                      f"{k + 1:5d}{step:5d}{Qr[k]:15.6e}{Nr[k]:15.6e}")
            for iice in range(len(Qitot)):
                if bad_D[iice][k]:
                    print("*D WARNING IN P3_MAIN -- src,i,k,step,iice,Qitot,Qirim,Nitot,Birim: "
                          f"{source_ind:5d}{i:5d}{k + 1:5d}{step:5d}{iice + 1:5d}" + "".join(
                              f"{v[iice][k]:15.6e}" for v in (Qitot, Qirim, Nitot, Birim)))
                    print("**: ", Qitot[iice][k] > Q_high, Qirim[iice][k] > Q_high,
                          Nitot[iice][k] > N_high, Birim[iice][k] > B_high, Q_high, N_high,
                          B_high)
                if bad_E[iice][k]:
                    print("*E WARNING IN P3_MAIN -- src,i,k,step,iice,Qitot,Nitot,Zitot: "
                          f"{source_ind:5d}{i:5d}{k + 1:5d}{step:5d}{iice + 1:5d}" + "".join(
                              f"{v[iice][k]:15.6e}" for v in (Qitot, Nitot, Zitot)))

    zitot_report = Zitot if Zitot is not None else [jnp.zeros_like(q) for q in Qitot]
    jax.debug.callback(report, i, l_active, bad_T, bad_Qv, bad_A, bad_B, bad_Cc, bad_Cr, bad_D,
                       bad_E, T, Qv, Qc, Nc, Qr, Nr, Qitot, Qirim, Nitot, Birim, zitot_report)


# ==========================================================================================!
def compute_mu_3moment(mom0, mom3, mom6, mu_max):
    """Computes mu as a function of moments 0, 3, and 6 of the size distribution
    represented by N(D) = No*D^mu*e(-lambda*D).

    Note:  moment 3 is not equal to the mass mixing ratio (due to variable density)

    G(mu)= mom0*mom6/mom3^2 = [(6+mu)(5+mu)(4+mu)]/[(3+mu)(2+mu)(1+mu)]

    JAX adaptation: where mom3 is not above eps_m3 the source stops ('Input
    parameters out of bounds'); the result there is NaN, and p3_main returns
    an error status if it uses such a value.

    Arguments:
        mom0: 0th moment
        mom3: 3th moment  (note, not normalized)
        mom6: 6th moment  (note, not normalized)
        mu_max: maximum allowable value of mu

    Returns:
        compute_mu_3moment
    """
    eps_m3 = _F(1.0e-20)

    l_ok = mom3 > eps_m3
    G = (mom0 * mom6) / _sqr(jnp.where(l_ok, mom3, _F(1.0)))

    # Piecewise-polynomial approximation of G(mu) to solve for mu:
    g2 = _sqr(G)
    mu = jnp.where(
        G >= _F(20.0), _F(0.0),
        jnp.where(G >= _F(13.31), _F(3.3638e-3) * g2 - _F(1.7152e-1) * G + _F(2.0857e0),
        jnp.where(G >= _F(7.123), _F(1.5900e-2) * g2 - _F(4.8202e-1) * G + _F(4.0108e0),
        jnp.where(G >= _F(4.200), _F(1.0730e-1) * g2 - _F(1.7481e0) * G + _F(8.4246e0),
        jnp.where(G >= _F(2.946), _F(5.9070e-1) * g2 - _F(5.7918e0) * G + _F(1.6919e1),
        jnp.where(G >= _F(1.793), _F(4.3966e0) * g2 - _F(2.6659e1) * G + _F(4.5477e1),
        jnp.where(G >= _F(1.405), _F(4.7552e1) * g2 - _F(1.7958e2) * G + _F(1.8126e2),
        jnp.where(G >= _F(1.230), _F(3.0889e2) * g2 - _F(9.0854e2) * G + _F(6.8995e2),
                  mu_max))))))))
    compute_mu_3moment = jnp.where(l_ok, mu, jnp.nan)

    return compute_mu_3moment


# ======================================================================================!
def G_of_mu(mu):
    """G(mu) = [(6+mu)(5+mu)(4+mu)]/[(3+mu)(2+mu)(1+mu)]

    Returns:
        G_of_mu
    """
    G_of_mu = ((_F(6.0) + mu) * (_F(5.0) + mu) * (_F(4.0) + mu)) / (
        (_F(3.0) + mu) * (_F(2.0) + mu) * (_F(1.0) + mu))

    return G_of_mu


# ======================================================================================!
def maxHailSize(rho, qit, qim, nit, rhofaci, lam, mu):
    """Computes the maximum hail size, by estimating the maximum size that is
    physically observable (and not just a numerical artifact of the compete
    gamma size distribution).

    Follows method described in Milbrandt and Yau (2006a)

    TO DO:
    - pass density (not just rime density) and add to is_hail criteria
    - clean up method selection (e.g. argument parameter to specify method)

                                    *** NOTE ***

      The current coding for this function is problematic.
      In GEM, overflows (apparently) result in crashes.  In WRF, no crashes but erroneous
      zero values in spots (possibly resulting from over/underflows)
     --> Code is kep here for now; however this fields is better computed in
         post-processing.  Eventaully this function will be removed.

    JAX adaptation: the integration from the largest diameter downward, which
    stops at the first diameter beyond the threshold, is a lax.scan over all
    bins that keeps the first such diameter.

    Arguments:
        rho: air density   [kg m-3]
        qit: prognostic ice total mass mixing ratios
        qim: prognostic ice rime  mass mixing ratios
        nit: total num and total number mixing ratio
        rhofaci: air density correction factor for ice fall speed
        lam, mu: PSD slope and shape parameters

    Returns:
        maxHailSize
    """
    dD = _F(1.0e-3)  # diameter bin width [m]
    Dmax_psd = _F(200.0e-3)  # maximum diameter in PSD to compute integral  [m]
    FrThrs = _F(0.75)  # theshold rime fraction to be considered graupel/hail
    Rcrit = _F(1.0e-3) / _F(6.0)  # threshold physically observable number flux          [# m-2 s-1]
    ch = _F(206.89)  # coefficient in V-D fall speed relation for hail (from MY2006a)
    dh = _F(0.6384)  # exponent in V-D fall speed relation for hail (from MY2006a)

    Frim = qim / jnp.maximum(qit, _F(1.0e-14))
    N_tot = rho * nit

    # considered_hail: if (Frim>FrThrs) then
    nd = int(np.float32(200.0e-3) / np.float32(1.0e-3))
    n0 = N_tot * _powf(lam, mu + _F(1.0)) / _gammaf(mu + _F(1.0))

    # -- method 2, based on Rh*crit only:
    def bin_step(carry, ii):
        R_tail, Dhmax_2, l_found = carry
        Di = _real(ii) * dD
        V_h = rhofaci * (ch * _powf(Di, dh))
        R_tail_new = R_tail + V_h * n0 * _powf(Di, mu) * _expf(-lam * Di) * dD
        R_tail = jnp.where(l_found, R_tail, R_tail_new)
        l_exit = ~l_found & (R_tail > Rcrit)
        Dhmax_2 = jnp.where(l_exit, Di, Dhmax_2)
        return (R_tail, Dhmax_2, l_found | l_exit), None

    (R_tail, Dhmax_2, l_found), _ = lax.scan(
        bin_step, (jnp.zeros_like(rho), jnp.zeros_like(rho), jnp.zeros_like(rho, bool)),
        jnp.arange(nd, 0, -1))
    maxHailSize = jnp.where(Frim > FrThrs, Dhmax_2, _F(0.0))

    return maxHailSize
