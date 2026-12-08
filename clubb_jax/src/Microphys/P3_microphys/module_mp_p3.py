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

Scope of this port: the configuration CLUBB uses (p3_microphys_module.F90),
which is one free ice category with two-moment ice (nCat = 1,
trplMomI = .false.), model = 'WRF' level ordering (k = 1 at the bottom), no
subgrid cloud and precipitation fractions (scpf_on = .false.), no
Seifert-Onishi (2016) turbulence enhancement (log_turbcoal = .false.),
debug_on = .false., typeDiags_ON = .false., predicted cloud droplet number in
P3 (log_predictNc = .true.) and none of p3_main's optional arguments. p3_init
and p3_main stop with an error for other settings. The WRF/GEM wrappers, the
three-moment and multi-category lookup tables and their routines
(access_lookup_table_3mom/_coll_3mom/_colli, find_lookupTable_indices_1c/_2,
icecat_destination, compute_mu_3moment, G_of_mu, maxHailSize), the SO16
functions, check_values and isnan are outside this port.

JAX representation:
  - p3_init reads the lookup table and computes the constants and the rain
    tables on the host, in float32 as in Fortran, and stores them in module
    variables, as the Fortran module does. They are static configuration:
    traced code reads them and treats them as constants.
  - p3_main keeps the source argument order without the output-only
    arguments; outputs and inout arguments are returned in a mapping under
    their Fortran names. Arrays carry a leading column axis (its:ite); ice
    arrays also a trailing category axis of length nCat = 1. The column loop
    i_loop_main is a vmap over a one-column function, and the level loops of
    that column are array expressions over levels, since every level's
    processes depend only on that level. Sedimentation sub-stepping, the only
    vertical recurrence, uses lax.while_loop.
  - The source's goto statements become masks: goto 555 (dry level without
    hydrometeors) and goto 444 (no hydrometeors, nucleation only) select the
    unchanged level, and goto 333 (no hydrometeors or nucleation in the
    column) selects the column state from before the main process loop.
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
#                  Onishi (2016, ACP 16, 12127), "SO16". Not ported; must be .false.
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
# itab(densize,rimsize,isize,tabsize), itabcoll(densize,rimsize,isize,rcollsize,colltabsize).
itab = None  # ice lookup table values
itabcoll = None  # ice lookup table values for ice-rain collision/collection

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

    Only the two-moment, one-category configuration is ported (trplMomI =
    .false., nCat = 1); the lookup table for ice-ice interactions is not read.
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

    if trplMomI or nCat != 1:
        raise NotImplementedError(
            "JAX P3 supports only two-moment ice with one category (trplMomI = .false., nCat = 1)"
        )

    read_path = lookup_file_dir  # path for lookup tables from official model library
    lookup_file_1 = (
        str(read_path).strip() + "/" + "p3_lookupTable_1.dat-" + version_intended_table_1_2mom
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
    if log_turbcoal:
        raise NotImplementedError(
            "JAX P3 does not include turbulent coalescence (SO16, log_turbcoal)"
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
            # List-directed reads into double precision; the file holds, for each density and
            # rime-fraction index, isize rows of the main table and isize*rcollsize rows of the
            # ice-rain collection table.
            values = np.array(table_file.read().split(), dtype=np.float64)
    if global_status == STATUS_ERROR:
        if err_abort:
            raise SystemExit("Stopping in P3 init")
        stat = end_status
        return stat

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

    Only the branch without subgrid fractions (cldFrac_on = .false.) is ported:
    the grid box is fully cloudy and fully precipitating.

    Returns:
        (SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr)
    """
    if cldFrac_on:
        raise NotImplementedError("JAX P3 does not include the SCPF scheme (scpf_on)")

    SCF = jnp.ones_like(Qv)
    iSCF = jnp.ones_like(Qv)
    SPF = jnp.ones_like(Qv)
    iSPF = jnp.ones_like(Qv)
    SPF_clr = jnp.zeros_like(Qv)
    Qv_cld = Qv
    Qv_clr = jnp.zeros_like(Qv)

    return SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr


# ==================================================================================================!
def p3_main(qc, nc, qr, nr, th_old, th, qv_old, qv, dt, qitot, qirim, nitot, birim, ssat, uzpl,
            pres, dzq, it, its, ite, kts, kte, nCat, n_diag_2d, n_diag_3d, log_predictNc,
            typeDiags_ON, model, clbfact_dep, clbfact_sub, debug_on, scpf_on, scpf_pfrac,
            scpf_resfact):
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
    diag_effi, diag_vmi, diag_di, diag_rhoi, diag_2d, diag_3d and SCF_out.
    The optional arguments of the source are not supported.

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
    """
    if nCat != 1:
        raise NotImplementedError("JAX P3 supports one ice category (nCat = 1)")
    if model.strip() in ("GEM", "KIN1D"):
        raise NotImplementedError("JAX P3 supports the bottom-to-top level order (model = 'WRF')")
    if typeDiags_ON or debug_on:
        raise NotImplementedError("JAX P3 does not include typeDiags_ON or debug_on")
    if not log_predictNc or it <= 1:
        raise NotImplementedError(
            "JAX P3 supports predicted Nc (log_predictNc) after the first step (it > 1)"
        )
    if n_diag_3d < n_p3diag_3d:
        raise NotImplementedError("JAX P3 returns all n_p3diag_3d 3D diagnostics")

    # direction of vertical leveling (model = 'WRF'):
    ktop = kte - kts  # k of top level (zero-based)
    kbot = 0  # k of bottom level
    kdir = 1  # (k: 1=bottom, nk=top)

    # Determine threshold size difference [m] as a function of nCat
    # (used for destination category upon ice initiation)
    deltaD_init = _F(999.0)  # not used if n_iceCat=1 (but should be defined)

    # Note:  Code for prediction of supersaturation is available in current version.
    #        In the future 'log_predictSsat' will be a user-defined namelist key.
    log_predictSsat = False

    def column(qc, nc, qr, nr, th_old, th, qv_old, qv, qitot, qirim, nitot, birim, ssat, pres,
               dzq):
        """One column of i_loop_main; ice fields have one category, without its axis."""
        return _p3_main_column(
            qc, nc, qr, nr, th_old, th, qv_old, qv, _F(dt), qitot, qirim, nitot, birim, ssat,
            pres, dzq, it, kbot, ktop, kdir, n_diag_3d, _F(clbfact_dep), _F(clbfact_sub),
            scpf_on, _F(scpf_pfrac), _F(scpf_resfact), deltaD_init, log_predictSsat,
        )

    out = jax.vmap(column)(
        qc, nc, qr, nr, th_old, th, qv_old, qv,
        qitot[..., 0], qirim[..., 0], nitot[..., 0], birim[..., 0],
        ssat, pres, dzq,
    )
    for name in ("qitot", "qirim", "nitot", "birim", "diag_effi", "diag_vmi", "diag_di",
                 "diag_rhoi"):
        out[name] = out[name][..., None]
    out["diag_2d"] = jnp.zeros((qc.shape[0], n_diag_2d), _F)

    # Save final microphysics values of theta and qv as old values for next time step
    #  note: This is not necessary for GEM, which already has these values available
    #        from the beginning of the model time step (TT_moins and HU_moins) when
    #        s/r 'p3_wrapper_gem' is called (from s/r 'condensation').
    if model.strip() == "WRF":
        out["th_old"] = out["th"]
        out["qv_old"] = out["qv"]
    else:
        out["th_old"] = th_old
        out["qv_old"] = qv_old

    return out


def _p3_main_column(qc, nc, qr, nr, th_old, th, qv_old, qv, dt, qitot, qirim, nitot, birim, ssat,
                    pres, dzq, it, kbot, ktop, kdir, n_diag_3d, clbfact_dep, clbfact_sub, scpf_on,
                    scpf_pfrac, scpf_resfact, deltaD_init, log_predictSsat):
    """Body of p3_main's i_loop_main for one column (vmap body).

    Level loops are array expressions over the column's levels; see the module
    description for the goto masks and the sedimentation loops.
    """
    k = jnp.arange(qc.shape[0])

    inv_dzq = _F(1.0) / dzq  # inverse of thickness of layers
    odt = _F(1.0) / dt  # inverse model time step

    prt_liq = _F(0.0)
    prt_sol = _F(0.0)
    mu_r = jnp.zeros_like(qc)
    ze_ice = jnp.full_like(qc, 1.0e-22)
    ze_rain = jnp.full_like(qc, 1.0e-22)
    diag_effc = jnp.full_like(qc, 10.0e-6)  # default value
    diag_effi = jnp.full_like(qc, 25.0e-6)  # default value
    diag_vmi = jnp.zeros_like(qc)
    diag_di = jnp.zeros_like(qc)
    diag_rhoi = jnp.zeros_like(qc)
    diag_3d = jnp.zeros(qc.shape + (n_diag_3d,), _F)

    tmparr1 = _powf(pres * _F(1.0e-5), rd * inv_cp)
    invexn = _F(1.0) / tmparr1  # inverse Exner function array
    t = th * tmparr1  # compute temperature from theta (value at beginning of microphysics step)
    t_old = th_old * tmparr1  # compute temperature from theta (value at beginning of model time step)
    qv = jnp.maximum(qv, _F(0.0))  # clip water vapor to prevent negative values passed in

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

    # if supersaturation is not predicted or during the first time step, then diagnose from qv and T (qvs)
    ssat = qv_old - qvs
    sup = qv_old / qvs - _F(1.0)
    supi = qv_old / qvi - _F(1.0)

    rhofacr = _powf(rhosur * inv_rho, _F(0.54))
    rhofaci = _powf(rhosui * inv_rho, _F(0.54))
    dum = _F(1.496e-6) * _powf(t, _F(1.5)) / (t + _F(120.0))  # this is mu
    acn = g * rhow / (_F(18.0) * dum)  # 'a' parameter for droplet fallspeed (Stokes' law)

    # The test below is skipped if SCPF is not used since now, if SCF>0 somewhere, then nucleation is possible.
    # If there is the possibility of nucleation or droplet activation (i.e., if RH is relatively high)
    # then calculate microphysical processes even if there is no existing condensate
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
    log_hydrometeorsPresent = jnp.any(~l_clip)

    l_clip = (qr < qsmall) | ((qr < _F(1.0e-8)) & (sup < _F(-0.1)))
    qv = jnp.where(l_clip, qv + qr, qv)
    th = jnp.where(l_clip, th - invexn * qr * xxlv * inv_cp, th)
    qr = jnp.where(l_clip, _F(0.0), qr)
    nr = jnp.where(l_clip, _F(0.0), nr)
    log_hydrometeorsPresent = log_hydrometeorsPresent | jnp.any(~l_clip)

    l_clip = (qitot < qsmall) | ((qitot < _F(1.0e-8)) & (supi < _F(-0.1)))
    qv = jnp.where(l_clip, qv + qitot, qv)
    th = jnp.where(l_clip, th - invexn * qitot * xxls * inv_cp, th)
    qitot = jnp.where(l_clip, _F(0.0), qitot)
    nitot = jnp.where(l_clip, _F(0.0), nitot)
    qirim = jnp.where(l_clip, _F(0.0), qirim)
    birim = jnp.where(l_clip, _F(0.0), birim)
    log_hydrometeorsPresent = log_hydrometeorsPresent | jnp.any(~l_clip)  # final update

    l_melt = (qitot >= qsmall) & (qitot < _F(1.0e-8)) & (t >= _F(273.15))
    qr = jnp.where(l_melt, qr + qitot, qr)
    th = jnp.where(l_melt, th - invexn * qitot * xlf * inv_cp, th)
    qitot = jnp.where(l_melt, _F(0.0), qitot)
    nitot = jnp.where(l_melt, _F(0.0), nitot)
    qirim = jnp.where(l_melt, _F(0.0), qirim)
    birim = jnp.where(l_melt, _F(0.0), birim)

    # first call to compute_SCPF
    SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr = compute_SCPF(
        qc + qitot, qr, qv, qvi, pres, ktop, kbot, kdir, scpf_on, scpf_pfrac, scpf_resfact,
        False,
    )

    # jump to end of i-loop if log_nucleationPossible=.false.  (i.e. skip everything)
    l_column_active = log_nucleationPossible | log_hydrometeorsPresent
    state_333 = dict(qc=qc, nc=nc, qr=qr, nr=nr, qitot=qitot, qirim=qirim, nitot=nitot,
                     birim=birim, qv=qv, th=th)

    # ------------------------------------------------------------------------------------------!
    #   main k-loop (for processes):

    # if relatively dry and no hydrometeors at this level, skip to end of k-loop (i.e. skip this level)
    log_exitlevel = ~((qc >= qsmall) | (qr >= qsmall) | (qitot >= qsmall))
    l_skip_555 = log_exitlevel & (
        ((t < _F(273.15)) & (supi < _F(-0.05))) | ((t >= _F(273.15)) & (sup < _F(-0.05)))
    )
    state_555 = dict(qc=qc, nc=nc, qr=qr, nr=nr, qitot=qitot, qirim=qirim, nitot=nitot,
                     birim=birim, qv=qv, th=th)

    zero = jnp.zeros_like(qc)

    # skip micro process calculations except nucleation/acvtivation if there no hydrometeors are present
    # (goto 444): l_proc masks the process calculations below
    l_proc = ~log_exitlevel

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

    nitot = jnp.where(l_proc, impose_max_total_Ni(nitot[:, None], max_total_Ni, inv_rho)[:, 0],
                      nitot)

    # iice_loop1 (iice = 1)
    l_qitot = l_proc & (qitot >= qsmall)

    # impose lower limits to prevent taking log of # < 0
    nitot = jnp.where(l_qitot, jnp.maximum(nitot, nsmall), nitot)
    nr = jnp.where(l_qitot, jnp.maximum(nr, nsmall), nr)

    # compute mean-mass ice diameters (estimated; rigorous approach to be implemented later)
    dum2 = _F(500.0)  # ice density
    diam_ice = jnp.where(
        l_qitot, _powf((qitot * _F(6.0)) / (nitot * dum2 * pi), thrd), _F(0.0)
    )

    qirim_rho, birim_rho, rhop = calc_bulkRhoRime(qitot, qirim, birim)
    qirim = jnp.where(l_qitot, qirim_rho, qirim)
    birim = jnp.where(l_qitot, birim_rho, birim)

    dumi, dumjj, dumii, dum1, dum4, dum5 = find_lookupTable_indices_1a(
        isize, rimsize, densize, qitot, nitot, qirim, rhop
    )

    dumj, dum3 = find_lookupTable_indices_1b(rcollsize, qr, nr)

    # call to lookup table interpolation subroutines to get process rates
    f1pr02 = access_lookup_table(dumjj, dumii, dumi, 2, dum1, dum4, dum5)
    f1pr03 = access_lookup_table(dumjj, dumii, dumi, 3, dum1, dum4, dum5)
    f1pr04 = access_lookup_table(dumjj, dumii, dumi, 4, dum1, dum4, dum5)
    f1pr05 = access_lookup_table(dumjj, dumii, dumi, 5, dum1, dum4, dum5)
    f1pr09 = access_lookup_table(dumjj, dumii, dumi, 7, dum1, dum4, dum5)
    f1pr10 = access_lookup_table(dumjj, dumii, dumi, 8, dum1, dum4, dum5)
    f1pr14 = access_lookup_table(dumjj, dumii, dumi, 10, dum1, dum4, dum5)

    # ice-rain collection processes
    l_qr = qr >= qsmall
    f1pr07 = jnp.where(
        l_qr, access_lookup_table_coll(dumjj, dumii, dumj, dumi, 1, dum1, dum3, dum4, dum5), 0.0
    )
    f1pr08 = jnp.where(
        l_qr, access_lookup_table_coll(dumjj, dumii, dumj, dumi, 2, dum1, dum3, dum4, dum5), 0.0
    )

    # adjust Ni if needed to make sure mean size is in bounds (i.e. apply lambda limiters)
    #  note: the inv_Qmin (f1pr09) and inv_Qmax (f1pr10) are normalized, thus the
    #  max[min] values of nitot are obtained from multiplying these values by qitot.
    nitot = jnp.where(l_qitot, jnp.minimum(nitot, f1pr09 * qitot), nitot)
    nitot = jnp.where(l_qitot, jnp.maximum(nitot, f1pr10 * qitot), nitot)

    # Determine additional collection efficiency factor to be applied to ice-ice collection.
    # The computed values of qicol and nicol are multipiled by Eii_fact to gradually shut off collection
    # if the ice in iice is highly rimed.
    tmp1 = qirim / jnp.where(qitot > _F(0.0), qitot, _F(1.0))  # rime mass fraction
    Eii_fact = jnp.where(
        qirim > _F(0.0),
        jnp.where(
            tmp1 < _F(0.6),
            _F(1.0),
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
    collection = rhofaci * f1pr04 * qc * eci * rho * nitot * iSCF
    number_collection = rhofaci * f1pr04 * nc * eci * rho * nitot * iSCF
    qccol = jnp.where(l_coll & (t <= _F(273.15)), collection, 0.0)
    nccol = jnp.where(l_coll, number_collection, 0.0)

    # for T > 273.15, assume cloud water is collected and shed as rain drops
    # sink for cloud water mass and number, note qcshed is source for rain mass
    qcshd = jnp.where(l_coll & (t > _F(273.15)), collection, 0.0)
    # source for rain number, assume 1 mm drops are shed
    ncshdc = qcshd * _F(1.923e6)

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
    qrcol = jnp.where(
        l_coll & (t <= _F(273.15)),
        _powf(_F(10.0), f1pr08 + logn0r) * rho * rhofaci * eri * nitot * iSCF * (SPF - SPF_clr),
        0.0,
    )
    # for T > 273.15, assume collected rain number is shed as
    # 1 mm drops
    # note that melting of ice number is scaled to the loss
    # rate of ice mass due to melting
    # collection of rain above freezing does not impact total rain mass
    # (rain number sink due to collection for both temperature ranges)
    nrcol = jnp.where(
        l_coll,
        _powf(_F(10.0), f1pr07 + logn0r) * rho * rhofaci * eri * nitot * iSCF * (SPF - SPF_clr),
        0.0,
    )
    # for now neglect shedding of ice collecting rain above freezing, since snow is
    # not expected to shed in these conditions (though more hevaily rimed ice would be
    # expected to lead to shedding)

    # ...................................
    # collection between ice categories: none for nCat = 1

    # .............................................
    # self-collection of ice (in a given category)

    # here we multiply rates by collection efficiency, air density,
    # and air density correction factor since these are not included
    # in the lookup table calculations
    # note 'f1pr' values are normalized, so we need to multiply by N

    nislf = jnp.where(l_qitot, f1pr03 * rho * eii * Eii_fact * rhofaci * nitot, 0.0)

    # ............................................................
    # melting

    # need to add back accelerated melting due to collection of ice mass by rain (pracsw1)
    # note 'f1pr' values are normalized, so we need to multiply by N

    qsat0 = _F(0.622) * e0 / (pres - e0)
    ventilation = f1pr05 + f1pr14 * _powf(sc, thrd) * _powf(rhofaci * rho / mu, _F(0.5))
    # currently enhanced melting from collision is neglected
    dum = _F(0.0)
    # include RH dependence
    qimlt = (
        ventilation
        * ((t - _F(273.15)) * kap - rho * xxlv * dv * (qsat0 - Qv_cld))
        * _F(2.0) * pi / xlf
        + dum
    ) * nitot
    l_melt = l_qitot & (t > _F(273.15))
    qimlt = jnp.where(l_melt, jnp.maximum(qimlt, _F(0.0)), 0.0)
    nimlt = jnp.where(l_melt, qimlt * (nitot / jnp.where(l_melt, qitot, _F(1.0))), 0.0)

    # ............................................................
    # calculate wet growth

    # similar to Musil (1970), JAS
    # note 'f1pr' values are normalized, so we need to multiply by N

    l_wet = l_qitot & (qc + qr >= _F(1.0e-6)) & (t < _F(273.15))
    qwgrth = (
        ventilation * _F(2.0) * pi
        * (rho * xxlv * dv * (qsat0 - Qv_cld) - (t - _F(273.15)) * kap)
        / (xlf + cpw * (t - _F(273.15)))
    ) * nitot
    qwgrth = jnp.where(l_wet, jnp.maximum(qwgrth, _F(0.0)), 0.0)
    # calculate shedding for wet growth
    dum = jnp.maximum(_F(0.0), (qccol + qrcol) - qwgrth)
    log_wetgrowth = l_wet & (dum >= _F(1.0e-10))
    nrshdr = jnp.where(log_wetgrowth, zero + dum * _F(1.923e6), 0.0)  # 1/5.2e-7, 5.2e-7 is the mass of a 1 mm raindrop
    l_shed = log_wetgrowth & ((qccol + qrcol) >= _F(1.0e-10))
    dum1 = _F(1.0) / jnp.where(l_shed, qccol + qrcol, _F(1.0))
    qcshd = jnp.where(l_shed, qcshd + dum * qccol * dum1, qcshd)
    qccol_shed = qccol - dum * qccol * dum1
    qrcol = jnp.where(l_shed, qrcol - dum * qrcol * dum1, qrcol)
    qccol = jnp.where(l_shed, qccol_shed, qccol)
    # densify due to wet growth: log_wetgrowth

    # -----------------------------
    # calcualte total inverse ice relaxation timescale combined for all ice categories
    # note 'f1pr' values are normalized, so we need to multiply by N
    epsi = jnp.where(
        l_qitot & (t < _F(273.15)), (ventilation * _F(2.0) * pi * rho * dv) * nitot, 0.0
    )
    epsi_tot = epsi_tot + epsi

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
    rhorime_c = jnp.where(
        (qccol >= qsmall) & (t < _F(273.15)) & (qc >= qsmall), rhorime_cloud, _F(400.0)
    )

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
    # iice_dest = 1 for nCat = 1
    qcheti = jnp.where(l_frz, Q_nuc, 0.0)
    ncheti = jnp.where(l_frz, N_nuc, 0.0)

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
    qrheti = jnp.where(l_frz, Q_nuc, 0.0)
    nrheti = jnp.where(l_frz, N_nuc, 0.0)

    # ......................................
    # rime splintering (Hallet-Mossop 1974): off for nCat = 1 (log_hmossopOn)
    qrmul = zero
    nimul = zero

    # contact freezing and ice-ice collection are not used
    qchetc = zero
    nchetc = zero
    qrhetc = zero
    nrhetc = zero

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

    ssat_cld = ssat
    ssat_r = ssat
    sup_cld = sup
    sup_r = sup
    supi_cld = supi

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

    # iice_loop_depsub (iice = 1)
    # note: diffusional growth/decay rate: (stored as 'qidep' temporarily; may go to qisub below)
    qidep = jnp.where(
        (qitot >= qsmall) & (t < _F(273.15)),
        (aaa * epsi * oxx + (ssat_cld * SCF - aaa * oxx) * odt * epsi * oxx * relax) * oabi
        + (qvs - dumqvi) * epsi * oabi,
        0.0,
    )

    # for very small ice contents in dry air, sublimate all ice instantly
    qidep = jnp.where((supi_cld < _F(-0.001)) & (qitot < _F(1.0e-12)), -qitot * odt, qidep)

    # note: 'clbfact_dep' and 'clbfact_sub' calibration factors for ice deposition and sublimation
    #   These are adjustable ad hoc factors used to increase or decrease deposition and/or
    #   sublimation rates.  The representation of the ice capacitances are highly simplified
    #   and the appropriate values in the diffusional growth equation are uncertain.

    l_sub = qidep < _F(0.0)
    # note: limit to saturation adjustment (for dep and subl) is applied later
    qisub = jnp.where(l_sub, jnp.minimum(-qidep * clbfact_sub, qitot * dt), 0.0)
    nisub = jnp.where(l_sub, qisub * (nitot / jnp.where(l_sub, qitot, _F(1.0))), 0.0)
    qidep = jnp.where(l_sub, _F(0.0), qidep * clbfact_dep)

    # 444 continue: rates of the process section above are zero at skipped levels
    qccol, nccol, qcshd, ncshdc, qrcol, nrcol, nislf, qimlt, nimlt, qwgrth, nrshdr = (
        jnp.where(l_proc, rate, 0.0)
        for rate in (qccol, nccol, qcshd, ncshdc, qrcol, nrcol, nislf, qimlt, nimlt, qwgrth,
                     nrshdr)
    )
    qccon, qrcon, qcevp, qrevp, nrevp, qidep, qisub, nisub, epsi_tot = (
        jnp.where(l_proc, rate, 0.0)
        for rate in (qccon, qrcon, qcevp, qrevp, nrevp, qidep, qisub, nisub, epsi_tot)
    )
    log_wetgrowth = l_proc & log_wetgrowth
    rhorime_c = jnp.where(l_proc, rhorime_c, _F(400.0))

    # ................................................................
    # deposition/condensation-freezing nucleation
    #   (allow ice nucleation if T < -15 C and > 5% ice supersaturation)

    sup_cld = sup
    supi_cld = supi

    l_nuc = (t < _F(258.15)) & (supi_cld >= _F(0.05))
    # dum = exp(-0.639+0.1296*100.*supi(i,k))*1000.*inv_rho(i,k)        !Meyers et al. (1992)
    dum = _F(0.005) * _expf(_F(0.304) * (_F(273.15) - t)) * _F(1000.0) * inv_rho  # Cooper (1986)
    dum = jnp.minimum(dum, _F(100.0e3) * inv_rho * SCF)
    N_nuc = jnp.maximum(_F(0.0), (dum - nitot) * odt)
    l_nuc = l_nuc & (N_nuc >= _F(1.0e-20))
    Q_nuc = jnp.maximum(_F(0.0), (dum - nitot) * mi0 * odt)
    qinuc = jnp.where(l_nuc, Q_nuc, 0.0)
    ninuc = jnp.where(l_nuc, N_nuc, 0.0)

    # .................................................................
    # droplet activation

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
    qcnuc = jnp.where(l_act, ncnuc * cons7, 0.0)

    # ................................................................
    # saturation adjustment to get initial cloud water: only at the first time step (it <= 1)

    # ................................................................
    # cm4_project: Seifert and Onishi (2016) turbulence enhancement factors (=1 if off)

    fkcc = _F(1.0)
    eta_so16 = _F(1.0)
    diag_3d = diag_3d.at[:, 0].set(jnp.where(qc >= _F(1.0e-8), fkcc, diag_3d[:, 0]))
    diag_3d = diag_3d.at[:, 1].set(jnp.where(qr >= qsmall, eta_so16, diag_3d[:, 1]))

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
    tmp1 = qidep + qinuc
    l_dep = (tmp1 > _F(0.0)) & (tmp1 > qdep_satadj)
    ratio = jnp.minimum(_F(1.0), jnp.maximum(_F(0.0), qdep_satadj) / jnp.where(l_dep, tmp1, _F(1.0)))
    qidep = jnp.where(l_dep, qidep * ratio, qidep)
    qinuc = jnp.where(l_dep, qinuc * ratio, qinuc)
    dum = jnp.maximum(qisub, _F(1.0e-20))
    qisub = qisub * jnp.minimum(
        _F(1.0), jnp.maximum(_F(0.0), -qdep_satadj) / jnp.maximum(qisub, _F(1.0e-20))
    )  # optimized (avoids IF(qisub.gt.0.) )
    nisub = nisub * jnp.minimum(_F(1.0), qisub / dum)

    # vapor -- not needed, since all sinks already have limits imposed and the sum, therefore,
    #          cannot possibly overdeplete qv

    # cloud
    sinks = (qcaut + qcacc + qccol + qcevp + qchetc + qcheti + qcshd) * dt
    sources = qc + (qccon + qcnuc) * dt
    l_lim = (sinks > sources) & (sinks >= _F(1.0e-20))
    ratio = sources / jnp.where(l_lim, sinks, _F(1.0))
    qcaut, qcacc, qcevp, qccol, qcheti, qcshd = (
        jnp.where(l_lim, rate * ratio, rate) for rate in (qcaut, qcacc, qcevp, qccol, qcheti, qcshd)
    )
    diag_3d = diag_3d.at[:, 2].set(qcaut)
    diag_3d = diag_3d.at[:, 3].set(qcacc)

    # rain
    sinks = (qrevp + qrcol + qrhetc + qrheti + qrmul) * dt
    sources = qr + (qrcon + qcaut + qcacc + qimlt + qcshd) * dt
    l_lim = (sinks > sources) & (sinks >= _F(1.0e-20))
    ratio = sources / jnp.where(l_lim, sinks, _F(1.0))
    qrevp, qrcol, qrheti, qrmul = (
        jnp.where(l_lim, rate * ratio, rate) for rate in (qrevp, qrcol, qrheti, qrmul)
    )

    # ice (no category interactions for nCat = 1)
    sinks = (qisub + qimlt) * dt
    sources = qitot + (qidep + qinuc + qrcol + qccol + qrhetc + qrheti + qchetc + qcheti + qrmul) * dt
    l_lim = (sinks > sources) & (sinks >= _F(1.0e-20))
    ratio = sources / jnp.where(l_lim, sinks, _F(1.0))
    qisub = jnp.where(l_lim, qisub * ratio, qisub)
    qimlt = jnp.where(l_lim, qimlt * ratio, qimlt)

    # ---------------------------------------------------------------------------------
    # update prognostic microphysics and thermodynamics variables
    # ---------------------------------------------------------------------------------

    # -- ice-phase dependent processes (iice_loop2, iice = 1):

    qc = qc + (-qchetc - qcheti - qccol - qcshd) * dt
    nc = nc + (-nccol - nchetc - ncheti) * dt

    qr = qr + (-qrcol + qimlt - qrhetc - qrheti + qcshd - qrmul) * dt
    # apply factor to source for rain number from melting of ice, (ad-hoc
    # but accounts for rapid evaporation of small melting ice particles)
    nr = nr + (-nrcol - nrhetc - nrheti + nmltratio * nimlt + nrshdr + ncshdc) * dt

    # add sink terms, assume density stays constant for sink terms
    l_qitot = qitot >= qsmall
    qitot_safe = jnp.where(l_qitot, qitot, _F(1.0))
    birim = jnp.where(l_qitot, birim - ((qisub + qimlt) / qitot_safe) * dt * birim, birim)
    qirim = jnp.where(l_qitot, qirim - ((qisub + qimlt) * qirim / qitot_safe) * dt, qirim)
    qitot = jnp.where(l_qitot, qitot - (qisub + qimlt) * dt, qitot)

    dum = (qrcol + qccol + qrhetc + qrheti + qchetc + qcheti + qrmul) * dt
    qitot = qitot + (qidep + qinuc) * dt + dum
    qirim = qirim + dum
    birim = birim + (
        qrcol * inv_rho_rimeMax + qccol / rhorime_c
        + (qrhetc + qrheti + qchetc + qcheti + qrmul) * inv_rho_rimeMax
    ) * dt
    nitot = nitot + (
        ninuc - nimlt - nisub - nislf + nrhetc + nrheti + nchetc + ncheti + nimul
    ) * dt

    # interactions_loop: no ice-ice category interactions for nCat = 1

    l_neg = qirim < _F(0.0)
    qirim = jnp.where(l_neg, _F(0.0), qirim)
    birim = jnp.where(l_neg, _F(0.0), birim)

    # densify ice during wet growth (assume total soaking)
    qirim = jnp.where(log_wetgrowth, qitot, qirim)
    birim = jnp.where(log_wetgrowth, qirim * inv_rho_rimeMax, birim)

    # densify rimed ice during melting (tend rime density towards solid ice [917 kg m-3])
    l_dens = (qitot >= qsmall) & (qirim >= qsmall) & (qimlt > _F(0.0))
    tmp1 = qirim / jnp.where(l_dens, birim, _F(1.0))  # rho_i before densification
    tmp2 = qitot + qimlt * dt  # qitot before melting (but after all other updates)
    birim = jnp.where(
        l_dens,
        qirim / (tmp1 + (_F(917.0) - tmp1) * qimlt * dt / jnp.where(l_dens, tmp2, _F(1.0))),
        birim,
    )

    qv = qv + (-qidep + qisub - qinuc) * dt

    # Update theta. Note temperature is not updated here even though it is used below for
    # the homogeneous freezing threshold. This is done for simplicity - the error will be
    # very small and the homogeneous temp. freezing threshold is approximate anyway.
    th = th + invexn * (
        (qidep - qisub + qinuc) * xxls * inv_cp
        + (qrcol + qccol + qchetc + qcheti + qrhetc + qrheti + qrmul - qimlt) * xlf * inv_cp
    ) * dt

    # -- warm-phase only processes:
    qc = qc + (-qcacc - qcaut + qcnuc + qccon - qcevp) * dt
    qr = qr + (qcacc + qcaut + qrcon - qrevp) * dt

    nc = nc + (-ncacc - ncautc + ncslf + ncnuc) * dt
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

    l_clip = qitot < qsmall
    qv = jnp.where(l_clip, qv + qitot, qv)
    th = jnp.where(l_clip, th - invexn * qitot * xxls * inv_cp, th)
    qitot = jnp.where(l_clip, _F(0.0), qitot)
    nitot = jnp.where(l_clip, _F(0.0), nitot)
    qirim = jnp.where(l_clip, _F(0.0), qirim)
    birim = jnp.where(l_clip, _F(0.0), birim)
    l_present = l_present | ~l_clip

    nitot = impose_max_total_Ni(nitot[:, None], max_total_Ni, inv_rho)[:, 0]

    # 555 continue: skipped levels keep their state
    state = dict(qc=qc, nc=nc, qr=qr, nr=nr, qitot=qitot, qirim=qirim, nitot=nitot,
                 birim=birim, qv=qv, th=th)
    state = {name: jnp.where(l_skip_555, state_555[name], value) for name, value in state.items()}
    diag_3d = jnp.where(l_skip_555[:, None], _F(0.0), diag_3d)
    log_hydrometeorsPresent = jnp.any(~l_skip_555 & l_present)
    qc, nc, qr, nr = state["qc"], state["nc"], state["qr"], state["nr"]
    qitot, qirim, nitot, birim = state["qitot"], state["qirim"], state["nitot"], state["birim"]
    qv, th = state["qv"], state["th"]

    # NOTE: At this point, it is possible to have negative (but small) nc, nr, nitot.  This is not
    #      a problem; those values get clipped to zero in the sedimentation section (if necessary).
    #      (This is not done above simply for efficiency purposes.)

    # second call to compute_SCPF
    SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr = compute_SCPF(
        qc + qitot, qr, qv, qvi, pres, ktop, kbot, kdir, scpf_on, scpf_pfrac, scpf_resfact,
        False,
    )

    # Sedimentation and the final diagnostics run only for a column with hydrometeors
    l_sedi = l_column_active & log_hydrometeorsPresent

    # ------------------------------------------------------------------------------------------!
    # End of main microphysical processes section
    # ==========================================================================================!

    # ==========================================================================================!
    # Sedimentation:

    # ------------------------------------------------------------------------------------------!
    # Cloud sedimentation:  (adaptivive substepping)

    # find top, determine qxpresent
    l_qx = qc * iSCF >= qsmall
    log_qxpresent = l_sedi & jnp.any(l_qx)
    k_qxtop = jnp.max(jnp.where(l_qx, k, kbot))
    # find bottom
    k_qxbot = jnp.min(jnp.where(l_qx, k, ktop))

    # 2-moment cloud:
    def cloud_sedi_cond(carry):
        return carry["dt_left"] > _F(1.0e-4)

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
        V_nc = jnp.where(
            l_sed, acn * _gammaf(_F(1.0) + bcn + mu_c) * dum / (_gammaf(mu_c + _F(1.0))), 0.0
        )

        Co_max = jnp.max(jnp.where(l_range, V_qc * dt_left * inv_dzq, _F(0.0)))

        # -- compute dt_sub
        tmpint1 = _int(Co_max + _F(1.0))  # number of substeps remaining if dt_sub were constant
        dt_sub = jnp.minimum(dt_left, dt_left / _real(tmpint1))

        k_temp = jnp.where(k_qxbot == kbot, k_qxbot, k_qxbot - kdir)

        # -- calculate fluxes
        flux_qx = V_qc * qc * rho
        flux_nx = V_nc * nc * rho

        # accumulated precip during time step
        prt_accum = carry["prt_accum"] + jnp.where(k_qxbot == kbot, flux_qx[kbot] * dt_sub, 0.0)

        # -- for top level only (since flux is 0 above), then the levels below
        l_update = (k >= k_temp) & (k <= k_qxtop)
        fluxdiv_qx = jnp.where(
            k == k_qxtop, -flux_qx * inv_dzq, (_shift_down(flux_qx) - flux_qx) * inv_dzq
        )
        fluxdiv_nx = jnp.where(
            k == k_qxtop, -flux_nx * inv_dzq, (_shift_down(flux_nx) - flux_nx) * inv_dzq
        )
        qc = jnp.where(l_update, qc + fluxdiv_qx * dt_sub * inv_rho, qc)
        nc = jnp.where(l_update, nc + fluxdiv_nx * dt_sub * inv_rho, nc)

        dt_left = dt_left - dt_sub  # update time remaining for sedimentation
        k_qxbot = jnp.where(k_qxbot != kbot, k_qxbot - kdir, k_qxbot)

        return dict(qc=qc, nc=nc, k_qxbot=k_qxbot, dt_left=dt_left, prt_accum=prt_accum)

    carry = lax.while_loop(
        cloud_sedi_cond, cloud_sedi_body,
        dict(qc=qc, nc=nc, k_qxbot=k_qxbot, dt_left=jnp.where(log_qxpresent, dt, _F(0.0)),
             prt_accum=_F(0.0)),
    )
    qc, nc = carry["qc"], carry["nc"]
    prt_liq = jnp.where(log_qxpresent, carry["prt_accum"] * inv_rhow * odt, prt_liq)  # note, contribution from rain is added below

    # ------------------------------------------------------------------------------------------!
    # Rain sedimentation:  (adaptivive substepping)

    # find top, determine qxpresent
    l_qx = qr * iSPF >= qsmall
    log_qxpresent = l_sedi & jnp.any(l_qx)
    k_qxtop = jnp.max(jnp.where(l_qx, k, kbot))
    # find bottom
    k_qxbot = jnp.min(jnp.where(l_qx, k, ktop))

    def rain_sedi_cond(carry):
        return carry["dt_left"] > _F(1.0e-4)

    def rain_sedi_body(carry):
        qr, nr, mu_r = carry["qr"], carry["nr"], carry["mu_r"]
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

        # -- compute dt_sub
        tmpint1 = _int(Co_max + _F(1.0))  # number of substeps remaining if dt_sub were constant
        dt_sub = jnp.minimum(dt_left, dt_left / _real(tmpint1))

        k_temp = jnp.where(k_qxbot == kbot, k_qxbot, k_qxbot - kdir)

        # -- calculate fluxes
        flux_qx = V_qr * qr * rho
        flux_nx = V_nr * nr * rho

        # accumulated precip during time step
        prt_accum = carry["prt_accum"] + jnp.where(k_qxbot == kbot, flux_qx[kbot] * dt_sub, 0.0)

        # --- for top level only (since flux is 0 above), then the levels below
        l_update = (k >= k_temp) & (k <= k_qxtop)
        fluxdiv_qx = jnp.where(
            k == k_qxtop, -flux_qx * inv_dzq, (_shift_down(flux_qx) - flux_qx) * inv_dzq
        )
        fluxdiv_nx = jnp.where(
            k == k_qxtop, -flux_nx * inv_dzq, (_shift_down(flux_nx) - flux_nx) * inv_dzq
        )
        # -- update prognostic variables
        qr = jnp.where(l_update, qr + fluxdiv_qx * dt_sub * inv_rho, qr)
        nr = jnp.where(l_update, nr + fluxdiv_nx * dt_sub * inv_rho, nr)

        dt_left = dt_left - dt_sub  # update time remaining for sedimentation
        k_qxbot = jnp.where(k_qxbot != kbot, k_qxbot - kdir, k_qxbot)

        return dict(qr=qr, nr=nr, mu_r=mu_r, k_qxbot=k_qxbot, dt_left=dt_left,
                    prt_accum=prt_accum)

    carry = lax.while_loop(
        rain_sedi_cond, rain_sedi_body,
        dict(qr=qr, nr=nr, mu_r=mu_r, k_qxbot=k_qxbot,
             dt_left=jnp.where(log_qxpresent, dt, _F(0.0)), prt_accum=_F(0.0)),
    )
    qr, nr, mu_r = carry["qr"], carry["nr"], carry["mu_r"]
    prt_liq = jnp.where(log_qxpresent, prt_liq + carry["prt_accum"] * inv_rhow * odt, prt_liq)

    # ------------------------------------------------------------------------------------------!
    # Ice sedimentation:  (adaptivive substepping)

    # find top, determine qxpresent (category iice = 1)
    l_qx = qitot >= qsmall
    log_qxpresent = l_sedi & jnp.any(l_qx)
    k_qxtop = jnp.max(jnp.where(l_qx, k, kbot))
    # find bottom
    k_qxbot = jnp.min(jnp.where(l_qx, k, ktop))

    def ice_sedi_cond(carry):
        return carry["dt_left"] > _F(1.0e-4)

    def ice_sedi_body(carry):
        qitot, qirim, birim, nitot = carry["qitot"], carry["qirim"], carry["birim"], carry["nitot"]
        k_qxbot, dt_left = carry["k_qxbot"], carry["dt_left"]

        l_range = (k >= k_qxbot) & (k <= k_qxtop)
        # -- compute Vq, Vn (get values from lookup table)
        qi_notsmall_i1 = l_range & (qitot > qsmall)

        # --Compute Vq, Vn:
        nitot = jnp.where(qi_notsmall_i1, jnp.maximum(nitot, nsmall), nitot)  # impose lower limits to prevent log(<0)
        qirim_rho, birim_rho, rhop = calc_bulkRhoRime(qitot, qirim, birim)
        qirim = jnp.where(qi_notsmall_i1, qirim_rho, qirim)
        birim = jnp.where(qi_notsmall_i1, birim_rho, birim)
        dumi, dumjj, dumii, dum1, dum4, dum5 = find_lookupTable_indices_1a(
            isize, rimsize, densize, qitot, nitot, qirim, rhop
        )
        f1pr01 = access_lookup_table(dumjj, dumii, dumi, 1, dum1, dum4, dum5)
        f1pr02 = access_lookup_table(dumjj, dumii, dumi, 2, dum1, dum4, dum5)
        f1pr09 = access_lookup_table(dumjj, dumii, dumi, 7, dum1, dum4, dum5)
        f1pr10 = access_lookup_table(dumjj, dumii, dumi, 8, dum1, dum4, dum5)
        # -impose mean ice size bounds (i.e. apply lambda limiters)
        nitot = jnp.where(qi_notsmall_i1, jnp.minimum(nitot, f1pr09 * qitot), nitot)
        nitot = jnp.where(qi_notsmall_i1, jnp.maximum(nitot, f1pr10 * qitot), nitot)
        V_qit = jnp.where(qi_notsmall_i1, f1pr02 * rhofaci, 0.0)  # mass-weighted  fall speed (with density factor)
        V_nit = jnp.where(qi_notsmall_i1, f1pr01 * rhofaci, 0.0)  # number-weighted    fall speed (with density factor)

        Co_max = jnp.max(jnp.where(l_range, V_qit * dt_left * inv_dzq, _F(0.0)))

        # -- compute dt_sub
        tmpint1 = _int(Co_max + _F(1.0))  # number of substeps remaining if dt_sub were constant
        dt_sub = jnp.minimum(dt_left, dt_left / _real(tmpint1))

        k_temp = jnp.where(k_qxbot == kbot, k_qxbot, k_qxbot - kdir)

        # -- calculate fluxes
        flux_qit = V_qit * qitot * rho
        flux_nit = V_nit * nitot * rho
        flux_qir = V_qit * qirim * rho
        flux_bir = V_qit * birim * rho

        # accumulated precip during time step
        prt_accum = carry["prt_accum"] + jnp.where(k_qxbot == kbot, flux_qit[kbot] * dt_sub, 0.0)

        # --- for top level only (since flux is 0 above), then the levels below
        l_update = (k >= k_temp) & (k <= k_qxtop)

        def fluxdiv(flux):
            return jnp.where(k == k_qxtop, -flux * inv_dzq, (_shift_down(flux) - flux) * inv_dzq)

        # -- update prognostic variables
        qitot = jnp.where(l_update, qitot + fluxdiv(flux_qit) * dt_sub * inv_rho, qitot)
        qirim = jnp.where(l_update, qirim + fluxdiv(flux_qir) * dt_sub * inv_rho, qirim)
        birim = jnp.where(l_update, birim + fluxdiv(flux_bir) * dt_sub * inv_rho, birim)
        nitot = jnp.where(l_update, nitot + fluxdiv(flux_nit) * dt_sub * inv_rho, nitot)

        dt_left = dt_left - dt_sub  # update time remaining for sedimentation
        k_qxbot = jnp.where(k_qxbot != kbot, k_qxbot - kdir, k_qxbot)

        return dict(qitot=qitot, qirim=qirim, birim=birim, nitot=nitot, k_qxbot=k_qxbot,
                    dt_left=dt_left, prt_accum=prt_accum)

    carry = lax.while_loop(
        ice_sedi_cond, ice_sedi_body,
        dict(qitot=qitot, qirim=qirim, birim=birim, nitot=nitot, k_qxbot=k_qxbot,
             dt_left=jnp.where(log_qxpresent, dt, _F(0.0)), prt_accum=_F(0.0)),
    )
    qitot, qirim, birim, nitot = carry["qitot"], carry["qirim"], carry["birim"], carry["nitot"]
    prt_sol = jnp.where(log_qxpresent, prt_sol + carry["prt_accum"] * inv_rhow * odt, prt_sol)

    # ------------------------------------------------------------------------------------------!
    # End of sedimentation section
    # ==========================================================================================!

    # third and last call to compute_SCPF
    SCF, iSCF, SPF, iSPF, SPF_clr, Qv_cld, Qv_clr = compute_SCPF(
        qc + qitot, qr, qv, qvi, pres, ktop, kbot, kdir, scpf_on, scpf_pfrac, scpf_resfact,
        True,
    )

    # .......................................
    # homogeneous freezing of cloud and rain (k_loop_fz)

    # compute mean-mass ice diameters (estimated; rigorous approach to be implemented later)
    dum1 = jnp.maximum(nitot, nsmall)
    dum2 = _F(500.0)  # ice density
    diam_ice = jnp.where(
        qitot >= qsmall, _powf((qitot * _F(6.0)) / (dum1 * dum2 * pi), thrd), _F(0.0)
    )

    qc_not_small_2 = l_sedi & (qc >= qsmall) & (t < _F(233.15))
    Q_nuc = qc
    nc = jnp.where(qc_not_small_2, jnp.maximum(nc, nsmall), nc)
    N_nuc = nc
    # iice_dest = 1 for nCat = 1
    qirim = jnp.where(qc_not_small_2, qirim + Q_nuc, qirim)
    qitot = jnp.where(qc_not_small_2, qitot + Q_nuc, qitot)
    birim = jnp.where(qc_not_small_2, birim + Q_nuc * inv_rho_rimeMax, birim)
    nitot = jnp.where(qc_not_small_2, nitot + N_nuc, nitot)
    # update theta. Note temperature is NOT updated here, but currently not used after
    th = jnp.where(qc_not_small_2, th + invexn * Q_nuc * xlf * inv_cp, th)
    qc = jnp.where(qc_not_small_2, _F(0.0), qc)  # != qc(i,k) - Q_nuc
    nc = jnp.where(qc_not_small_2, _F(0.0), nc)  # != nc(i,k) - N_nuc

    qr_not_small_2 = l_sedi & (qr >= qsmall) & (t < _F(233.15))
    Q_nuc = qr
    nr = jnp.where(qr_not_small_2, jnp.maximum(nr, nsmall), nr)
    N_nuc = nr
    qirim = jnp.where(qr_not_small_2, qirim + Q_nuc, qirim)
    qitot = jnp.where(qr_not_small_2, qitot + Q_nuc, qitot)
    birim = jnp.where(qr_not_small_2, birim + Q_nuc * inv_rho_rimeMax, birim)
    nitot = jnp.where(qr_not_small_2, nitot + N_nuc, nitot)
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

    nitot = impose_max_total_Ni(nitot[:, None], max_total_Ni, inv_rho)[:, 0]

    # iice_loop_final_diagnostics (iice = 1)
    qi_not_small = qitot >= qsmall

    # impose lower limits to prevent taking log of # < 0
    nitot = jnp.where(qi_not_small, jnp.maximum(nitot, nsmall), nitot)
    nr_final = jnp.where(qi_not_small, jnp.maximum(nr_final, nsmall), nr_final)

    qirim_rho, birim_rho, rhop = calc_bulkRhoRime(qitot, qirim, birim)
    qirim = jnp.where(qi_not_small, qirim_rho, qirim)
    birim = jnp.where(qi_not_small, birim_rho, birim)

    dumi, dumjj, dumii, dum1, dum4, dum5 = find_lookupTable_indices_1a(
        isize, rimsize, densize, qitot, nitot, qirim, rhop
    )

    f1pr02 = access_lookup_table(dumjj, dumii, dumi, 2, dum1, dum4, dum5)
    f1pr06 = access_lookup_table(dumjj, dumii, dumi, 6, dum1, dum4, dum5)
    f1pr09 = access_lookup_table(dumjj, dumii, dumi, 7, dum1, dum4, dum5)
    f1pr10 = access_lookup_table(dumjj, dumii, dumi, 8, dum1, dum4, dum5)
    f1pr13 = access_lookup_table(dumjj, dumii, dumi, 9, dum1, dum4, dum5)
    f1pr15 = access_lookup_table(dumjj, dumii, dumi, 11, dum1, dum4, dum5)
    f1pr16 = access_lookup_table(dumjj, dumii, dumi, 12, dum1, dum4, dum5)

    # impose mean ice size bounds (i.e. apply lambda limiters)
    nitot = jnp.where(qi_not_small, jnp.minimum(nitot, f1pr09 * qitot), nitot)
    nitot = jnp.where(qi_not_small, jnp.maximum(nitot, f1pr10 * qitot), nitot)

    # --this should already be done in s/r 'calc_bulkRhoRime'
    l_norime = qi_not_small & (qirim < qsmall)
    qirim = jnp.where(l_norime, _F(0.0), qirim)
    birim = jnp.where(l_norime, _F(0.0), birim)

    # note that reflectivity from lookup table is normalized, so we need to multiply by N
    diag_vmi_final = jnp.where(qi_not_small, f1pr02 * rhofaci, diag_vmi)
    diag_effi_final = jnp.where(qi_not_small, f1pr06, diag_effi)  # units are in m
    diag_di_final = jnp.where(qi_not_small, f1pr15, _F(0.0))
    diag_rhoi_final = jnp.where(qi_not_small, f1pr16, diag_rhoi)

    # note factor of air density below is to convert from m^6/kg to m^6/m^3
    ze_ice = jnp.where(
        qi_not_small,
        jnp.maximum(ze_ice + _F(0.1892) * f1pr13 * nitot * rho, _F(1.0e-22)),
        ze_ice,
    )  # sum contribution from each ice category (note: 0.1892 = 0.176/0.93)

    qv_final = jnp.where(qi_not_small, qv_final, qv_final + qitot)
    th_final = jnp.where(qi_not_small, th_final, th_final - invexn * qitot * xxls * inv_cp)
    qitot_final = jnp.where(qi_not_small, qitot, _F(0.0))
    nitot_final = jnp.where(qi_not_small, nitot, _F(0.0))
    qirim_final = jnp.where(qi_not_small, qirim, _F(0.0))
    birim_final = jnp.where(qi_not_small, birim, _F(0.0))

    # sum ze components and convert to dBZ
    diag_ze_final = _F(10.0) * _log10f((ze_rain + ze_ice) * _F(1.0e18))

    # if qr is very small then set Nr to 0 (needs to be done here after call
    # to ice lookup table because a minimum Nr of nsmall will be set otherwise even if qr=0)
    nr_final = jnp.where(qr_final < qsmall, _F(0.0), nr_final)

    # The final checks run only after sedimentation (l_sedi); otherwise the column
    # keeps its state after the process loop (if not log_hydrometeorsPresent: goto 333).
    final = dict(qc=qc_final, nc=nc_final, qr=qr_final, nr=nr_final, qitot=qitot_final,
                 qirim=qirim_final, nitot=nitot_final, birim=birim_final, qv=qv_final,
                 th=th_final)
    after_processes = dict(qc=qc, nc=nc, qr=qr, nr=nr, qitot=qitot, qirim=qirim, nitot=nitot,
                           birim=birim, qv=qv, th=th)
    state = {name: jnp.where(l_sedi, final[name], after_processes[name]) for name in final}
    diag_effc = jnp.where(l_sedi, diag_effc_final, diag_effc)
    diag_effi = jnp.where(l_sedi, diag_effi_final, diag_effi)
    diag_vmi = jnp.where(l_sedi, diag_vmi_final, diag_vmi)
    diag_di = jnp.where(l_sedi, diag_di_final, diag_di)
    diag_rhoi = jnp.where(l_sedi, diag_rhoi_final, diag_rhoi)
    diag_ze = jnp.where(l_sedi, diag_ze_final, _F(-99.0))

    # ..............................................
    # merge ice categories with similar properties: none for nCat = 1

    # .....................................................

    # 333 continue: a column without hydrometeors or possible nucleation keeps
    # its state from before the process loop
    state = {name: jnp.where(l_column_active, value, state_333[name])
             for name, value in state.items()}
    diag_3d = jnp.where(l_column_active, diag_3d, _F(0.0))

    # calculate 'binary' cloud fraction (0 or 1) (diagnostic  only; used in GEM radiation interface)
    SCF_out = jnp.where(
        (state["qc"] >= qsmall) | (state["qitot"] >= qsmall), _F(1.0), _F(0.0)
    )

    out = dict(state)
    out.update(
        ssat=ssat, prt_liq=prt_liq, prt_sol=prt_sol, diag_ze=diag_ze, diag_effc=diag_effc,
        diag_effi=diag_effi, diag_vmi=diag_vmi, diag_di=diag_di, diag_rhoi=diag_rhoi,
        diag_3d=diag_3d, SCF_out=SCF_out,
    )
    return out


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

    nitot_local has a trailing category axis.

    Returns:
        nitot_local
    """
    total = jnp.sum(nitot_local, axis=-1)
    l_ice = total >= _F(1.0e-20)
    dum = max_total_Ni * inv_rho_local / jnp.where(l_ice, total, _F(1.0))
    nitot_local = jnp.where(
        l_ice[..., None], nitot_local * jnp.minimum(dum, _F(1.0))[..., None], nitot_local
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
