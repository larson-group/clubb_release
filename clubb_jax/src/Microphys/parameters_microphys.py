"""Parameters for microphysical schemes; mirrors parameters_microphys.F90.

Module configuration is initialized on the host before tracing physics kernels.
"""

# Constant parameters: sampled-microphysics feedback modes.
lh_microphys_interactive = 1  # Feed the samples into the microphysics and allow feedback
lh_microphys_non_interactive = 2  # Feed the samples into the microphysics with no feedback
lh_microphys_disabled = 3  # Disable Latin hypercube entirely

# Morrison aerosol options.
morrison_no_aerosol = 0
morrison_power_law = 1
morrison_lognormal = 2

# Module-owned scheme settings, initialized before tracing.
l_cloud_sed = False  # Cloud water sedimentation (K&K/No microphysics)
l_ice_microphys = False  # Compute ice (COAMPS/Morrison)
l_upwind_diff_sed = False  # Use upwind differencing approx for sedimentation (K&K/COAMPS)
l_graupel = False  # Compute graupel (COAMPS/Morrison)
l_hail = False  # Assumption about graupel/hail? (Morrison)
l_seifert_beheng = False  # Use Seifert and Behneng warm drizzle (Morrison)
l_predict_Nc = False  # Predict cloud droplet concentration (Morrison)
l_subgrid_w = True  # Use subgrid w (Morrison)
l_arctic_nucl = False  # Use MPACE observations (Morrison)
l_fix_pgam = False  # Fix pgam (Morrison)
l_in_cloud_Nc_diff = True  # Use in cloud values of Nc for diffusion
l_var_covar_src = False  # Upscaled microphysics sources for predictive variances/covariances

# KK source adjustment normally limits cloud-water depletion at each sample.
# To test convergence to analytic upscaling, disable the per-sample adjustment
# and adjust only the sampled mean instead (source ticket 558).
l_silhs_KK_convergence_adj_mean = False

l_cloud_edge_activation = False  # Activate on cloud edges (Morrison)
l_local_kk = False  # Local drizzle for Khairoutdinov & Kogan microphysics
specify_aerosol = "morrison_lognormal"  # Specify aerosol (Morrison)

# Sampling configuration; the native JAX random key uses the retained seed.
lh_num_samples = 2  # Number of Latin-hypercube samples passed to microphysics
lh_sequence_length = 1  # Number of timesteps before the latin hypercube seq. repeats
lh_seed = 5489  # Seed for native JAX randomness

# Select disabled, interactive, or diagnostic-only sampled microphysics.
lh_microphys_type = 3

# Scheme selection and species sedimentation flags.
microphys_scheme = "none"  # khairoutdinov_kogan, simplified_ice, coamps, etc.
l_hydromet_sed = ()  # Flag to sediment each mean hydrometeor field

# Defaults for the P3 namelist settings below. init_microphys resets the
# settings to these before each namelist read, so a value from one case does
# not carry into the next case run in the same process.
p3_iparam_default = 1
p3_lookup_table_dir_default = "../input/p3_lookup_tables"

# p3_diss_coef_default scales CLUBB's TKE dissipation rate divided by cloud
# fraction to the in-cloud mean eddy dissipation rate for P3's turbulent
# coalescence; 1 gives rico_silhs an in-cloud mean of about 0.01 m^2/s^3.
# p3_dissp2_on_dissm2_default is the variance of the eddy dissipation rate
# divided by its squared mean; 1.72 gives the variance 1 of its logarithm in
# the CAMP2Ex cumulus LES analysis of issue #1359.
p3_diss_coef_default = 1.0  # [-]
p3_dissp2_on_dissm2_default = 1.72  # [-]

# P3 warm-rain scheme for autoconversion and accretion: 1 = Seifert and Beheng (2001),
# 2 = Beheng (1994), 3 = Khairoutdinov and Kogan (2000)
p3_iparam = p3_iparam_default

l_p3_turbcoal = False  # Apply SO16 turbulent coalescence in P3

# With l_p3_turbcoal, the eddy dissipation rate passed to P3 is lognormal
# with mean p3_diss_coef * (wp2 + up2 + vp2)/2 * invrs_tau_zm / cloud_frac
# and variance p3_dissp2_on_dissm2 times its squared mean
p3_diss_coef = p3_diss_coef_default  # Factor on CLUBB's TKE dissipation rate [-]
p3_dissp2_on_dissm2 = p3_dissp2_on_dissm2_default  # Eddy dissipation rate variance / squared mean [-]

# Directory holding the P3 ice lookup table, relative to the run directory
p3_lookup_table_dir = p3_lookup_table_dir_default

# Timing and initial cloud-droplet properties.
microphys_start_time = 0.0  # When to start the microphysics      [s]
Nc0_in_cloud = 1.0e8  # Initial cloud droplet concentration    [num/m^3]
sigma_g = 1.5  # Geometric std. dev. of cloud droplets falling in a stokes regime.
