"""Advance CLUBB fields and statistics through a requested range of timesteps.

advance_clubb_to_end(state, ...) runs the normal host-owned time loop, mirroring
src/clubb_driver.F90: prescribe forcings, advance the closure, apply microphysics,
advance radiation, then finalize sampled statistics and print progress.

For reverse-mode loss gradients, pass a case-owned checkpoint_cache. The same
loop then checkpoints each numerical timestep, retaining its input state and
recomputing intermediates during backpropagation. Scheduling, stats reporting
and other host output stay outside replay. This requires negative debug and
enabled in-memory statistics. Ordinary and forward-mode runs omit the cache.
"""

import jax
import jax.numpy as jnp
import numpy as np

from clubb_jax.src.CLUBB_core.advance_clubb_core_module import advance_clubb_core
from clubb_jax.src.CLUBB_core.advance_helper_module import calculate_thlp2_rad
from clubb_jax.src.CLUBB_core.calc_pressure import calculate_thvm
from clubb_jax.src.CLUBB_core.stats_netcdf import JaxStats
from clubb_jax.src.CLUBB_core.error_code import clubb_at_least_debug_level
from clubb_jax.src.CLUBB_core.code_timer_module import timer_start, timer_stop, timer_guard
from clubb_jax.src.Benchmark_cases.prescribe_forcings import prescribe_forcings
from clubb_jax.src.Radiation.radiation_module import advance_clubb_radiation


def _err_code_summary(err_info) -> str:
    """Format the per-column error status for a host-side exception."""
    if err_info is None:
        return "err_info=None"
    return f"err_code={err_info.err_code}"


@timer_guard
def advance_clubb_to_end(
    state: dict, l_stdout: bool = True, l_suppress_stats: bool = False,
    itime_start: int | None = None, itime_end: int | None = None,
    max_steps: int | None = None, *, checkpoint_cache: dict | None = None,
):
    """Run the CLUBB time loop.

    For JAX differentiation, initialize with debug=-1 and pass l_stdout=False.
    Set the statistics configuration before tracing the driver.
    The source l_suppress_stats option disables sampling for this advance
    without changing the initialized stats configuration. max_steps is the
    existing JAX-only iteration cap; source optional arguments precede it.
    JAX adaptation: a supplied case-owned checkpoint_cache enables one-timestep
    reverse replay without changing host scheduling or reporting.
    """

    if checkpoint_cache is not None and (
        clubb_at_least_debug_level(0) or not state['l_stats']
        or l_suppress_stats or state['stats_output_path']
    ):
        raise ValueError('Checkpointed loss runs require debug=-1 and enabled in-memory statistics')

    timer_start("advance_clubb_to_end")
    dt_main = state['dt_main']
    dt_rad = state['dt_rad']
    time_initial = state['time_initial']
    ifinal = state['ifinal']
    # If l_suppress_stats is true, turn off stats, otherwise use the stats setting.
    l_stats = state['l_stats'] and not l_suppress_stats

    rad_interval = int(dt_rad / dt_main)

    # Source optional bounds select successive loss windows without resetting
    # the model. The state dictionary replaces Fortran's driver globals.
    loop_iinit = state.get('iinit', 1)
    loop_ifinal = ifinal
    if itime_start is not None:
        loop_iinit = itime_start
    if itime_end is not None:
        loop_ifinal = itime_end
    if max_steps is not None:
        loop_ifinal = min(loop_ifinal, loop_iinit + max_steps - 1)

    for itime in range(loop_iinit, loop_ifinal + 1):
        # JAX profiling adaptation: identify model steps for XProf's step analysis.
        timer_start("timestep", step_num=itime)
        time_current = time_initial + (itime - 1) * dt_main

        # ── Stats: begin timestep ───────────────────────────────────────
        # Begin stats collection and initialize JAX stats banks for core updates.
        if l_stats:
            timer_start("stats_begin_timestep_api")
            stats_writer = state['stats_writer']
            l_sample, l_last_sample = stats_writer.begin_timestep(itime - 1)
            jax_stats = state.get('_jax_stats')
            if jax_stats is None:
                jax_stats = JaxStats.from_layout(
                    stats_writer.get_jax_layout(),
                    ncol=state['ngrdcol'],
                )
            state['_jax_stats'] = jax_stats.begin_timestep(
                l_sample=l_sample,
                l_reset_accumulators=stats_writer.l_reset,
            )
            timer_stop("stats_begin_timestep_api")
        elif state['l_stats']:
            # Source suppression leaves the configured stats state intact.
            # Keep its banks but disable updates, so a later unsuppressed window
            # can resume sampling without losing the registry or accumulations.
            jax_stats = state.get('_jax_stats')
            if jax_stats is None:
                jax_stats = JaxStats.from_layout(
                    state['stats_writer'].get_jax_layout(),
                    ncol=state['ngrdcol'],
                )
            state['_jax_stats'] = jax_stats.begin_timestep(
                l_sample=False,
                l_reset_accumulators=False,
            )
            l_sample = False
            l_last_sample = False
        else:
            state['_jax_stats'] = JaxStats.empty(
                l_sample=False,
                names=(),
                ncol=state['ngrdcol'],
                max_nlev=max(state['nzm'], state['nzt'], 1),
            )
            l_sample = False
            l_last_sample = False

        l_rad_itime = (itime % rad_interval == 0) or (itime == 1)
        if checkpoint_cache is None:
            _advance_timestep(state, itime, time_current, l_sample, l_rad_itime)
        else:
            _checkpoint_timestep(state, itime, time_current, l_sample, l_rad_itime, checkpoint_cache)

        # ── Stats: end timestep ─────────────────────────────────────────
        if l_last_sample:
            timer_start("stats_end_timestep_api")
            # Finalize a sampled stats timestep through the F2PY-free writer.
            # ``time_current`` is the start of the model step.  The output timestamp
            # is the end of this step, not the end of the potentially multi-step
            # sampling interval (clubb_driver.F90, d4fbf466f).
            stats_time = float(time_current + state['dt_main'])
            state['_jax_stats'] = state['stats_writer'].end_timestep(
                stats_time,
                jax_stats=state['_jax_stats'],
            )
            timer_stop("stats_end_timestep_api")

        # ── Update time ─────────────────────────────────────────────────
        time_current = time_initial + itime * dt_main
        if l_stdout:
            print(f"iteration: {itime:8d} / {ifinal:8d}"
                  f" -- time = {time_current:10.1f} / {state['time_final']:10.1f}", flush=True)
        timer_stop("timestep")

    timer_stop("advance_clubb_to_end")


def _checkpoint_timestep(state, itime, time_current, l_sample, l_rad_itime, cache):
    """Replay one pure numerical step while leaving host work in the normal loop.

    JAX adaptation: split array-valued state from host resources and cache a
    checkpointed callable per case, radiation flag and pytree layout. Sampling
    remains a runtime boolean so window boundaries reuse the same callable.
    The callable reuses existing jitted physics kernels; the host loop is not
    globally jitted, so no compiler CSE barrier is needed here.
    """
    def numerical_state(values):
        """Select numerical pytrees, keeping host resources and lookup tables outside AD."""
        result = {}
        for name, value in values.items():
            if name in {'_initial_state', '_loss_stats_snapshots', 'l_sample'}:
                continue
            leaves = jax.tree.leaves(value)
            if (any(isinstance(leaf, (jax.Array, jax.core.Tracer, np.ndarray)) for leaf in leaves)
                    and all(isinstance(leaf, (jax.Array, jax.core.Tracer, np.ndarray,
                                             int, float, complex, bool)) for leaf in leaves)):
                result[name] = value
        return result

    dynamic = numerical_state(state)
    key = (l_rad_itime, jax.tree.structure(dynamic))
    if key not in cache:
        static = {name: value for name, value in state.items()
                  if name not in dynamic
                  and name not in {'_initial_state', '_loss_stats_snapshots', 'l_sample'}}

        def advance_step(dynamic, step, time, l_sample):
            """Return numerical state after one timestep, without host reporting."""
            local = dict(static, **dynamic)
            _advance_timestep(local, step, time, l_sample, l_rad_itime)
            return numerical_state(local)

        cache[key] = jax.checkpoint(advance_step, prevent_cse=False)
    state.update(cache[key](dynamic, jnp.asarray(itime, dtype=jnp.int32),
                           jnp.asarray(time_current), jnp.asarray(l_sample)))
    state['l_sample'] = l_sample


def _advance_timestep(state, itime, time_current, l_sample, l_rad_itime):
    """Update physical fields and sampled statistics for one prepared timestep.

    Inputs: driver state, absolute one-based step, its start time [s], and the
    runtime sampling and static radiation flags. Update state in place. Host
    scheduling and completed-window reporting belong to the calling time loop.
    This extraction lets checkpoint replay use the same forcing/core/microphysics/radiation order
    as advance_clubb_to_end, without replaying host output.
    """
    # ── Compute thvm ────────────────────────────────────────────────
    # Update virtual potential temperature diagnostic.
    state['thvm'] = calculate_thvm(
        nzt=state['nzt'],
        ngrdcol=state['ngrdcol'],
        thlm=state['thlm'],
        rtm=state['rtm'],
        rcm=state['rcm'],
        exner=state['exner'],
        thv_ds_zt=state['thv_ds_zt'],
    )

    # ── Prescribe forcings (case-specific) ──────────────────────────
    timer_start("prescribe_forcings")
    _prescribe_forcings(state, time_current)
    timer_stop("prescribe_forcings")

    # ── Add radiation tendency to forcing ─────────────────────────────────
    state['rtm_forcing'] = state['rtm_forcing'] + state['rcm_mc'] + state['rvm_mc']
    state['thlm_forcing'] = state['thlm_forcing'] + state['thlm_mc'] + state['radht']
    state['wprtp_forcing'] = state['wprtp_forcing'] + state['wprtp_mc']
    state['wpthlp_forcing'] = state['wpthlp_forcing'] + state['wpthlp_mc']
    state['rtp2_forcing'] = state['rtp2_forcing'] + state['rtp2_mc']
    state['thlp2_forcing'] = state['thlp2_forcing'] + state['thlp2_mc']
    state['rtpthlp_forcing'] = state['rtpthlp_forcing'] + state['rtpthlp_mc']

    # ── Radiation contribution to thlp2 ─────────────────────────────
    # Apply radiation contribution to thlp2 forcing when enabled.
    if state['l_calc_thlp2_rad']:
        timer_start("calculate_thlp2_rad_api")
        state['thlp2_forcing'] = calculate_thlp2_rad(
            state['ngrdcol'],
            state['nzm'],
            state['nzt'],
            state['gr'],
            state['rcm'],
            state['thlprcp'],
            state['radht'],
            state['clubb_params'],
            state['thlp2_forcing'],
        )
        timer_stop("calculate_thlp2_rad_api")

    # ── Advance CLUBB core ──────────────────────────────────────────
    state['l_sample'] = l_sample
    timer_start("advance_clubb_core_api")
    _advance_clubb_core(state)
    timer_stop("advance_clubb_core_api")

    # ── Radiation ───────────────────────────────────────────────────
    _advance_microphysics(state, itime, time_current, l_rad_itime)

    timer_start("advance_clubb_radiation")
    _advance_radiation(state=state, time_current=time_current, l_rad_itime=l_rad_itime)
    timer_stop("advance_clubb_radiation")

    if clubb_at_least_debug_level(0) and state['err_info'].is_fatal():
        raise RuntimeError(
            "Fatal error in radiation; "
            f"{_err_code_summary(state['err_info'])}"
        )


def _prescribe_forcings(state: dict, time_current):
    """Apply case-specific forcings using the JAX translated routine."""
    (
        state['_jax_stats'],
        state['rtm'], state['wm_zm'], state['wm_zt'],
        state['ug'], state['vg'], state['um_ref'], state['vm_ref'],
        state['thlm_forcing'], state['rtm_forcing'], state['um_forcing'],
        state['vm_forcing'], state['wprtp_forcing'], state['wpthlp_forcing'],
        state['rtp2_forcing'], state['thlp2_forcing'], state['rtpthlp_forcing'],
        state['wpsclrp'], state['sclrm_forcing'], state['edsclrm_forcing'],
        state['wpthlp_sfc'], state['wprtp_sfc'],
        state['upwp_sfc'], state['vpwp_sfc'],
        state['T_sfc'], state['p_sfc'], state['sens_ht'], state['latent_ht'],
        state['wpsclrp_sfc'], state['wpedsclrp_sfc'], state['err_info'],
    ) = prescribe_forcings(
        state['gr'], state['nzm'], state['nzt'], state['ngrdcol'],
        state['sclr_dim'], state['edsclr_dim'], state['sclr_idx'],
        state['flags'].l_do_expldiff_rtm_thlm,
        state['runtype'], state['sfctype'],
        jnp.asarray(time_current), state['time_initial'], state['dt_main'],
        state['um'], state['vm'], state['thlm'],
        state['p_in_Pa'], state['exner'], state['rho'],
        state['rho_zm'], state['thvm'],
        state['veg_T_in_K'],
        state['l_modify_bc_for_cnvg_test'],
        state['flags'].saturation_formula,
        state['_jax_stats'],
        state['rtm'], state['wm_zm'], state['wm_zt'],
        state['ug'], state['vg'], state['um_ref'], state['vm_ref'],
        state['thlm_forcing'], state['rtm_forcing'], state['um_forcing'],
        state['vm_forcing'], state['wprtp_forcing'], state['wpthlp_forcing'],
        state['rtp2_forcing'], state['thlp2_forcing'], state['rtpthlp_forcing'],
        state['wpsclrp'], state['sclrm_forcing'], state['edsclrm_forcing'],
        state['wpthlp_sfc'], state['wprtp_sfc'],
        state['upwp_sfc'], state['vpwp_sfc'],
        state['T_sfc'], state['p_sfc'], state['sens_ht'], state['latent_ht'],
        state['wpsclrp_sfc'], state['wpedsclrp_sfc'], state['err_info'],
    )


def _advance_clubb_core(state: dict):
    """Advance the CLUBB core using the JAX translated core."""
    core_kwargs = dict(
        gr=state['gr'],
        nzm=state['nzm'],
        nzt=state['nzt'],
        ngrdcol=state['ngrdcol'],
        l_implemented=False,
        dt=state['dt_main'],
        fcor=state['fcor'],
        fcor_y=state['fcor_y'],
        sfc_elevation=state['sfc_elevation'],
        hydromet_dim=state['hydromet_dim'],
        sclr_dim=state['sclr_dim'],
        sclr_tol=state['sclr_tol'],
        edsclr_dim=state['edsclr_dim'],
        sclr_idx=state['sclr_idx'],
        thlm_forcing=state['thlm_forcing'],
        rtm_forcing=state['rtm_forcing'],
        um_forcing=state['um_forcing'],
        vm_forcing=state['vm_forcing'],
        sclrm_forcing=state['sclrm_forcing'],
        edsclrm_forcing=state['edsclrm_forcing'],
        wprtp_forcing=state['wprtp_forcing'],
        wpthlp_forcing=state['wpthlp_forcing'],
        rtp2_forcing=state['rtp2_forcing'],
        thlp2_forcing=state['thlp2_forcing'],
        rtpthlp_forcing=state['rtpthlp_forcing'],
        wm_zm=state['wm_zm'],
        wm_zt=state['wm_zt'],
        wpthlp_sfc=state['wpthlp_sfc'],
        wprtp_sfc=state['wprtp_sfc'],
        upwp_sfc=state['upwp_sfc'],
        vpwp_sfc=state['vpwp_sfc'],
        p_sfc=state['p_sfc'],
        wpsclrp_sfc=state['wpsclrp_sfc'],
        wpedsclrp_sfc=state['wpedsclrp_sfc'],
        upwp_sfc_pert=state['upwp_sfc_pert'],
        vpwp_sfc_pert=state['vpwp_sfc_pert'],
        rtm_ref=state['rtm_ref'],
        thlm_ref=state['thlm_ref'],
        um_ref=state['um_ref'],
        vm_ref=state['vm_ref'],
        ug=state['ug'],
        vg=state['vg'],
        p_in_Pa=state['p_in_Pa'],
        rho_zm=state['rho_zm'],
        rho=state['rho'],
        exner=state['exner'],
        rho_ds_zm=state['rho_ds_zm'],
        rho_ds_zt=state['rho_ds_zt'],
        invrs_rho_ds_zm=state['invrs_rho_ds_zm'],
        invrs_rho_ds_zt=state['invrs_rho_ds_zt'],
        thv_ds_zm=state['thv_ds_zm'],
        thv_ds_zt=state['thv_ds_zt'],
        l_mix_rat_hm=state['l_mix_rat_hm'],
        rfrzm=state['rfrzm'],
        wphydrometp=state['wphydrometp'],
        wp2hmp=state['wp2hmp'],
        rtphmp_zt=state['rtphmp_zt'],
        thlphmp_zt=state['thlphmp_zt'],
        host_dx=state['host_dx'],
        host_dy=state['host_dy'],
        clubb_params=state['clubb_params'],
        nu_vert_res_dep=state['nu_vert_res_dep'],
        lmin=state['lmin'],
        mixt_frac_max_mag=state['mixt_frac_max_mag'],
        t0=state['T0'],
        ts_nudge=state['ts_nudge'],
        rtm_min=state['rtm_min'],
        rtm_nudge_max_altitude=state['rtm_nudge_max_altitude'],
        clubb_config_flags=state['flags'],
        stats=state['_jax_stats'],
        um=state['um'],
        vm=state['vm'],
        upwp=state['upwp'],
        vpwp=state['vpwp'],
        up2=state['up2'],
        vp2=state['vp2'],
        up3=state['up3'],
        vp3=state['vp3'],
        thlm=state['thlm'],
        rtm=state['rtm'],
        wprtp=state['wprtp'],
        wpthlp=state['wpthlp'],
        wp2=state['wp2'],
        wp3=state['wp3'],
        rtp2=state['rtp2'],
        rtp3=state['rtp3'],
        thlp2=state['thlp2'],
        thlp3=state['thlp3'],
        rtpthlp=state['rtpthlp'],
        sclrm=state['sclrm'],
        sclrp2=state['sclrp2'],
        sclrp3=state['sclrp3'],
        sclrprtp=state['sclrprtp'],
        sclrpthlp=state['sclrpthlp'],
        wpsclrp=state['wpsclrp'],
        edsclrm=state['edsclrm'],
        rcm=state['rcm'],
        cloud_frac=state['cloud_frac'],
        wpthvp=state['wpthvp'],
        wp2thvp=state['wp2thvp'],
        wp2up=state['wp2up'],
        rtpthvp=state['rtpthvp'],
        thlpthvp=state['thlpthvp'],
        sclrpthvp=state['sclrpthvp'],
        wp2rtp=state['wp2rtp'],
        wp2thlp=state['wp2thlp'],
        uprcp=state['uprcp'],
        vprcp=state['vprcp'],
        rc_coef_zm=state['rc_coef_zm'],
        wp4=state['wp4'],
        wpup2=state['wpup2'],
        wpvp2=state['wpvp2'],
        wp2up2=state['wp2up2'],
        wp2vp2=state['wp2vp2'],
        ice_supersat_frac=state['ice_supersat_frac'],
        um_pert=state['um_pert'],
        vm_pert=state['vm_pert'],
        upwp_pert=state['upwp_pert'],
        vpwp_pert=state['vpwp_pert'],
        pdf_params=state['pdf_params'],
        pdf_params_zm=state['pdf_params_zm'],
        pdf_implicit_coefs_terms=state['pdf_implicit_coefs_terms'],
        err_info=state['err_info'],
    )
    result = advance_clubb_core(**core_kwargs)
    if result is None:
        raise RuntimeError(
            "advance_clubb_core returned without outputs; "
            f"{_err_code_summary(state.get('err_info'))}"
        )

    (
        state['um'],
        state['vm'],
        state['up3'],
        state['vp3'],
        state['thlm'],
        state['rtm'],
        state['rtp3'],
        state['thlp3'],
        state['wp3'],
        state['upwp'],
        state['vpwp'],
        state['up2'],
        state['vp2'],
        state['wprtp'],
        state['wpthlp'],
        state['rtp2'],
        state['thlp2'],
        state['rtpthlp'],
        state['wp2'],
        state['sclrm'],
        state['sclrp3'],
        state['wpsclrp'],
        state['sclrp2'],
        state['sclrprtp'],
        state['sclrpthlp'],
        state['p_in_Pa'],
        state['exner'],
        state['rcm'],
        state['cloud_frac'],
        state['wp2thvp'],
        state['wp2up'],
        state['wpthvp'],
        state['rtpthvp'],
        state['thlpthvp'],
        state['sclrpthvp'],
        state['wp2rtp'],
        state['wp2thlp'],
        state['wpup2'],
        state['wpvp2'],
        state['ice_supersat_frac'],
        state['uprcp'],
        state['vprcp'],
        state['rc_coef_zm'],
        state['wp4'],
        state['wp2up2'],
        state['wp2vp2'],
        state['um_pert'],
        state['vm_pert'],
        state['upwp_pert'],
        state['vpwp_pert'],
        state['edsclrm'],
        state['pdf_params'],
        state['pdf_params_zm'],
        state['pdf_implicit_coefs_terms'],
        state['err_info'],
        state['rcm_in_layer'],
        state['cloud_cover'],
        state['w_up_in_cloud'],
        state['w_down_in_cloud'],
        state['cloudy_updraft_frac'],
        state['cloudy_downdraft_frac'],
        state['wprcp_out'],
        state['invrs_tau_zm'],
        state['Kh_zt'],
        state['Kh_zm'],
        state['thlprcp'],
        state['Lscale'],
        state['_sigma_sqd_w'],
        state['_rc_coef'],
        state['_rcp2_zt'],
        state['_wprtp2'],
        state['_wpthlp2'],
        state['_wprtpthlp'],
        state['_wp2rcp'],
        state['_rtprcp'],
        state['_rcp2'],
        state['_skw_velocity'],
        state['_cloud_frac_zm'],
        state['_ice_supersat_frac_zm'],
        state['_rtm_zm'],
        state['_thlm_zm'],
        state['_rcm_zm'],
        state['_rcm_supersat_adj'],
        state['_wp2sclrp'],
        state['_wpsclrp2'],
        state['_sclrprcp'],
        state['_wpsclrprtp'],
        state['_wpsclrpthlp'],
        state['_jax_stats'],
    ) = result
    # Preserve the scheduler's host boolean outside tracing; checkpoint replay
    # carries the same value as a runtime leaf. This avoids host scalar reads.
    state['_jax_stats'] = state['_jax_stats'].begin_timestep(
        l_sample=state['l_sample'], l_reset_accumulators=False,
    )
    # Host inspection/raising is disabled at debug=-1, as in core routines.
    if clubb_at_least_debug_level(0) and state['err_info'].is_fatal():
        nonfinite = []
        for name, value in state.items():
            if not hasattr(value, "dtype"):
                continue
            array = np.asarray(value)
            if array.dtype.kind in "fc" and not np.isfinite(array).all():
                nonfinite.append(
                    f"{name}(nan={int(np.isnan(array).sum())},inf={int(np.isinf(array).sum())})"
                )
        message = (
            "advance_clubb_core returned fatal err_info; "
            f"{_err_code_summary(state['err_info'])}"
        )
        if nonfinite:
            message += "; nonfinite=" + ", ".join(nonfinite)
        print(message)
        raise RuntimeError(message)


def _advance_radiation(
    state: dict,
    time_current: float,
    l_rad_itime: bool,
):
    """Advance radiation through the Fortran-named functional JAX driver.

    The source owns radiation arrays in ``radiation_variables_module``. The
    JAX port passes and unpacks those explicit functional values in source
    ownership order after the source argument list.
    """
    (
        state['_jax_stats'], state['err_info'],
        state['deep_soil_T_in_K'], state['sfc_soil_T_in_K'], state['veg_T_in_K'],
        state['radht'], state['Frad'],
        state['Frad_SW_up'], state['Frad_LW_up'],
        state['Frad_SW_down'], state['Frad_LW_down'],
        state['radht_SW'], state['radht_LW'], state['Frad_SW'], state['Frad_LW'],
    ) = advance_clubb_radiation(
        state['gr'], state['ngrdcol'], state['hydromet_dim'], 0, 0,
        l_rad_itime, state['dt_main'], state['day'], state['month'], state['year'],
        state['lat_vals'], state['lon_vals'], jnp.asarray(time_current), state['time_initial'],
        state['rho'], state['rho_zm'], state['p_in_Pa'], state['exner'],
        state['wpthlp_sfc'], state['wprtp_sfc'], state['p_sfc'],
        state['cloud_frac'], state['ice_supersat_frac'],
        state['thlm'], state['rtm'], state['rcm'],
        state['X_nl_all_levs'], state['lh_rt_clipped'], state['lh_thl_clipped'], state['lh_rc_clipped'],
        state['lh_sample_point_weights'], state['hydromet'], state['hm_metadata'],
        state['_jax_stats'], state['err_info'],
        state['deep_soil_T_in_K'], state['sfc_soil_T_in_K'], state['veg_T_in_K'],
        state['radht'], state['Frad'],
        state['Frad_SW_up'], state['Frad_LW_up'], state['Frad_SW_down'], state['Frad_LW_down'],
        state['radht_SW'], state['radht_LW'], state['Frad_SW'], state['Frad_LW'],
        state['radiation_parameters'],
    )


# The standalone dict boundary mirrors the existing radiation adapter. Physics
# routines use explicit Fortran arguments and functional state/stats returns.
from clubb_jax.src.Microphys.pdf_hydromet_microphys_wrapper import pdf_hydromet_microphys_prep
from clubb_jax.src.Microphys.microphys_driver import calc_microphys_scheme_tendcies
from clubb_jax.src.Microphys.advance_microphys_module import advance_microphys
from clubb_jax.src.Microphys.cloud_sed_module import cloud_drop_sed


def _advance_microphysics(state, itime, time_current, l_rad_itime):
    """Apply the prepared microphysics interfaces and return their state updates.

    Case initialization owns configuration, metadata and storage. This host boundary sequences PDF
    preparation, scheme tendencies and transport, checking fatal status between the compiled
    kernels.
    """
    gr = state["gr"]
    if state["microphys_scheme"] != "none":
        # Set PDF parameters/mixed moments, then generate and clip samples.
        timer_start("pdf_hydromet_microphys_prep")
        # SILHS weights ignore this flag because l_calc_weights_all_levs is False.
        l_rad_itime = False
        (
            state["_jax_stats"],
            state["err_info"],
            state["hydrometp2"],
            state["mu_x_1_n"],
            state["mu_x_2_n"],
            state["sigma_x_1_n"],
            state["sigma_x_2_n"],
            state["corr_array_1_n"],
            state["corr_array_2_n"],
            state["corr_cholesky_mtx_1"],
            state["corr_cholesky_mtx_2"],
            state["precip_fracs"],
            state["rtphmp_zt"],
            state["thlphmp_zt"],
            state["wp2hmp"],
            state["X_nl_all_levs"],
            state["X_mixt_comp_all_levs"],
            state["lh_sample_point_weights"],
            state["lh_rt_clipped"],
            state["lh_thl_clipped"],
            state["lh_rc_clipped"],
            state["lh_rv_clipped"],
            state["lh_Nc_clipped"],
            state["hydromet_pdf_params"],
            state["sampling_state"],
        ) = pdf_hydromet_microphys_prep(
            gr, gr.ngrdcol, state["pdf_dim"], state["hydromet_dim"],                 # In
            itime, state["vert_decorr_coef"],                                        # In
            state["Nc_in_cloud"], state["cloud_frac"], state["ice_supersat_frac"],   # In
            state["rho_ds_zt"], state["Lscale"], state["Kh_zm"], state["hydromet"],  # In
            state["wphydrometp"],                                                    # In
            state["corr_array_n_cloud"], state["corr_array_n_below"],                # In
            state["hm_metadata"], state["pdf_params"], state["clubb_params"],        # In
            state["flags"], state["silhs_config_flags"],                             # In
            l_rad_itime,                                                             # In
            state["_jax_stats"],                                                     # InOut
            state["err_info"],                                                       # InOut
            state["precip_fracs"],                                                   # InOut
            state["sampling_state"],                                                 # InOut
        )
        timer_stop("pdf_hydromet_microphys_prep")
        # Error check after pdf_hydromet_microphys_prep
        if clubb_at_least_debug_level(0) and state["err_info"].is_fatal():
            raise RuntimeError(
                "Fatal error after pdf_hydromet_microphys_prep; "
                + _err_code_summary(state["err_info"])
            )
        # Startup gate is the only time-dependent microphysics branch: pass its
        # two static states so time progression does not recompile each step.
        from clubb_jax.src.Microphys import parameters_microphys

        micro_time = (
            parameters_microphys.microphys_start_time
            if time_current >= parameters_microphys.microphys_start_time
            else parameters_microphys.microphys_start_time - 1.0
        )
        timer_start("calc_microphys_scheme_tendcies")
        (
            state["_jax_stats"],
            state["Nccnm"],
            state["hydromet_mc"],
            state["Ncm_mc"],
            state["rcm_mc"],
            state["rvm_mc"],
            state["thlm_mc"],
            state["hydromet_vel_zt"],
            state["hydromet_vel_covar_zt_impc"],
            state["hydromet_vel_covar_zt_expc"],
            state["wprtp_mc"],
            state["wpthlp_mc"],
            state["rtp2_mc"],
            state["thlp2_mc"],
            state["rtpthlp_mc"],
            Skw_zm_smooth,
            l_microphys_error,
        ) = calc_microphys_scheme_tendcies(
            gr, gr.ngrdcol, itime, state["dt_main"], micro_time,                              # In
            state["pdf_dim"], state["hydromet_dim"], state["runtype"],                        # In
            state["thlm"], state["p_in_Pa"], state["exner"], state["rho"],                    # In
            state["rho_zm"], state["rtm"],                                                    # In
            state["rcm"], state["cloud_frac"], state["wm_zt"], state["wm_zm"], state["wp2"],  # In
            state["wp3"],                                                                     # In
            state["up2"], state["vp2"], state["invrs_tau_zm"],                                # In
            state["clubb_params"],                                                            # In
            state["hydromet"], state["Nc_in_cloud"],                                          # In
            state["hm_metadata"],                                                             # In
            state["pdf_params"], state["hydromet_pdf_params"],                                # In
            state["precip_fracs"],                                                            # In
            state["X_nl_all_levs"], state["X_mixt_comp_all_levs"],                            # In
            state["lh_sample_point_weights"],                                                 # In
            state["mu_x_1_n"], state["mu_x_2_n"],                                             # In
            state["sigma_x_1_n"], state["sigma_x_2_n"],                                       # In
            state["corr_array_1_n"], state["corr_array_2_n"],                                 # In
            state["lh_rt_clipped"], state["lh_thl_clipped"],                                  # In
            state["lh_rc_clipped"], state["lh_rv_clipped"],                                   # In
            state["lh_Nc_clipped"],                                                           # In
            state["silhs_config_flags"].l_lh_importance_sampling,                             # In
            state["silhs_config_flags"].l_lh_instant_var_covar_src,                           # In
            state["silhs_config_flags"].l_lh_deterministic_test,                              # In
            state["saturation_formula"],                                                      # In
            state["_jax_stats"],                                                              # InOut
            state["Nccnm"],                                                                   # InOut
        )
        timer_stop("calc_microphys_scheme_tendcies")
        # Source diagnostic ERROR STOPs become per-column compiled status.
        state["err_info"] = state["err_info"].set_fatal(l_microphys_error)
        if clubb_at_least_debug_level(0) and state["err_info"].is_fatal():
            raise RuntimeError(
                "Fatal error in calc_microphys_scheme_tendcies: SILHS Kessler diagnostics"
                + _err_code_summary(state["err_info"])
            )
        timer_start("advance_microphys")
        (
            state["_jax_stats"],
            state["hydromet"],
            state["hydromet_vel_zt"],
            state["hydrometp2"],
            state["K_hm"],
            state["Ncm"],
            state["Nc_in_cloud"],
            state["rvm_mc"],
            state["thlm_mc"],
            state["err_info"],
            state["wphydrometp"],
            state["wpNcp"],
        ) = advance_microphys(
            gr, gr.ngrdcol, state["dt_main"], micro_time,                        # In
            state["hydromet_dim"], state["hm_metadata"],                         # In
            state["wm_zt"], state["wp2"],                                        # In
            state["exner"], state["rho"], state["rho_zm"], state["rcm"],         # In
            state["cloud_frac"], state["Kh_zm"], Skw_zm_smooth,                  # In
            state["rho_ds_zm"], state["rho_ds_zt"], state["invrs_rho_ds_zt"],    # In
            state["hydromet_mc"], state["Ncm_mc"], state["Lscale"],              # In
            state["hydromet_vel_covar_zt_impc"],                                 # In
            state["hydromet_vel_covar_zt_expc"],                                 # In
            state["clubb_params"], state["nu_vert_res_dep"],                     # In
            state["flags"].tridiag_solve_method,                                 # In
            state["flags"].fill_holes_type,                                      # In
            state["flags"].l_upwind_xm_ma,                                       # In
            state["_jax_stats"],                                                 # InOut
            state["hydromet"], state["hydromet_vel_zt"], state["hydrometp2"],    # InOut
            state["K_hm"], state["Ncm"], state["Nc_in_cloud"], state["rvm_mc"],  # InOut
            state["thlm_mc"], state["err_info"],                                 # InOut
        )
        timer_stop("advance_microphys")
        if clubb_at_least_debug_level(0) and state["err_info"].is_fatal():
            from clubb_jax.src.Microphys.advance_microphys_module import write_adv_micro_errors

            write_adv_micro_errors(
                gr, gr.ngrdcol, state["dt_main"], time_current, state["hydromet_dim"],  # In
                state["wm_zt"], state["wp2"],                                           # In
                state["exner"], state["rho"], state["rho_zm"], state["rcm"],            # In
                state["cloud_frac"], state["Kh_zm"], Skw_zm_smooth,                     # In
                state["rho_ds_zm"], state["rho_ds_zt"],                                 # In
                state["invrs_rho_ds_zt"],                                               # In
                state["hydromet_mc"], state["Ncm_mc"], state["Lscale"],                 # In
                state["hydromet_vel_covar_zt_impc"],                                    # In
                state["hydromet_vel_covar_zt_expc"],                                    # In
                state["clubb_params"], state["nu_vert_res_dep"],                        # In
                state["flags"].l_upwind_xm_ma,                                          # In
                state["hydromet"], state["hydromet_vel_zt"],                            # In
                state["hydrometp2"], state["K_hm"], state["Ncm"],                       # In
                state["Nc_in_cloud"], state["rvm_mc"], state["thlm_mc"],                # In
                state["wphydrometp"], state["wpNcp"], state["err_info"],                # In
            )
            raise RuntimeError(
                "Fatal error in advance_microphys; " + _err_code_summary(state["err_info"])
            )
    else:
        if state["l_cloud_sed"]:
            state["Ncm"] = state["Nc_in_cloud"] * state["cloud_frac"]
            timer_start("cloud_drop_sed")
            state["_jax_stats"], state["rcm_mc"], state["thlm_mc"] = cloud_drop_sed(
                gr, gr.ngrdcol, state["rcm"], state["Ncm"],                       # In
                state["rho_zm"], state["rho"], state["exner"], state["sigma_g"],  # In
                state["_jax_stats"], jnp.zeros_like(state["rcm"]),                # InOut
                jnp.zeros_like(state["rcm"]),                                     # InOut
            )
            timer_stop("cloud_drop_sed")
        state["Ncm"] = state["Nc_in_cloud"] * state["cloud_frac"]
        state["_jax_stats"] = state["_jax_stats"].update("Ncm", state["Ncm"])
        state["_jax_stats"] = state["_jax_stats"].update("Nc_in_cloud", state["Nc_in_cloud"])
    state["_jax_stats"] = state["_jax_stats"].update("rvm_mc", state["rvm_mc"])
    state["_jax_stats"] = state["_jax_stats"].update("rcm_mc", state["rcm_mc"])
    state["_jax_stats"] = state["_jax_stats"].update("rtm_mc", state["rvm_mc"] + state["rcm_mc"])
    state["_jax_stats"] = state["_jax_stats"].update("thlm_mc", state["thlm_mc"])
    state["_jax_stats"] = state["_jax_stats"].update("wprtp_mc", state["wprtp_mc"])
    state["_jax_stats"] = state["_jax_stats"].update("wpthlp_mc", state["wpthlp_mc"])
    state["_jax_stats"] = state["_jax_stats"].update("rtp2_mc", state["rtp2_mc"])
    state["_jax_stats"] = state["_jax_stats"].update("thlp2_mc", state["thlp2_mc"])
    state["_jax_stats"] = state["_jax_stats"].update("rtpthlp_mc", state["rtpthlp_mc"])
