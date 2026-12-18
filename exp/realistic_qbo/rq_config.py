"""Shared configuration for the realistic-QBO (RQ) experiments (Egger/Reichler follow-up, Plan A).

Realistic continents + ERA topography + bucket hydrology + AMIP climatological SST/sea ice
(Isca's realistic_continents test case) merged with the production MiMA stratosphere of this
fork (T42 L50 uneven sigma, top ~0.25 hPa, RRTM, simple Betts-Miller) and the tabulated-QBO
nudging of damping_driver.f90 (do_tab_qbo with a frozen single-column target).

Every RQ experiment script calls make_experiment() and then run_segments(). Scripts do NOT
compile: the launcher (run_rq_*.sh) compiles once, before srun, into the RQ-only build tree
under GFDL_WORK=$RQ_WORK, so the aquaplanet campaign's build is never touched and concurrent
experiments don't race on one build directory.

Choices to revisit after E0 (see plans/egger_reichler_plan.md in the analysis repo):
  * sponge: 'prod' = production MiMA (trayfric -0.25 d, bottom 12 hPa) vs 'raised'
    (trayfric -0.5 d, bottom 1 hPa); production damps the upper polar vortex (Holton-Tan path).
  * cg_drag: off, or extratropics-only AD99 (Bt_0 = 0 keeps it out of the tropics so it cannot
    interact with the QBO nudging; Bt_sh must be POSITIVE to add stress, cg_drag.f90:381-383).
  * surface: ocean albedo 0.25, land x1.3, 20 m mixed layer (x0.1 over land), ice albedo 0.7,
    land roughness x10 -- the realistic_continents test case values, not the aquaplanet's
    0.205 albedo / 100 m slab (SSTs are prescribed over ocean, so only land sees these).
  * bucket depth 1 m initial / 2 m max (Isca bucket test case; Manabe's default is 0.15 m).
"""
import os

from isca import DiagTable, Experiment, GFDL_BASE, IscaCodeBase, Namelist

NCORES = 32
RC_INPUT = os.path.join(GFDL_BASE, "exp/test_cases/realistic_continents/input")

SPONGES = {
    "prod": {"trayfric": -0.25, "sponge_pbottom": 1200.0},
    "raised": {"trayfric": -0.5, "sponge_pbottom": 100.0},
}

# Extratropical stress matches the MiMA defaults in cg_drag.f90 (Bt_0=0.004, Bt_nh=+0.001,
# Bt_sh=-0.001 -> 0.005 Pa poleward of ~30N, 0.003 Pa poleward of ~30S) but with no tropical source.
CG_DRAG_EXTRATROPICS = {
    "cg_drag_freq": 21600,     # call every 6 h
    "Bt_0": 0.0,               # no tropical/global baseline source
    "Bt_nh": 0.005,            # added for lat > ~30N (tanh at 30, width 5)
    "Bt_sh": 0.003,            # POSITIVE: the SH tanh factor is ~1 in the SH
}


def monthly_diags(diag):
    """Production MiMA monthly diagnostics + land/precip fields."""
    diag.add_file("atmos_monthly", 30, "days", time_units="days")
    for f in ["ps", "ucomp", "vcomp", "temp", "omega", "dt_tg_dynamics", "height",
              "ucomp_vcomp", "vcomp_temp", "vcomp_omega", "ucomp_omega", "ucomp_temp", "omega_temp",
              "ucomp_sq", "vcomp_sq", "temp_sq", "omega_sq", "vor", "div", "pres_full", "pres_half",
              "sphum", "ucomp_sphum", "vcomp_sphum", "omega_sphum", "sphum_sq"]:
        diag.add_field("dynamics", f, time_avg=True)
    for f in ["bk", "pk", "zsurf"]:
        diag.add_field("dynamics", f)
    for f in ["dt_qg_convection", "dt_qg_condensation", "dt_qg_diffusion", "dt_tg_convection",
              "dt_tg_condensation", "dt_tg_diffusion", "rh", "precipitation", "convection_rain",
              "condensation_rain", "bucket_depth"]:
        diag.add_field("atmosphere", f, time_avg=True)
    for f in ["tdt_diss_rdamp", "udt_qbo"]:
        diag.add_field("damping", f, time_avg=True)
    for f in ["tdt_rad", "tdt_sw", "tdt_lw"]:
        diag.add_field("rrtm_radiation", f, time_avg=True)
    diag.add_field("mixed_layer", "t_surf", time_avg=True)


def daily_diags(diag, six_hourly=False):
    """Daily (and optionally 6-hourly u, v) output for LWA / EKE / storm-track analysis."""
    diag.add_file("atmos_daily", 1, "days", time_units="days")
    for f in ["ucomp", "vcomp", "temp", "height", "omega", "ps"]:
        diag.add_field("dynamics", f, time_avg=True, files=["atmos_daily"])
    diag.add_field("atmosphere", "precipitation", time_avg=True, files=["atmos_daily"])
    diag.add_field("mixed_layer", "t_surf", time_avg=True, files=["atmos_daily"])
    if six_hourly:
        diag.add_file("atmos_6h", 6, "hours", time_units="days")
        for f in ["ucomp", "vcomp"]:
            diag.add_field("dynamics", f, time_avg=True, files=["atmos_6h"])


def daily_u_diags(diag):
    """Daily-mean ucomp only (~50 MB/month): enough for SSW counting (u at 10 hPa, 60N) and daily jets."""
    diag.add_file("atmos_daily_u", 1, "days", time_units="days")
    diag.add_field("dynamics", "ucomp", time_avg=True, files=["atmos_daily_u"])


def make_experiment(name, qbo="C", qbo_scale=1.0, sponge="raised", cg_drag=False,
                    daily=False, six_hourly=False, daily_u=False, convection="SIMPLE_BETTS_MILLER"):
    cb = IscaCodeBase.from_directory(GFDL_BASE)
    # RQ_TAG (e.g. "_debug") keeps debug/test segments out of the production experiment dirs
    exp = Experiment(name + os.environ.get("RQ_TAG", ""), codebase=cb)
    qbo_file = f"qbo_rq_{qbo}.txt"
    exp.inputfiles = [
        os.path.join(GFDL_BASE, "input/land_masks/era_land_t42.nc"),
        os.path.join(GFDL_BASE, "input/rrtm_input_files/ozone_1990.nc"),
        os.path.join(RC_INPUT, "sst_clim_amip.nc"),
        os.path.join(RC_INPUT, "siconc_clim_amip.nc"),
        os.path.join(GFDL_BASE, "input", qbo_file),
    ]

    diag = DiagTable()
    monthly_diags(diag)
    if daily or six_hourly:
        daily_diags(diag, six_hourly=six_hourly)
    elif daily_u:
        daily_u_diags(diag)
    if cg_drag:
        diag.add_field("cg_drag", "gwfu_cgwd", time_avg=True, files=["atmos_monthly"])
    exp.diag_table = diag

    nml = {
        "main_nml": {"days": 30, "hours": 0, "minutes": 0, "seconds": 0, "dt_atmos": 600,
                     "current_date": [1, 1, 1, 0, 0, 0], "calendar": "thirty_day"},
        "idealized_moist_phys_nml": {
            "two_stream_gray": False, "do_rrtm_radiation": True, "convection_scheme": convection,
            "do_damping": True, "turb": True, "mixed_layer_bc": True, "do_virtual": False,
            "do_simple": True,
            "roughness_mom": 2.0e-4, "roughness_heat": 2.0e-4, "roughness_moist": 2.0e-4,
            "land_option": "input", "land_file_name": "INPUT/era_land_t42.nc",
            "land_roughness_prefactor": 10.0,
            "bucket": True, "init_bucket_depth_land": 1.0, "max_bucket_depth_land": 2.0,
        },
        "vert_turb_driver_nml": {"do_mellor_yamada": False, "do_diffusivity": True,
                                 "do_simple": True, "constant_gust": 0.0, "use_tau": False},
        "diffusivity_nml": {"do_entrain": False, "do_simple": True},
        "surface_flux_nml": {"use_virtual_temp": False, "do_simple": True, "old_dtaudv": True,
                             "land_humidity_prefactor": 0.7},
        "atmosphere_nml": {"idealized_moist_model": True},
        "mixed_layer_nml": {
            "tconst": 285.0, "prescribe_initial_dist": True, "evaporation": True, "delta_T": 0.0,
            "depth": 20.0, "albedo_value": 0.25,
            "land_option": "input", "land_h_capacity_prefactor": 0.1, "land_albedo_prefactor": 1.3,
            "update_albedo_from_ice": True, "ice_albedo_value": 0.7,
            "ice_concentration_threshold": 0.5,
            "do_qflux": False, "do_read_sst": True, "do_sc_sst": True,
            "sst_file": "sst_clim_amip", "specify_sst_over_ocean_only": True,
        },
        "qe_moist_convection_nml": {"rhbm": 0.7, "Tmin": 160.0, "Tmax": 350.0},
        "betts_miller_nml": {"rhbm": 0.7, "do_simp": False, "do_shallower": True},
        "lscale_cond_nml": {"do_simple": True, "do_evap": True},
        "sat_vapor_pres_nml": {"do_simple": True},
        "damping_driver_nml": {
            "do_rayleigh": True, **SPONGES[sponge], "do_conserve_energy": True,
            "do_ewa_htg": False, "do_sin_qbo": True, "do_tab_qbo": True,
            "qbo_table_file": f"INPUT/{qbo_file}", "qbo_tab_scale": qbo_scale,
            "do_cg_drag": cg_drag,
        },
        "rrtm_radiation_nml": {"solr_cnst": 1360, "dt_rad": 7200, "do_read_ozone": True,
                               "ozone_file": "ozone_1990"},
        "diag_manager_nml": {"mix_snapshot_average_fields": False},
        "fms_nml": {"domains_stack_size": 600000},
        "fms_io_nml": {"threading_write": "single", "fileset_write": "single"},
        "spectral_dynamics_nml": {
            "damping_order": 4, "water_correction_limit": 200.0e2, "reference_sea_level_press": 1.0e5,
            "num_levels": 50, "valid_range_t": [100.0, 800.0], "initial_sphum": [2.0e-6],
            "vert_coord_option": "uneven_sigma", "robert_coeff": 0.03,
            "scale_heights": 6.0, "surf_res": 0.1, "exponent": 2.5,
            "ocean_topog_smoothing": 0.8,
        },
        "spectral_init_cond_nml": {"topog_file_name": "era_land_t42.nc", "topography_option": "input"},
    }
    if cg_drag:
        nml["cg_drag_nml"] = dict(CG_DRAG_EXTRATROPICS)
    exp.namelist = Namelist(nml)
    return exp


def run_segments(exp, nseg_default):
    """Cold start, then 30-day segments; RQ_NSEG overrides the length (e.g. 2 for a debug job).
    With overwrite_data=False, completed run{N} dirs are skipped, so resubmission resumes."""
    nseg = int(os.environ.get("RQ_NSEG", nseg_default))
    exp.clear_rundir()
    exp.run(1, use_restart=False, num_cores=NCORES)
    for i in range(2, nseg + 1):
        exp.run(i, num_cores=NCORES)


# ------------------------------------------------------------------ E1 control + E2 branches
# Settings for E1 and every branch; branches must use the same settings as the control they start
# from. Chosen from E0 (2026-12-15): the production sponge (e0a) has no NH polar vortex; the raised
# sponge without GWD (e0b, e0d) blows up in month 8 (SH vortex runaway); raised sponge + extratropical
# GWD (e0c) is stable, with a realistic DJF Pacific jet and stationary waves vs ERA5 (z300 eddy
# pattern corr 0.86, amplitude ratio 1.01).
E1_SETTINGS = {"sponge": "raised", "cg_drag": True}
E1_MEMBERS = 4
E1_YEARS = 27          # per member; the first E1_DISCARD years are spin-up
E1_DISCARD = 2


def e1_name(member):
    return f"rq_e1_m{member}"


E1_ARCHIVE = "/N/project/pfec_staten/isca_data"     # no-purge copy of E1 (archived 2026-12-18)


def e1_restart(member, segment):
    """E1 restart written after `segment` 30-day segments (res{N} = state at the start of month N+1).
    Uses the scratch copy, falling back to the /N/project archive once scratch has purged it."""
    f = os.path.join("restarts", "res%04d.tar.gz" % segment)
    scratch = os.path.join(os.environ["GFDL_DATA"], e1_name(member), f)
    return scratch if os.path.isfile(scratch) else os.path.join(E1_ARCHIVE, e1_name(member), f)


def branch_segment(year, month):
    """E1 restart segment whose end date is day 1 of `month` in model year `year` (both 1-based,
    360-day calendar, E1 starts 0001-01-01): Aug 1 of year Y -> 12*(Y-1)+7."""
    return 12 * (year - 1) + (month - 1)
