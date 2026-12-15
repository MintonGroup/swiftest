"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

The settings of the SyMBA-LIPAD integrator (``integrator="lipad"``), a reimplementation of LIPAD, the Lagrangian
Integrator for Planetary Accretion and Dynamics of Levison, Duncan & Thommes (2012, AJ 144, 119).

Each setting is one ``LIPAD_*`` key of the parameter file. The table below gives, for each keyword argument of
:meth:`swiftest.Simulation.set_lipad`, its key and its type. Values are in the simulation's units unless noted.
"""

from __future__ import annotations

from typing import Any

from .io import _str2bool

#: Keyword argument of ``set_lipad`` -> (parameter-file key, type, description)
LIPAD_SETTINGS: dict[str, tuple[str, type, str]] = {
    "gmembryo": ("LIPAD_GMEMBRYO", float, "G*mass at or above which a body is a full embryo (default 100 GMTINY)"),
    "density_ps": ("LIPAD_DENSITY_PS", float, "Bulk density of the planetesimals of tracers (default 3000 kg/m^3)"),
    "radius_ps_init": (
        "LIPAD_RADIUS_PS_INIT",
        float,
        "Planetesimal radius of tracers given no size of their own (default: one planetesimal per tracer)",
    ),
    "radius_frag_min": ("LIPAD_RADIUS_FRAG_MIN", float, "Smallest fragment radius; smaller planetesimals are dust (default 1 m)"),
    "radius_dust": ("LIPAD_RADIUS_DUST", float, "Planetesimal radius of dust tracers (default 30 micron)"),
    "nstat_ratio": ("LIPAD_NSTAT_RATIO", int, "N-body steps per statistical step (default 3)"),
    "nbin_r": ("LIPAD_NBIN_R", int, "Radial bins of the disk field (default 1000)"),
    "nbin_s": ("LIPAD_NBIN_S", int, "Size bins of the disk field (default 30)"),
    "rmin_disk": ("LIPAD_RMIN_DISK", float, "Inner edge of the disk field (default 0.5 AU)"),
    "rmax_disk": ("LIPAD_RMAX_DISK", float, "Outer edge of the disk field (default 60 AU)"),
    "isolation_ch": ("LIPAD_ISOLATION_CH", float, "Isolation spacing, in mutual Hill radii"),
    "dynfric_ntracer_min": (
        "LIPAD_DYNFRIC_NTRACER_MIN",
        int,
        "Fewest tracers a size bin needs in an annulus to exert dynamical friction on sub-embryos (default 3)",
    ),
    "isolation_nbin": (
        "LIPAD_ISOLATION_NBIN",
        int,
        "Odd number of annuli, centered on each, over which the isolation criterion counts planetesimals (default 5)",
    ),
    "qstar_q0": ("LIPAD_QSTAR_Q0", float, "Strength coefficient of Q*_D (specific energy); give with qstar_alpha"),
    "qstar_alpha": ("LIPAD_QSTAR_ALPHA", float, "Strength exponent of Q*_D; give with qstar_q0"),
    "qstar_b": ("LIPAD_QSTAR_B", float, "Gravity coefficient of Q*_D (specific energy per density); give with qstar_beta"),
    "qstar_beta": ("LIPAD_QSTAR_BETA", float, "Gravity exponent of Q*_D; give with qstar_b"),
    "qstar_radius_ref": ("LIPAD_QSTAR_RADIUS_REF", float, "Reference radius of the Q*_D power laws (default 1 cm)"),
    "collisional_damping": ("LIPAD_COLLISIONAL_DAMPING", bool, "Collisional damping between tracers (default on)"),
    "viscous_stirring": ("LIPAD_VISCOUS_STIRRING", bool, "Viscous stirring of tracers (default on)"),
    "dynamical_friction": ("LIPAD_DYNAMICAL_FRICTION", bool, "Dynamical friction from tracers (default on)"),
    "fragmentation": ("LIPAD_FRAGMENTATION", bool, "Fragmentation and accretion in tracer collisions (default on)"),
    "rng_key": (
        "LIPAD_RNG_KEY",
        str,
        "Two integers separated by a comma, the key of the random number generator; set from SEED when a run starts and kept in restart files",
    ),
    "frag_tail": (
        "LIPAD_FRAG_TAIL",
        bool,
        "Erosion by the unresolved fragments below the smallest size bin (LIPAD's lctail; default on)",
    ),
    "type1": ("LIPAD_TYPE1", bool, "Type I migration and damping of eccentricity and inclination by the gas disk (default off)"),
    "type1_ca": ("LIPAD_TYPE1_CA", float, "Efficiency of Type I migration relative to Tanaka et al. (2002) (default 1)"),
    "type1_ce": ("LIPAD_TYPE1_CE", float, "Efficiency of Type I damping relative to Tanaka & Ward (2004) (default 1)"),
    "type1_edge_width": (
        "LIPAD_TYPE1_EDGE_WIDTH",
        float,
        "Width of the band inside gas_rin where Type I migration is outward (default 0)",
    ),
    "type1_ca_edge": ("LIPAD_TYPE1_CA_EDGE", float, "Efficiency of the outward Type I migration in that band (default 0)"),
    "type1_gmmin": ("LIPAD_TYPE1_GMMIN", float, "Type I acts on bodies with G*mass above this; tracers count one planetesimal"),
    "type1_gmmax": ("LIPAD_TYPE1_GMMAX", float, "Type I acts on bodies with G*mass at most this"),
    "type1_rhill_off": (
        "LIPAD_TYPE1_RHILL_OFF",
        float,
        "Type I is off within this many Hill radii of an embryo or sub-embryo (default 0)",
    ),
    "gaps": ("LIPAD_GAPS", bool, "Let embryos and sub-embryos open gaps in the gas disk (default off)"),
    "gaps_alpha": ("LIPAD_GAPS_ALPHA", float, "Viscosity parameter alpha used by the gap-opening criterion; required with gaps"),
    "gaps_repulsive": (
        "LIPAD_GAPS_REPULSIVE",
        bool,
        "Reverse the gas pressure gradient just outside each gap, trapping drifting solids (default off)",
    ),
    "gaps_edamp": (
        "LIPAD_GAPS_EDAMP",
        bool,
        "Keep Type I damping, but not migration, in a gap; if off there is no Type I in a gap (default on)",
    ),
    "self_gravity": (
        "LIPAD_SELF_GRAVITY",
        bool,
        "Radial self-gravity of the tracer disk on tracers and sub-embryos, by the particle-mesh method (default off)",
    ),
    "self_gravity_nphi": (
        "LIPAD_SELF_GRAVITY_NPHI",
        int,
        "Cells around a ring in the particle-mesh Green's function; 0 makes them as wide as the annuli are in ln r (default 0)",
    ),
    "gas_density0": ("LIPAD_GAS_DENSITY0", float, "Midplane gas density at gas_r_ref; zero for no gas disk (default 0)"),
    "gas_density_index": ("LIPAD_GAS_DENSITY_INDEX", float, "Midplane density power-law index (default 2.75)"),
    "gas_scale_height0": ("LIPAD_GAS_SCALE_HEIGHT0", float, "Gas scale height at gas_r_ref (default 0.047 AU)"),
    "gas_flare": ("LIPAD_GAS_FLARE", float, "Flaring index of the scale height (default 1.25)"),
    "gas_r_ref": ("LIPAD_GAS_R_REF", float, "Reference radius of the gas power laws (default 1 AU)"),
    "gas_rin": ("LIPAD_GAS_RIN", float, "Inner edge of the gas disk (default 0)"),
    "gas_rout": ("LIPAD_GAS_ROUT", float, "Outer edge of the gas disk (default unbounded)"),
    "gas_tdecay": ("LIPAD_GAS_TDECAY", float, "e-folding time of the gas density; zero for none"),
    "gas_t_shutoff": ("LIPAD_GAS_T_SHUTOFF", float, "Start of a linear ramp of the gas density to zero; give with gas_dt_shutoff"),
    "gas_dt_shutoff": ("LIPAD_GAS_DT_SHUTOFF", float, "Duration of the ramp of the gas density to zero; give with gas_t_shutoff"),
    "gas_gamma": ("LIPAD_GAS_GAMMA", float, "Adiabatic index of the gas (default 1.4)"),
    "gas_drag": ("LIPAD_GAS_DRAG", bool, "Aerodynamic drag when there is a gas disk (default on)"),
    "drag_ts_split": (
        "LIPAD_DRAG_TS_SPLIT",
        float,
        "Stopping time, in statistical steps, above which drag acts in the statistical step (default 10)",
    ),
    "drag_ts_terminal": (
        "LIPAD_DRAG_TS_TERMINAL",
        float,
        "Stopping time, in N-body steps, below which bodies move at their terminal velocity (default 0.03)",
    ),
    "short_tstop": (
        "LIPAD_SHORT_TSTOP",
        bool,
        "Treat size bins whose planetesimals have short stopping times as moving with the gas, at their drift velocity, "
        "in the collision and friction operators (LIPAD's ltstop; default off; needs a gas disk)",
    ),
    "taus_cut": (
        "LIPAD_TAUS_CUT",
        float,
        "Largest mean Stokes number Omega t_s of a size bin that moves with the gas (LIPAD's tauscut; default 1)",
    ),
    "bondi": (
        "LIPAD_BONDI",
        bool,
        "Let embryos and sub-embryos capture pebbles at the gas-assisted (Bondi) radius when it exceeds the geometric "
        "one (LIPAD's lbondi; default off; turns short_tstop on)",
    ),
    "turbulence": (
        "LIPAD_TURBULENCE",
        bool,
        "Turbulent velocity kicks on tracers with a stopping time in the gas (LIPAD's lturb; default off; turns "
        "short_tstop on, and needs turb_shear or turb_alpha)",
    ),
    "turb_shear": (
        "LIPAD_TURB_SHEAR",
        bool,
        "Turbulence from the shear of a settled particle layer (LIPAD's lturbs; default off)",
    ),
    "turb_density_ratio": (
        "LIPAD_TURB_DENSITY_RATIO",
        float,
        "Midplane solid-to-gas density ratio the shear turbulence maintains (LIPAD's rdenturb; no default)",
    ),
    "turb_taus_max": (
        "LIPAD_TURB_TAUS_MAX",
        float,
        "Largest mean Stokes number of the size bins that drive the shear turbulence (LIPAD's tausumax; default 1)",
    ),
    "turb_cut": (
        "LIPAD_TURB_CUT",
        bool,
        "No shear turbulence where the midplane solid-to-gas ratio already reaches turb_density_ratio (LIPAD's ltcut; default off)",
    ),
    "turb_stog_max": (
        "LIPAD_TURB_STOG_MAX",
        float,
        "No shear turbulence where the solid-to-gas surface density ratio exceeds this (LIPAD's stogmax; default no limit)",
    ),
    "turb_factor": (
        "LIPAD_TURB_FACTOR",
        float,
        "Scale factor of the shear turbulence (LIPAD's turbfac; default 1; 1/sqrt(6) reproduces LIPAD, whose layers settle "
        "about sqrt(6) thinner than its target)",
    ),
    "turb_alpha": (
        "LIPAD_TURB_ALPHA",
        float,
        "Alpha of the turbulent diffusion coefficient alpha c_s H (LIPAD's alphat; default 0, none)",
    ),
    "bondi_radius_min": (
        "LIPAD_BONDI_RADIUS_MIN",
        float,
        "With bondi, smallest planetesimal radius of a tracer that captures smaller planetesimals at the Bondi radius "
        "(LIPAD's rbondmin; default off)",
    ),
    "radius_collide_min": (
        "LIPAD_RADIUS_COLLIDE_MIN",
        float,
        "Planetesimals smaller than this neither damp nor fragment in collisions but grow by sweeping up smaller ones, "
        "and their size bins do not stir (LIPAD's rcmin; default 0)",
    ),
    "pebble_growth": (
        "LIPAD_PEBBLE_GROWTH",
        bool,
        "Planetesimals below radius_collide_min grow by sweeping up smaller ones (LIPAD's lpgrow; default on)",
    ),
    "pebble_friction": (
        "LIPAD_PEBBLE_FRICTION",
        bool,
        "Size bins below radius_collide_min exert dynamical friction on larger tracers (LIPAD's ldyfrict; default on)",
    ),
    "dust": ("LIPAD_DUST", str, '"DYNAMIC" to follow dust tracers, or "DISCARD" to remove them as LIPAD does'),
    "collision_kernel": (
        "LIPAD_COLLISION_KERNEL",
        str,
        '"PHYSICAL" (default), or "PRODUCT" for the test kernel A_ij = gamma (m_i/m0)(m_j/m0) of Wetherill (1990)',
    ),
    "kernel_gamma": ("LIPAD_KERNEL_GAMMA", float, "Rate coefficient gamma of the PRODUCT kernel, per unit time"),
    "kernel_mass0": ("LIPAD_KERNEL_MASS0", float, "Mass unit m0 of the PRODUCT kernel"),
    "migration": ("LIPAD_MIGRATION", bool, "Planetesimal-driven migration of sub-embryos (LIPAD's lmigr; default on)"),
    "migration_dt": (
        "LIPAD_MIGRATION_DT",
        float,
        "Time between evaluations of the sub-embryo migration rates (LIPAD's dtmigr; default 25 y)",
    ),
    "migration_nhill": (
        "LIPAD_MIGRATION_NHILL",
        float,
        "Encounter size, in Hill radii of the sub-embryo, for its migration (LIPAD's ArnldK; default 7)",
    ),
    "migration_navg": (
        "LIPAD_MIGRATION_NAVG",
        int,
        "Number of evaluations the migration rate is averaged over, at most 50 (LIPAD's nde; default 15)",
    ),
    "dust_accretion": (
        "LIPAD_DUST_ACCRETION",
        bool,
        "Pebbles below radius_collide_min sweep up dust from a reservoir seeded by the tracers of gen_file still to come, "
        "and tracers that double their mass are split (LIPAD's lpgrowd; default off)",
    ),
    "dust_scale_ratio": (
        "LIPAD_DUST_SCALE_RATIO",
        float,
        "Scale height of the dust over that of the gas (LIPAD's hdtog; default 1)",
    ),
    "dust_split_sigma_a": (
        "LIPAD_DUST_SPLIT_SIGMA_A",
        float,
        "Relative spread of the semimajor axes of the copies a tracer is split into (LIPAD's fsigmxfer; default 0)",
    ),
    "mass_transfer": (
        "LIPAD_MASS_TRANSFER",
        bool,
        "Tracers whose planetesimals grow by sweeping up planetesimals at least two size bins smaller turn tracers of "
        "those bins into copies of their size, so that the accreted mass leaves them (LIPAD's lmxfer; default False, "
        "True in LIPAD's production runs)",
    ),
    "mass_transfer_sigma_a": (
        "LIPAD_MASS_TRANSFER_SIGMA_A",
        float,
        "If positive, a tracer turned by mass transfer also moves to the orbit of the tracer it copies, with its "
        "semimajor axis spread by this fraction (rms) (LIPAD's fsigmxfer; default 0)",
    ),
    "mass_transfer_widen": (
        "LIPAD_MASS_TRANSFER_WIDEN",
        int,
        "Annuli by which the search for tracers to turn by mass transfer is widened on each side when the growing "
        "tracer's orbit holds none (LIPAD's imxferda; default 0)",
    ),
    "gen_file": (
        "LIPAD_GEN_FILE",
        str,
        "File, relative to the simulation directory, of tracers to add during the run: one line per tracer with its time, "
        "planetesimal radius, and heliocentric position and velocity, in system units (LIPAD's lgen; default none)",
    ),
    "gen_mass": (
        "LIPAD_GEN_MASS",
        float,
        "Mass of a generated tracer (default that of the last tracer of the initial conditions); kept in restart files",
    ),
    "gen_next": (
        "LIPAD_GEN_NEXT",
        int,
        "Index of the next entry of gen_file; set by the code and kept in restart files",
    ),
    "migration_tnext": (
        "LIPAD_MIGRATION_TNEXT",
        float,
        "Time of the next evaluation of the migration rates; set when a run starts and kept in restart files",
    ),
    "embryo_fragmentation": (
        "LIPAD_EMBRYO_FRAGMENTATION",
        bool,
        "Let collisions of embryos and sub-embryos, with each other and with tracers, bounce or fragment instead of always "
        "merging (LIPAD's lemfrag; default off; needs collision_model='merge')",
    ),
    "emfrag_gmmax": (
        "LIPAD_EMFRAG_GMMAX",
        float,
        "G*mass above which a body always merges in a collision (LIPAD's mmaxfrac; default G * 1e-3 solar masses)",
    ),
    "emfrag_rhill": (
        "LIPAD_EMFRAG_RHILL",
        float,
        "A bound colliding pair closer than this fraction of the mutual Hill radius always merges (LIPAD's rhfrac; default 0.1)",
    ),
    "emfrag_restitution_n": (
        "LIPAD_EMFRAG_RESTITUTION_N",
        float,
        "Coefficient of restitution of a bounce along the line of centers (LIPAD's coefrest(1); default 1)",
    ),
    "emfrag_restitution_t": (
        "LIPAD_EMFRAG_RESTITUTION_T",
        float,
        "Coefficient of restitution of a bounce across the line of centers (LIPAD's coefrest(2); default 1)",
    ),
    "emfrag_generate": (
        "LIPAD_EMFRAG_GENERATE",
        bool,
        "Turn the mass ejected in a collision into new tracers; if off, the impactor carries it away (LIPAD's lemgenfrag; "
        "default on)",
    ),
    "emfrag_vfrag": (
        "LIPAD_EMFRAG_VFRAG",
        float,
        "Dispersion of the velocities of generated tracers, in units of the circular speed (LIPAD's fvfrag; default 0)",
    ),
}

#: Parameter-file key -> keyword argument of ``set_lipad``
LIPAD_KEYS: dict[str, str] = {key: arg for arg, (key, _, _) in LIPAD_SETTINGS.items()}

_DUST_VALUES = ("DYNAMIC", "DISCARD")
_KERNEL_VALUES = ("PHYSICAL", "PRODUCT")


def coerce_lipad_value(arg: str, value: Any) -> Any:
    """
    Converts a value of a LIPAD setting, given in Python or read as text from a parameter file, to its type.

    Parameters
    ----------
    arg : str
        Keyword argument of ``set_lipad`` (a key of :data:`LIPAD_SETTINGS`)
    value : Any
        The value

    Returns
    -------
    The value as a float, int, or bool; a str for the rest, in upper case for the settings that take one of a set of
    words, and as given for a file name
    """
    key, kind, _ = LIPAD_SETTINGS[arg]
    if kind is bool:
        return _str2bool(value) if isinstance(value, str) else bool(value)
    if kind is int:
        return int(float(value)) if isinstance(value, str) else int(value)
    if kind is float:
        return float(str(value).replace("d", "e").replace("D", "E")) if isinstance(value, str) else float(value)
    text = str(value).strip()
    if arg not in ("dust", "collision_kernel"):
        return text
    text = text.upper()
    if arg == "dust" and text not in _DUST_VALUES:
        raise ValueError(f"{key} must be one of {', '.join(_DUST_VALUES)}, not {value!r}")
    if arg == "collision_kernel" and text not in _KERNEL_VALUES:
        raise ValueError(f"{key} must be one of {', '.join(_KERNEL_VALUES)}, not {value!r}")
    return text
