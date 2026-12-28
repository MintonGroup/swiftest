"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

from __future__ import annotations

import datetime
import random
import time
import warnings
from collections.abc import Callable
from typing import TYPE_CHECKING, Any

import numpy as np

from . import _log, _warn, constants
from .physical_properties import epoch_jd_tdb, get_catalogue_state, get_physical_properties

if TYPE_CHECKING:
    from astroquery.jplhorizons import HorizonsClass

# HTTP status codes from JPL/Horizons that indicate a temporary condition worth retrying. Horizons answers concurrent
# requests from the same client with 503 Service Temporarily Unavailable.
_HORIZONS_TRANSIENT_STATUS = {429, 500, 502, 503, 504}
_HORIZONS_MAX_ATTEMPTS = 6


def _horizons_class() -> type:
    """
    Return astroquery's ``Horizons`` class, or raise ``ImportError`` saying how to install it.
    """
    try:
        from astroquery.jplhorizons import Horizons
    except ImportError as exc:
        raise ImportError(
            "Querying JPL Horizons needs astroquery, which is not installed. Install it with "
            "`pip install swiftest[horizons]` (or `pip install astroquery`)."
        ) from exc
    return Horizons


def _is_transient_horizons_error(err: Exception) -> bool:
    """
    Return True if an exception raised by a JPL/Horizons query is a temporary network or service condition.
    """
    import requests  # part of the horizons extra, already imported by astroquery

    if isinstance(err, (requests.exceptions.ConnectionError, requests.exceptions.Timeout)):
        return True
    if isinstance(err, requests.exceptions.HTTPError):
        return err.response is not None and err.response.status_code in _HORIZONS_TRANSIENT_STATUS
    return False


def _horizons_request(method: Callable[..., Any], *args: Any, **kwargs: Any) -> Any:
    """
    Call a JPL/Horizons query method, retrying transient failures with exponential backoff.

    Errors that are not transient are raised immediately. Transient errors are raised once the retries are exhausted, so
    that a network or service outage is not mistaken for a body that does not exist in Horizons.
    """
    for attempt in range(1, _HORIZONS_MAX_ATTEMPTS + 1):
        try:
            return method(*args, **kwargs)
        except Exception as err:
            if attempt == _HORIZONS_MAX_ATTEMPTS or not _is_transient_horizons_error(err):
                raise
            time.sleep(min(30.0, 2.0**attempt) * random.uniform(0.5, 1.5))  # noqa: S311
    return None  # unreachable


def _horizons_vectors(jpl: HorizonsClass) -> Any:
    """
    Return the table of a Horizons vectors query, reusing the object's last answer when that was a vectors query.

    astroquery keeps the last table of a synchronous query in ``jpl.table`` and its response in ``jpl.last_response``.
    """
    if getattr(jpl, "query_type", None) == "vectors" and getattr(jpl, "table", None) is not None:
        return jpl.table
    return _horizons_request(jpl.vectors)


def _is_sun_identifier(body_id: Any) -> bool:
    """Return True if ``body_id`` identifies the Sun (``'Sun'``, ``'0'``, ``0``, or ``'10'``)."""
    candidate = body_id[0] if isinstance(body_id, list) and len(body_id) == 1 else body_id
    if isinstance(candidate, (int, np.integer)):
        return int(candidate) in (0, 10)
    if isinstance(candidate, str):
        return candidate.strip().lower() in ("sun", "0", "10")
    return False


def _retired_fallback(horizons_physical_fallback: bool | None) -> None:
    if horizons_physical_fallback is not None:
        _warn.warn(
            "horizons_physical_fallback is retired and ignored: physical properties come only from Swiftest's catalogue. "
            "Set the mass, radius and spin of a body outside it yourself, for instance with modify_body.",
            FutureWarning,
        )


def get_solar_system_body_mass_rotation(
    id: str | int | list[str | int],
    jpl: HorizonsClass | None = None,
    ephemerides_start_date: str = constants.MINTON_BCL,
    verbose: bool = False,
    *,
    horizons_physical_fallback: bool | None = None,
    **kwargs: Any,
) -> dict[str, Any]:
    """
    Return the catalogue's GM, mass, mean radius, and ecliptic spin in SI units; None (and no spin) for a body outside
    the catalogue.

    ``jpl``, ``verbose``, ``horizons_physical_fallback`` and ``kwargs`` are ignored: the physical properties come only
    from the catalogue.
    """
    _retired_fallback(horizons_physical_fallback)
    identifier = (id[0] if id else None) if isinstance(id, list) else id
    entry = get_physical_properties("Sun" if _is_sun_identifier(identifier) else identifier) if identifier is not None else None
    epoch = ephemerides_start_date or constants.MINTON_BCL
    if entry is not None:
        return {"Gmass": entry.gm, "mass": entry.mass, "radius": entry.mean_radius, "rot": entry.rotation_vector(epoch)}
    return {"Gmass": None, "mass": None, "radius": None, "rot": np.zeros(3)}


def horizons_query(
    id: str | int,
    ephemerides_start_date: str,
    exclude_spacecraft: bool = True,
    verbose: bool = False,
    vectors_only: bool = False,
    **kwargs: Any,
) -> tuple[HorizonsClass | None, list[Any] | None, list[Any] | None]:
    """
    Queries JPL/Horizons for a body matching the id.

    If one is found, a HorizonsClass object is returned for it. If the id matches more than one body, the first match
    is used with a warning that lists the others. If Horizons knows no such body, None is returned. Other failures
    (network errors, keyword typos, unexpected answers) raise.

    Parameters
    ----------
    id : string
        A string identifying which body is requested from JPL/Horizons
    ephemerides_start_date : string
        Epoch of the ephemerides in TDB: a date (YYYY-MM-DD) or a date and time (YYYY-MM-DDTHH:MM:SS.ffffff).
    exclude_spacecraft: bool (optional) - Default True
        Indicate whether spacecraft ids should be exluded from the alternate id list
    verbose: bool (optional) - Default False
        Indicate whether to print messages about the query or not

    Returns
    -------
    jpl : HorizonsClass | None
        An astroquery.jplhorizons HorizonsClass object. Or None if no match was found.
    altid : string list | None
        A list of alternate ids if more than one object matches the list
    """

    def get_altid(errstr: str, exclude_spacecraft: bool = True) -> tuple[list[str], list[str]]:
        """
        Parse the candidates listed in Horizons' answer to an ambiguous name.

        Parameters
        ----------
        errstr : string
            The error message returned from the Horizons query
        exclude_spacecraft: bool (optional) - Default True
            Leave out spacecraft, whose Horizons ids are negative

        Returns
        -------
        altid: list of str
            The ids of the matching bodies, possibly empty
        altname: list of str
            Their names
        """
        altid: list[str] = []
        altname: list[str] = []
        if "ID" not in errstr:
            return altid, altname
        for line in errstr.split("ID", 1)[1].split("\n")[2:]:
            fields = line.strip().split(" ")
            if not fields[0] or set(fields[0]) <= {"-"}:
                continue
            ident = fields[0]
            try:
                spacecraft = int(ident) < 0
            except ValueError:
                spacecraft = False  # a designation such as "2000 AB": not a spacecraft
            if exclude_spacecraft and spacecraft:
                continue
            altid.append(ident)
            altname.append(" ".join(fields[1:]).strip().split("  ")[0])
        return altid, altname

    # Horizons date time internal variables
    Horizons = _horizons_class()

    epochs: dict[str, str] | float
    if len(ephemerides_start_date) == 10:
        tstart = datetime.date.fromisoformat(ephemerides_start_date)
        tend = tstart + datetime.timedelta(days=1)
        epochs = {"start": ephemerides_start_date, "stop": tend.isoformat(), "step": "1d"}
    else:  # An epoch with a time of day, as a Julian date (in TDB, the time scale of Horizons vector tables)
        epochs = epoch_jd_tdb(ephemerides_start_date)

    # Construction errors (such as a misspelled keyword) and network or parse failures propagate. Only Horizons' own
    # answers "unknown target" and "ambiguous target name" are handled here.
    jpl = Horizons(id=id, location="@sun", epochs=epochs, **kwargs)
    try:
        _ = _horizons_request(jpl.vectors if vectors_only else jpl.ephemerides)
        altid = [str(id)]
        altname = [jpl.table["targetname"][0]]
    except ValueError as e:
        message = str(e)
        if message.startswith("Unknown target"):
            return None, None, None
        if not message.startswith("Ambiguous target name"):
            raise
        altid, altname = get_altid(message, exclude_spacecraft=exclude_spacecraft)
        if not altid:
            return None, None, None
        exact = [k for k, n in enumerate(altname) if n.strip().lower() == str(id).strip().lower()]
        if len(exact) == 1:
            # "Titan" also matches Titania: a candidate named exactly as asked is the one meant
            k = exact[0]
            altid = [altid[k]] + altid[:k] + altid[k + 1 :]
            altname = [altname[k]] + altname[:k] + altname[k + 1 :]
        else:
            choices = ", ".join(f"{n} ({i})" for i, n in zip(altid, altname, strict=True))
            warnings.warn(
                f"{id!r} matches more than one body in JPL/Horizons: {choices}. Using {altname[0]} ({altid[0]}); pass "
                "ephemeris_id to choose another.",
                stacklevel=2,
            )
        jpl = Horizons(id=altid[0], location="@sun", epochs=epochs, **kwargs)
        _ = _horizons_request(jpl.vectors if vectors_only else jpl.ephemerides)
    _log.info(f"Found matching body: {altname[0]} ({altid[0]})", verbose)

    return jpl, altid, altname


def get_solar_system_body(
    name: str,
    ephemeris_id: str | None = None,
    ephemerides_start_date: str = constants.MINTON_BCL,
    central_body_name: str = "Sun",
    verbose: bool = True,
    *,
    gravity_model: str = "j2j4",
    horizons_physical_fallback: bool | None = None,
    include_moons: bool | None = None,
    source: str = "horizons",
    kernels: Any = None,
    body_frame: str | None = None,
    **kwargs: Any,
) -> dict | None:
    """
    Return one Solar System body's initial state and physical properties.

    At the default epoch (MBCL), a body in Swiftest's catalogue, relative to a central body in the catalogue, gets its
    state from the catalogue without querying JPL Horizons. Any other epoch or body is queried from Horizons, for its
    state only. The physical properties come only from the catalogue: a body outside it has none, and is added as a test
    particle unless they are set.

    Parameters
    ----------
    name : str
        Name used for the returned body. Also identifies the target when
        ``ephemeris_id`` is omitted.
    ephemeris_id : str or int, optional
        Horizons target identifier. An explicit target is passed through when
        ``include_moons=None``. The boolean modes resolve cataloged primary
        and system IDs to the representation selected by ``include_moons``.
    ephemerides_start_date : string
        Epoch of the ephemerides in TDB: a date (YYYY-MM-DD) or a date and time (YYYY-MM-DDTHH:MM:SS.ffffff). Default
        is constants.MINTON_BCL
    central_body_name : string
        Origin for the relative position and velocity. The boolean modes use the
        physical center of this origin. Defaults to the Sun.
    verbose : bool
        Indicates whether to print messages about the query or not. Default is True
    gravity_model : {"j2j4", "shtools"}, default "j2j4"
        Representation for the catalog's zonal gravity coefficients.
    horizons_physical_fallback : bool, optional
        Retired and ignored, with a warning.
    include_moons : bool or None, default None
        ``True`` selects a cataloged system barycenter, combined GM, and
        effective spin-precession moments where available. ``False`` selects
        the physical center, individual GM, and physical figure. ``None``
        preserves the low-level lookup behavior. A bare planet name selects
        the system barycenter and combined GM with the primary's figure, and
        an explicit ``ephemeris_id`` selects that target.
    source : {"horizons", "spice"}, default "horizons"
        Where the states come from. "horizons" takes them from the catalogue at its epoch (MBCL) and from JPL Horizons
        otherwise. "spice" reads them from the SPICE ``kernels``; the target is then a SPICE body name or NAIF ID.
    kernels : str, path-like, or sequence of them, optional
        The SPICE kernels for ``source="spice"``: paths, URLs, or bare names of NAIF generic kernels (see
        :func:`swiftest.spice.kernel_path`).
    body_frame : str, optional
        With ``source="spice"``, a SPICE frame fixed to the body (such as ``"MOON_PA"``): the body's attitude and its
        instantaneous spin are taken from it.
    **kwargs: Any
        Additional keyword arguments to pass to the query method (see https://astroquery.readthedocs.io/en/latest/jplhorizons/jplhorizons.html).
        Any keyword other than ``id_type`` makes the state come from Horizons even where the catalogue has it. Not
        with ``source="spice"``.

    Returns
    -------
    A dictionary containing the following elements

    name : str
        Label of the body.
    ephemeris_id : str or int
        Resolved ephemeris target.
    rh : (3,) array of np.float64
        Position vector array relative to the central body in m.
    vh : (3,) array of np.float64
        Velocity vector array relative to the central body in m/s.
    Gmass : np.float64
        G*mass values if these are massive bodies in m^3/s^2
    mass : np.float64
        Mass values if these are massive bodies in kg
    radius : np.float64
        Radius values if these are massive bodies in m
    rhill : np.float64
        The Hill's radius values if these are massive bodies in m
    Ip : (3,) array of np.float64
        Moments of inertia in units of body mass times squared mean radius.
        With ``include_moons=True``, the equatorial moments can encode the
        averaged precession torque. The polar moment represents the primary's spin.
    rot : (3,) array of np.float
        Rotation rate vectors if these are massive bodies in deg/s
    attitude : (4,) array of np.float64
        Only with ``body_frame``: the attitude quaternion, scalar first, from the body frame to the ecliptic frame.
    j2rp2 : np.float64
        J_2R^2 value for the body if known
    j4rp4 : np.float64
        J_4R^4 value for the body if known

    Notes
    -----
    This helper resolves one target at a time. :meth:`~swiftest.Simulation.add_solar_system_body`
    chooses a central body from the simulation and initializes it at its
    physical center even when ``include_moons=True``.
    """
    if gravity_model not in {"j2j4", "shtools"}:
        raise ValueError("gravity_model must be 'j2j4' or 'shtools'")
    _retired_fallback(horizons_physical_fallback)
    if source not in {"horizons", "spice"}:
        raise ValueError(f"source must be 'horizons' or 'spice', not {source!r}")
    if source == "spice":
        unknown = sorted(key for key in kwargs if key != "id_type")
        if unknown:
            raise TypeError(f"Unexpected keyword argument(s) with source='spice': {', '.join(unknown)}")
        if kernels is None:
            raise ValueError("source='spice' needs kernels: the SPICE kernels to read the ephemerides from")
    elif kernels is not None or body_frame is not None:
        raise ValueError("kernels and body_frame are for source='spice'")

    def lookup(identifier, id_type=None):
        if id_type == "smallbody":
            return get_physical_properties(identifier, small_body=True)
        return get_physical_properties(identifier)

    def resolve(identifier, use_system, *, id_type=None):
        if id_type == "smallbody":
            return identifier
        if _is_sun_identifier(identifier):
            return "10"
        entry = lookup(identifier)
        if entry is None:
            return identifier
        if entry.gm_is_system and entry.primary_id is None:
            return identifier
        primary = lookup(entry.primary_id) if entry.gm_is_system else entry
        system = lookup(f"{primary.name} system barycenter")
        if use_system and system is not None:
            return system.id
        if not use_system and system is not None:
            return primary.id
        return entry.id if entry.gm_is_system else identifier

    id_type = kwargs.get("id_type")
    identifier = name if ephemeris_id is None else ephemeris_id
    if include_moons is None and ephemeris_id is not None:
        target = "10" if id_type != "smallbody" and _is_sun_identifier(identifier) else identifier
    else:
        target = resolve(identifier, include_moons is not False, id_type=id_type)
    epoch = ephemerides_start_date or constants.MINTON_BCL
    horizons_kwargs = {key: value for key, value in kwargs.items() if key != "id_type"}

    def catalogue_heliocentric(body):
        """The catalogue's heliocentric state of a body, or None to ask Horizons."""
        if body is None or horizons_kwargs:
            return None
        state, sun = get_catalogue_state(body.id, epoch), get_catalogue_state("10", epoch)
        if state is None or sun is None:
            return None
        return state.rb - sun.rb, state.vb - sun.vb

    def spice_heliocentric(identifier):
        """The heliocentric state of a body from the SPICE kernels, or None if SPICE does not know it."""
        from . import spice

        return spice.body_state(identifier, epoch_jd_tdb(epoch), kernels)

    entry = lookup(target, id_type)
    if include_moons is False and entry is not None and entry.gm_is_system and entry.primary_id is None:
        raise ValueError(f"The catalog has only a system GM and ephemeris for {entry.name}; its body center is unavailable.")
    rh = np.zeros(3)
    vh = np.zeros(3)
    is_sun = entry is not None and entry.id == "10"
    catalogued = catalogue_heliocentric(entry) if source == "horizons" and not is_sun else None
    if source == "spice":
        if not is_sun:
            found = spice_heliocentric(entry.id if entry is not None else target)
            if found is None:
                return None
            rh, vh = found
            _log.info(f"Found {entry.name if entry is not None else target} in the SPICE kernels", verbose)
        if name is None:
            name = entry.name if entry is not None else str(target)
    elif catalogued is not None:
        rh, vh = catalogued
        if name is None:
            name = entry.name
        _log.info(f"Found {entry.name} ({entry.id}) in the catalogue", verbose)
    elif not is_sun:
        jpl, matched_ids, matched_names = horizons_query(target, epoch, verbose=verbose, vectors_only=True, **kwargs)
        if jpl is None or not matched_ids or not matched_names:
            return None
        entry = entry or lookup(matched_ids[0], id_type)
        if name is None:
            name = entry.name if entry is not None else matched_names[0]
        vectors = _horizons_vectors(jpl)
        rh = np.array([vectors[k][0] for k in ("x", "y", "z")], dtype=float) * constants.AU2M
        vh = np.array([vectors[k][0] for k in ("vx", "vy", "vz")], dtype=float) * constants.AU2M / constants.JD2S
    elif name is None:
        name = "Sun"

    # These are heliocentric states. Subtract the selected central body's
    # position and velocity when initializing a planetocentric system.
    heliocentric_rh, heliocentric_vh = rh.copy(), vh.copy()
    central_target = resolve(central_body_name, include_moons is None)
    central = get_physical_properties(central_target)
    central_gm = central.gm if central is not None else None
    if not _is_sun_identifier(central_target):
        central_catalogued = (
            spice_heliocentric(central.id if central is not None else central_target)
            if source == "spice"
            else catalogue_heliocentric(central)
        )
        if source == "spice" and central_catalogued is None:
            raise ValueError(f"The SPICE kernels have no ephemeris of the central body {central_body_name}")
        if central_catalogued is not None:
            central_rh, central_vh = central_catalogued
        else:
            central_jpl, central_ids, _ = horizons_query(
                central_target, epoch, verbose=verbose, vectors_only=True, **horizons_kwargs
            )
            if central_jpl is None or not central_ids:
                return None
            vectors = _horizons_vectors(central_jpl)
            central_rh = np.array([vectors[k][0] for k in ("x", "y", "z")], dtype=float) * constants.AU2M
            central_vh = np.array([vectors[k][0] for k in ("vx", "vy", "vz")], dtype=float) * constants.AU2M / constants.JD2S
        rh = rh - central_rh
        vh = vh - central_vh

    gm = entry.gm if entry is not None else None
    radius = entry.mean_radius if entry is not None else None
    spin = entry.rotation_vector(epoch) if entry is not None else np.zeros(3)
    attitude = None
    if body_frame is not None:
        from . import spice

        attitude, spin = spice.body_orientation(body_frame, epoch_jd_tdb(epoch), kernels)
    if gm is None:
        warnings.warn(
            f"Swiftest's catalogue has no mass for {name}, so it is added as a test particle. To make it a massive body, "
            "set its mass (and radius) yourself, for instance with modify_body.",
            stacklevel=2,
        )

    hill = None
    distance = np.linalg.norm(rh)
    if gm is not None and central_gm is not None and distance > 0:
        inv_a = 2 / distance - np.dot(vh, vh) / (central_gm + gm)
        if inv_a > 0:
            hill = (gm / (3 * central_gm)) ** (1 / 3) / inv_a

    j2, j4, clm = None, None, None
    if entry is not None and gm is not None:
        if gravity_model == "j2j4":
            j2, j4 = entry.zonal_moments()
        elif radius is not None:
            clm = entry.spherical_harmonics(radius)
    ip = entry.principal_moments() if entry is not None else np.full(3, 0.4)
    if include_moons and entry is not None and entry.gm_is_system and entry.primary_id is not None:
        sun = get_physical_properties("Sun")
        if sun is not None:
            ip = entry.spin_precession_moments(heliocentric_rh, heliocentric_vh, sun.gm, spin)
    return {
        "name": name,
        "ephemeris_id": entry.id if entry is not None else target,
        "rh": rh,
        "vh": vh,
        "Gmass": gm,
        "mass": gm / constants.GC if gm is not None else None,
        "radius": radius,
        "rhill": hill,
        "Ip": ip,
        "rot": spin,
        "j2rp2": j2,
        "j4rp4": j4,
        # The Sun shines: radiation forces (such as the Yarkovsky-Schach torque on a planet's ring) take it as a source
        "luminosity": constants.L_SUN if entry is not None and entry.id == "10" else None,
        **({"c_lm": clm} if clm is not None else {}),
        **({"attitude": attitude} if attitude is not None else {}),
    }
