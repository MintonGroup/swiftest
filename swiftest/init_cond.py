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

from . import _log, constants
from .physical_properties import get_physical_properties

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


def _horizons_vectors_text(jpl: HorizonsClass) -> str:
    """
    Return the raw text of a Horizons vectors query, which carries the body's physical parameters.

    ``vectors`` raises on HTTP errors and drops a bad cached response, so the response it leaves is a good one. Callers
    retry this function as a whole with :func:`_horizons_request`.
    """
    if getattr(jpl, "query_type", None) != "vectors" or getattr(jpl, "last_response", None) is None:
        jpl.vectors()
    response = jpl.last_response
    response.raise_for_status()
    return response.text


def _is_sun_identifier(body_id: Any) -> bool:
    """Return True if ``body_id`` identifies the Sun (``'Sun'``, ``'0'``, ``0``, or ``'10'``)."""
    candidate = body_id[0] if isinstance(body_id, list) and len(body_id) == 1 else body_id
    if isinstance(candidate, (int, np.integer)):
        return int(candidate) in (0, 10)
    if isinstance(candidate, str):
        return candidate.strip().lower() in ("sun", "0", "10")
    return False


def get_solar_system_body_mass_rotation(
    id: str | int | list[str | int],
    jpl: HorizonsClass | None = None,
    ephemerides_start_date: str = constants.MINTON_BCL,
    verbose: bool = False,
    *,
    horizons_physical_fallback: bool = False,
    **kwargs: Any,
) -> dict[str, Any]:
    """Return the catalog GM, mass, mean radius, and ecliptic spin in SI units.

    Set ``horizons_physical_fallback=True`` to parse Horizons text for uncataloged bodies.
    """
    identifier = (id[0] if id else None) if isinstance(id, list) else id
    entry = get_physical_properties("Sun" if _is_sun_identifier(identifier) else identifier) if identifier is not None else None
    epoch = ephemerides_start_date or constants.MINTON_BCL
    if entry is not None and (entry.gm is not None or not horizons_physical_fallback):
        return {"Gmass": entry.gm, "mass": entry.mass, "radius": entry.mean_radius, "rot": entry.rotation_vector(epoch)}
    if horizons_physical_fallback and identifier is not None:
        return _read_horizons_physical(id, jpl, epoch, verbose, **kwargs)
    return {"Gmass": None, "mass": None, "radius": None, "rot": np.zeros(3)}


def _read_horizons_physical(
    id: str | int | list[str | int],
    jpl: HorizonsClass | None = None,
    ephemerides_start_date: str = constants.MINTON_BCL,
    verbose: bool = True,
    **kwargs: Any,
) -> dict:
    """
    Parses the raw output from JPL Horizons in order to extract physical properties of a body if they exist.

    Parameters
    ----------
    id : string or list of strings
        A string identifying which body is requested from JPL/Horizons (or a list of strings if multiple ids are possible, such as an altid list)
    jpl : HorizonsClass
        An astroquery.jplhorizons HorizonsClass object. If None, a new query will be made.
    ephemerides_start_date : string
        Date to use when obtaining the ephemerides in the format YYYY-MM-DD. Default is constants.MINTON_BCL
    verbose : bool
        Indicates whether to print messages about the query or not. Default is False
    **kwargs: Any
        Additional keyword arguments to pass to the query method (see https://astroquery.readthedocs.io/en/latest/jplhorizons/jplhorizons.html)

    Returns
    -------
    A dictionary containing the following elements

    Gmass : float
        G*Mass of the body in m^3/s^2
    radius : float
        The radius of the body in m
    rot : (3) float vector
        The rotation rate vector oriented toward the north pole in deg/s
    """

    def get_Gmass(raw_response):
        GM = [s for s in raw_response.split("\n") if "GM" in s and "Rel" not in s and "GMT" not in s and "ANGMOM" not in s]
        if len(GM) == 0:
            # Try an alternative name for the Mass found in some satellite queries
            M = [s for s in raw_response.split("\n") if "Mass" in s]
            if len(M) > 0:
                M = M[0].split("Mass")[-1].strip()
                if "kg" in M:
                    try:
                        unit_conv_str = M.split("kg")[0].strip()
                        unit_conv_str = unit_conv_str.split("^")[1].strip()
                        unit_conv = 10 ** int(unit_conv_str)
                        M = M.split("=")[1].strip()
                        if "^" in M:
                            mult = M.split("^")[1].split(")")[0].strip()
                            mult = 10 ** int(mult)
                        else:
                            mult = 1.0
                        M = M.split()[0].strip()
                        M = float(M) * mult * unit_conv
                        return M * constants.GC * 1e-9  # Return units of km**3 / s**2 for consistency
                    except (ValueError, IndexError, ZeroDivisionError):
                        return None
            return None
        GM = GM[0]
        if len(GM) > 1:
            GM = GM.split("GM")[1]
            if len(GM) > 1:
                GM = GM.split("=")
                if len(GM) > 1:
                    GM = GM[1].strip().split(" ")[0].split("+")[0]
        try:
            GM = float(GM)
        except (ValueError, IndexError, ZeroDivisionError):
            GM = None
        return GM

    def get_radius(raw_response):
        radius = [s for s in raw_response.split("\n") if "mean radius" in s.lower() or "RAD" in s or "Radius (km" in s]
        if len(radius) == 0:
            return None
        radius = radius[0]
        if "Radius (km" in radius or "RAD" in radius:
            if "Radius (km" in radius:
                radius = radius.split("Radius (km")[1].strip().strip("=").split("+")[0].strip()
            elif "RAD" in radius:
                radius = radius.split("RAD")[1].strip().strip("=").split("+")[0].strip().split()[0].strip()
            if "=" in radius:
                radius = radius.split("=")[1].strip()
            if "x" in radius:  # Triaxial ellipsoid bodies like Haumea may have multiple dimensions which need to be averaged
                radius = radius.split("x")
                try:
                    for i, v in enumerate(radius):
                        radius[i] = float(v.split()[0].strip())
                    radius = np.average(radius)
                except (ValueError, IndexError, ZeroDivisionError):
                    radius = None
            else:
                radius = radius.split()[0].strip()
        elif "R_eff" in radius:  # Some small bodies list an effective radius
            radius = radius.split("R_eff")[1].strip(" =").split("+")[0].split()[0].strip()
        else:  # Handles most major bodies
            radius = radius.split("=")[1].strip().split("+")[0].split()[0].strip()
        try:
            radius = float(radius)
        except (ValueError, IndexError, ZeroDivisionError):
            radius = None
        return radius

    def get_rotrate(raw_response):
        if "rot. rat" in raw_response.lower():  # or 'ROTPER' in raw_response.upper() or 'Orbital period' in raw_response:
            rotrate = [s for s in raw_response.split("\n") if "rot. rat" in s.lower()]
            rotrate = rotrate[0].lower().split("rot. rat")[1].split("=")[1].strip().split("  ")[0].strip()
            try:
                rotrate = float(rotrate)
            except (ValueError, IndexError, ZeroDivisionError):
                rotrate = None
        elif "ROTPER" in raw_response.upper():
            rotrate = [s for s in raw_response.split("\n") if "ROTPER" in s.upper()]  # Try the small body version
            rotrate = rotrate[0].split("ROTPER=")[1].strip()
            try:
                rotrate = 2 * np.pi / (float(rotrate) * 3600)
            except (ValueError, IndexError, ZeroDivisionError):
                rotrate = None
        elif "Synchronous" in raw_response:  # Satellites have this:
            rotrate = [s for s in raw_response.split("\n") if "Orbital period" in s][0]
            rotrate = rotrate.split("Orbital period")[1].replace("~", " ").replace("d", " ").replace("=", " ").strip()
            rotrate = 2 * np.pi / (float(rotrate) * constants.JD2S)
        elif "Orbital period" in raw_response:
            rotrate = [s for s in raw_response.split("\n") if "Orbital period" in s][0]
            rotrate = rotrate.split("Orbital period")[1].split("=")[1].strip().split()[0].strip()
            rotrate = 2 * np.pi / (float(rotrate) * constants.JD2S)
        else:
            rotrate = None
        return rotrate

    def get_rotpole(jpl):
        import astropy.units as u
        from astropy.coordinates import SkyCoord

        ephemerides = _horizons_request(jpl.ephemerides)
        RA = ephemerides["NPole_RA"][0]
        DEC = ephemerides["NPole_DEC"][0]

        if np.ma.is_masked(RA) or np.ma.is_masked(DEC):
            return np.array([0.0, 0.0, 1.0])

        rotpole = SkyCoord(ra=RA * u.degree, dec=DEC * u.degree, frame="icrs").transform_to("barycentricmeanecliptic").cartesian

        return np.array([rotpole.x.value, rotpole.y.value, rotpole.z.value])

    if ephemerides_start_date is None:
        ephemerides_start_date = constants.MINTON_BCL

    if jpl is None:
        id_list = [id] if not isinstance(id, list) else id
        jpl, altid, namelist = horizons_query(
            id=id_list[0], ephemerides_start_date=ephemerides_start_date, verbose=verbose, **kwargs
        )
    else:
        altid = [id] if not isinstance(id, list) else id
        namelist = None

    if altid is None or len(altid) == 0:
        return {"Gmass": None, "mass": None, "radius": None, "rot": np.full(3, np.nan)}

    raw_response = ""
    Rpl = None
    rotpole = np.array([0.0, 0.0, 1.0])
    namelist = []
    for i in altid:
        if jpl is None:
            jpl, _, namelist = horizons_query(id=i, ephemerides_start_date=ephemerides_start_date, verbose=verbose, **kwargs)
        if jpl is None:
            continue
        namelist = [jpl.table["targetname"][0]]
        raw_response = _horizons_request(_horizons_vectors_text, jpl)
        Rpl = get_radius(raw_response)
        if Rpl is not None:
            Rpl *= 1e3
            rotpole = get_rotpole(jpl)
            break
        else:
            jpl = None
    Gmass = get_Gmass(raw_response)
    if Rpl is None or Gmass is None:
        mass = None
    else:
        Gmass *= 1e9  # JPL returns GM in units of km**3 / s**2, so convert to SI
        mass = Gmass / constants.GC
    if Rpl is not None:
        rotrate = get_rotrate(raw_response)
        if rotrate is None:
            rotrate = 0.0
        else:
            rotrate = np.rad2deg(rotrate)

        rot = rotpole * rotrate
    else:
        rot = np.full(3, np.nan)
    if (Gmass is not None or Rpl is not None) and namelist:
        _log.info(f"Physical properties found for {namelist[0]}", verbose)

    return {"Gmass": Gmass, "mass": mass, "radius": Rpl, "rot": rot}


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
        Date to use when obtaining the ephemerides in the format YYYY-MM-DD.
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

    tstart = datetime.date.fromisoformat(ephemerides_start_date)
    tstep = datetime.timedelta(days=1)
    tend = tstart + tstep
    ephemerides_end_date = tend.isoformat()
    ephemerides_step = "1d"
    epochs = {"start": ephemerides_start_date, "stop": ephemerides_end_date, "step": ephemerides_step}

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
    horizons_physical_fallback: bool = False,
    include_moons: bool | None = None,
    **kwargs: Any,
) -> dict | None:
    """
    Return one Solar System body's initial state and physical properties.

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
        Date to use when obtaining the ephemerides in the format YYYY-MM-DD. Default is constants.MINTON_BCL
    central_body_name : string
        Origin for the relative position and velocity. The boolean modes use the
        physical center of this origin. Defaults to the Sun.
    verbose : bool
        Indicates whether to print messages about the query or not. Default is True
    gravity_model : {"j2j4", "shtools"}, default "j2j4"
        Representation for the catalog's zonal gravity coefficients.
    horizons_physical_fallback : bool, default False
        Allow physical properties to be read from Horizons text when the catalog lacks GM.
    include_moons : bool or None, default None
        ``True`` selects a cataloged system barycenter, combined GM, and
        effective spin-precession moments where available. ``False`` selects
        the physical center, individual GM, and physical figure. ``None``
        preserves the low-level lookup behavior. A bare planet name selects
        the system barycenter and combined GM with the primary's figure, and
        an explicit ``ephemeris_id`` selects that target.
    **kwargs: Any
        Additional keyword arguments to pass to the query method (see https://astroquery.readthedocs.io/en/latest/jplhorizons/jplhorizons.html)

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

    def lookup(identifier, id_type=None):
        if id_type == "smallbody" and str(identifier).isdigit():
            return get_physical_properties(f"({identifier})")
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

    entry = lookup(target, id_type)
    if include_moons is False and entry is not None and entry.gm_is_system and entry.primary_id is None:
        raise ValueError(f"The catalog has only a system GM and ephemeris for {entry.name}; its body center is unavailable.")
    rh = np.zeros(3)
    vh = np.zeros(3)
    jpl = None
    matched_ids = None
    if entry is None or entry.id != "10":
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
        central_kwargs = {key: value for key, value in kwargs.items() if key != "id_type"}
        central_jpl, central_ids, _ = horizons_query(central_target, epoch, verbose=verbose, vectors_only=True, **central_kwargs)
        if central_jpl is None or not central_ids:
            return None
        vectors = _horizons_vectors(central_jpl)
        rh -= np.array([vectors[k][0] for k in ("x", "y", "z")], dtype=float) * constants.AU2M
        vh -= np.array([vectors[k][0] for k in ("vx", "vy", "vz")], dtype=float) * constants.AU2M / constants.JD2S
        if central_gm is None and horizons_physical_fallback:
            central_gm = _read_horizons_physical(central_ids, central_jpl, epoch, verbose, **kwargs)["Gmass"]

    gm = entry.gm if entry is not None else None
    radius = entry.mean_radius if entry is not None else None
    spin = entry.rotation_vector(epoch) if entry is not None else np.zeros(3)
    if gm is None and horizons_physical_fallback and jpl is not None and matched_ids is not None:
        headers = _read_horizons_physical(matched_ids, jpl, epoch, verbose, **kwargs)
        gm = headers["Gmass"]
        if radius is None:
            radius = headers["radius"]
        if not np.any(spin):
            spin = headers["rot"]
    if gm is None:
        warnings.warn(
            f"No physical GM is available for {name}. Swiftest will add it as a test particle. "
            "Set its mass explicitly or enable horizons_physical_fallback.",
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
    }
