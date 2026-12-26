r"""
Ejecta Reaccretion on 243 Ida
=============================

Geissler et al. (1996) followed the ejecta of the crater Azzurra on the asteroid 243 Ida, launched at speeds of a few
to 15 m/s, through Ida's gravity and rotation, to see where they fall back. Ida is a 60 km long, 4.6 h rotator, so slow
ejecta do not simply rise and fall: its elongated shape and its spin carry them along curved paths. Azzurra lies on a
face that trails in the rotation, and ejecta thrown forward, in the direction of rotation (west, for Ida's retrograde
spin), loop back. Geissler et al. found that the bulk of the ejecta should fall to the north and east of the crater and
across the north polar region, and little to its west, much like a fresh, bluish unit in the Galileo colour images.

The gravity of a body like Ida is not that of a point, nor that of its spherical harmonics near its surface: the
harmonics describe it only outside the sphere that holds the whole body, which reaches 31 km from Ida's centre while
its surface is 10 to 25 km out. Here Ida's shape model gives its gravity (``shape_gravity``): near Ida, the exact field
of a uniform body filling the mesh, blended into the harmonics farther out. The test particles are launched from the
crater with the central body's shape as the collision geometry, so the integration ends each one where it strikes the
surface.

Like Geissler et al., this launches the particles at 45 degrees from the surface, 10 m/s relative to it, in every
direction. The rotation adds as much as 9 m/s to their speed in space, more than Ida's escape speed in places, so some
leave for good; the rest fall back within a few hours or orbit for a while first.

The scene at the end shows Ida in its own turning frame with the paths of the particles, where they start and where
they land, and can be turned to look at it from any side. The runs take a few minutes.
"""

import tempfile

import astropy.units as u
import numpy as np
import pyvista as pv
from astropy.utils.data import download_file

import swiftest
from swiftest.shape import ShapeModel

# %%
# Ida's Shape
# -----------
#
# The shape model of Thomas et al. (1996) from the Galileo images, from the PDS Small Bodies Node: radii on a grid of
# 2 degrees in latitude and east longitude. Every other row and column of it, a grid of 4 degrees, makes a mesh of
# about 8000 faces, a good balance between the detail of the field and its cost (the field costs about 20 ns per face
# per particle near the body).

URL = "https://sbnarchive.psi.edu/pds3/non_mission/EAR_A_5_DDR_SHAPE_MODELS_V2_1/data/243ida.tab"
lat, lon, radius = np.loadtxt(download_file(URL, cache=True)).T
nlon = np.unique(lon).size
lats, lons, radii = lat[::nlon], lon[:nlon], radius.reshape(-1, nlon)
# Rows at 90, 86, ... -90 degrees and columns at 0, 4, ... 356 degrees, so that Azzurra (30 N, 220 E) is on the grid
ida = ShapeModel.from_radius_grid(lats[::2], lons[::2], radii[::2, ::2], unit="km", name="243 Ida")
print(ida)
print(f"Volume {ida.volume:.0f} km3, radius of the sphere of its volume {ida.radius:.2f} km")

# %%
# Azzurra
# -------
#
# Azzurra is at 30 degrees N and 220 degrees E (Geissler et al. 1996). The mesh is moved to Ida's centre of mass
# when it is given to Ida, so the launch point is the vertex there, less the centre of mass, and its surface normal
# the mean of the normals of the faces around it.

lat0, lon0 = np.radians(30.0), np.radians(220.0)
r0 = radii[lats == 30.0, lons == 220.0][0]
site = r0 * np.array([np.cos(lat0) * np.cos(lon0), np.cos(lat0) * np.sin(lon0), np.sin(lat0)]) - ida.center_of_mass

centred = ida.centered()
v = centred.vertices
k = int(np.argmin(np.linalg.norm(v - site, axis=1)))
if np.linalg.norm(v[k] - site) > 1e-9:
    raise RuntimeError("Azzurra is not a vertex of the mesh")
tri = v[centred.faces]
face_normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
normal = face_normals[np.any(centred.faces == k, axis=1)].sum(axis=0)
normal /= np.linalg.norm(normal)
east = np.cross([0.0, 0.0, 1.0], normal)
east /= np.linalg.norm(east)
north = np.cross(normal, east)

# %%
# The Simulation
# --------------
#
# Ida is the central body, of uniform density 2.7 g/cm³ (Geissler et al.), turning once in 0.193068 d about the +z axis
# of its model. Its rotation is retrograde: about the pole north of the ecliptic, the +z axis, it turns clockwise, and
# its surface moves to the west. With ``rotation`` on Ida starts with the identity attitude, so at the start its frame
# is the simulation's.
#
# The test particles start 10 m above the crater, at 45 degrees from the surface and 10 m/s relative to it, in 180
# directions around it; their velocity in space adds the motion of the surface, :math:`\omega \times r`. WHM with steps
# of 10 s follows them; a particle is gone when it strikes Ida's mesh (``collision_geometry="SHAPE"``) or, unbound,
# reaches 500 km (Geissler et al.'s escape distance).

period = 0.1930680 * u.day
spin = -(360 * u.deg / period).to(u.deg / u.s)  # about +z
omega = np.array([0.0, 0.0, spin.to_value(u.rad / u.s)])

speed = (10 * u.m / u.s).to_value(u.km / u.s)
elevation = np.radians(45.0)
azimuth = np.radians(np.arange(0.0, 360.0, 2.0))  # from north, toward east
launch = np.cos(elevation) * (np.outer(np.cos(azimuth), north) + np.outer(np.sin(azimuth), east))
launch += np.sin(elevation) * normal
start = site + (10 * u.m).to_value(u.km) * normal
rh = np.tile(start, (azimuth.size, 1))
vh = speed * launch + np.cross(omega, start)

tmpdir = tempfile.TemporaryDirectory()
sim = swiftest.Simulation(
    simdir=tmpdir.name,
    integrator="whm",
    DU="km",
    TU="s",
    MU="kg",
    rotation=True,
    collision_geometry="SHAPE",
    tstop=(2 * u.day).to_value(u.s),
    dt=10.0,
    istep_out=6,
    verbose=False,
)
sim.add_body(
    name="Ida",
    shape=ida,
    density=2.7 * u.g / u.cm**3,
    shape_gravity=True,
    rh=[0.0, 0.0, 0.0],
    vh=[0.0, 0.0, 0.0],
    rot=[0.0, 0.0, spin.value],
)
sim.add_body(name=[f"ejecta{i:03d}" for i in range(azimuth.size)], rh=rh, vh=vh)
sim.set_parameter(rmax=500.0)  # after Ida, whose shape sets rmin
sim.run()

# %%
# Where They Went
# ---------------
#
# The solver records where and when each particle left the run: ``discard_body_id`` is Ida's id, 0, for one that
# struck it, and -1 for one that escaped (or none was recorded for one still in flight). The paths and the strikes are
# turned into Ida's frame, by the angle :math:`-\omega t` about z, and each strike is put on the nearest point of the
# surface.

names = [f"ejecta{i:03d}" for i in range(azimuth.size)]
ds = sim.to_xarray()
t = ds.time.values


def to_body(x: np.ndarray, time: np.ndarray) -> np.ndarray:
    """Positions (..., 3) at the times (...) in Ida's turning frame."""
    a = -omega[2] * time
    c, s = np.cos(a), np.sin(a)
    return np.stack([c * x[..., 0] - s * x[..., 1], s * x[..., 0] + c * x[..., 1], x[..., 2]], axis=-1)


xyz = ds.rh.sel(name=names).transpose("time", "name", ...).values  # (time, particle, 3)
body = to_body(xyz, t[:, None])
landed = ds.discard_body_id.sel(name=names).values == 0
t_hit = ds.discard_time.sel(name=names).values
r_hit = to_body(ds.discard_rh.sel(name=names).values, t_hit)
escaped = ~landed & np.isfinite(t_hit) & (np.linalg.norm(r_hit, axis=1) > 0.0)

surface = pv.PolyData(centred.vertices, np.hstack([np.full((centred.nface, 1), 3), centred.faces]))
_, landings = surface.find_closest_cell(r_hit[landed], return_closest_point=True)
paths = []
n_land = 0
for j in range(azimuth.size):
    track = body[np.isfinite(body[:, j, 0]), j]
    if landed[j]:
        track = np.vstack([track, landings[n_land]])
        n_land += 1
    paths.append(track)

print(f"   landed: {np.count_nonzero(landed)}")
print(f"  escaped: {np.count_nonzero(escaped)}")
print(f"in flight: {azimuth.size - np.count_nonzero(landed) - np.count_nonzero(escaped)}")
print(f"Time to land: median {np.median(t_hit[landed]) / 3600:.1f} h, longest {np.max(t_hit[landed]) / 3600:.1f} h")

# %%
# Where on Ida they landed, in the latitude and east longitude of the shape model (about its origin), against the
# crater's. Geissler et al. found, over their spread of speeds from 5 to 15 m/s, most of the ejecta to the north and
# east of Azzurra and little to its west; this run has the single speed of 10 m/s. Change ``speed`` (or give each
# particle its own) to explore: the slow ejecta hop close to the crater, while the rotation sweeps the faster ones east.

model = landings + ida.center_of_mass
land_lat = np.degrees(np.arcsin(model[:, 2] / np.linalg.norm(model, axis=1)))
land_lon = np.degrees(np.arctan2(model[:, 1], model[:, 0])) % 360.0
east_of = (land_lon - 220.0 + 180.0) % 360.0 - 180.0  # degrees east of the crater, -180 to 180
print(f"Landed east of Azzurra: {np.mean(east_of > 0):.0%}, west: {np.mean(east_of < 0):.0%}")
print(f"Landed north of Azzurra: {np.mean(land_lat > 30.0):.0%}, south: {np.mean(land_lat < 30.0):.0%}")

# %%
# The Scene
# ---------
#
# Ida, with the crater (white), the paths of the particles (coloured by the direction they were launched in), and where
# they landed (red). Turn the scene with the mouse. Run locally, the buttons in the lower left (or the keys o, l and p)
# show or hide the crater, the landing points and the paths.

pl = pv.Plotter(window_size=(1000, 800))
pl.add_mesh(surface, color="tan", smooth_shading=True, specular=0.2)
blocks = pv.MultiBlock()
for j, track in enumerate(paths):
    if len(track) < 2:
        continue
    spline = pv.Spline(track, n_points=max(2 * len(track), 50))
    spline["azimuth"] = np.full(spline.n_points, np.degrees(azimuth[j]))
    blocks.append(spline)
paths_actor = pl.add_mesh(blocks.combine(), scalars="azimuth", cmap="hsv", line_width=2, show_scalar_bar=False)
origin_actor = pl.add_mesh(pv.Sphere(radius=0.4, center=site), color="white")
landing_actor = pl.add_points(landings, color="red", point_size=8, render_points_as_spheres=True)

for key, actor, label, position in (("o", origin_actor, "crater", 10), ("l", landing_actor, "landings", 60),
                                    ("p", paths_actor, "paths", 110)):  # fmt: skip

    def toggle(state: bool, actor: pv.Actor = actor) -> None:
        actor.SetVisibility(state)

    pl.add_checkbox_button_widget(toggle, value=True, position=(10, position), size=40)
    pl.add_text(label, position=(60, position + 8), font_size=12)
    pl.add_key_event(key, lambda actor=actor: actor.SetVisibility(not actor.GetVisibility()) or pl.render())

pl.camera_position = [tuple(site + 80.0 * normal), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0)]
pl.show()
tmpdir.cleanup()

# %%
# References
# ----------
#
# - Geissler, P., Petit, J.-M., Durda, D. D., Greenberg, R., Bottke, W., Nolan, M., Moore, J. 1996. Erosion and ejecta
#   reaccretion on 243 Ida and its moon. Icarus 120, 140-157.
# - Thomas, P. C., Belton, M. J. S., Carcich, B., et al. 1996. The shape of Ida. Icarus 120, 20-32.
# - Werner, R. A., Scheeres, D. J. 1997. Exterior gravitation of a polyhedron derived and compared with harmonic and
#   mascon gravitation representations of asteroid 4769 Castalia. Celestial Mechanics and Dynamical Astronomy 65,
#   313-344.
