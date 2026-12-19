"""Explore saved Swiftest fragmentation runs with PyVista.

Run `python visualize_fragmentation.py [simdir]` after generating a simulation.
Use n/b to step forward/back, c to jump to the first collision, a to toggle
velocity arrows, and r to refit the camera. Drag to orbit and scroll to zoom.
"""

import argparse
from pathlib import Path

import numpy as np
import pyvista as pv
from scipy.spatial.transform import Rotation

import swiftest


def sample_tracks(sim, times):
    """Interpolate massive bodies by ID, including encounter substeps and impact boundaries."""
    # Include short-lived fragments that never reach a regular output frame.
    ids = set(sim.frames.pl.id[0].tolist())
    boundaries = {}
    for event in sim.collision_tree:
        # Keep the incoming state up to impact, then switch immediately to
        # the outgoing state, even when the largest remnant retains its ID.
        for t, bodies in ((np.nextafter(event.time, -np.inf), event.before), (event.time, event.after)):
            for body in bodies:
                key = int(body.id)
                ids.add(key)
                boundaries.setdefault(key, []).append(
                    [t, body.Gmass, body.radius, *xyz(body.rh), *xyz(body.vh), *xyz(body.rot)]
                )

    ids = sorted(ids)
    states = np.zeros((len(times), len(ids), 11))
    for j, key in enumerate(ids):
        track = sim.trajectory(key, include_encounters=True)
        fields = (track.time, track.Gmass, track.radius, *xyz(track.rh), *xyz(track.vh), *xyz(track.rot))
        samples = np.column_stack([np.asarray(field) for field in fields])
        if key in boundaries:
            samples = np.vstack((boundaries[key], samples))
        # Prefer explicit collision states over coincident trajectory samples.
        t, indices = np.unique(samples[:, 0], return_index=True)
        for col, values in enumerate(samples[indices, 1:].T):
            states[:, j, col] = np.interp(times, t, values, left=0, right=0)

    # Inactive bodies have zero mass and radius. The central body is excluded.
    gm, radius = states[:, :, 0], states[:, :, 1]
    phase = states[:, :, 2:8]
    total = gm.sum(axis=1)
    if np.any(total <= 0):
        raise ValueError("No massive bodies to display at one or more sample times.")
    phase -= (gm[:, :, None] * phase).sum(axis=1)[:, None, :] / total[:, None, None]
    phase[np.count_nonzero(gm, axis=1) == 1] = 0  # A lone remnant is at rest in its own frame.
    return ids, radius, phase[:, :, :3], phase[:, :, 3:], states[:, :, 8:]


def xyz(vector):
    """Extract the components of a Swiftest vector or vector array."""
    return vector.x, vector.y, vector.z


def orientations(times, spin):
    """Compose spin increments in degrees per simulation time unit."""
    # Absolute orientations make stepping backward and redrawing reversible.
    matrices = np.empty((*spin.shape[:2], 3, 3))
    matrices[0] = np.eye(3)
    for i, dt in enumerate(np.diff(times)):
        step = Rotation.from_rotvec(spin[i] * dt, degrees=True)
        matrices[i + 1] = step.as_matrix() @ matrices[i]
    return matrices


def checker_sphere():
    """Make one unit sphere shared by all body actors."""
    sphere = pv.Sphere(radius=1, theta_resolution=48, phi_resolution=26)
    x, y, z = sphere.cell_centers().points.T
    longitude = np.floor(np.arctan2(y, x) * 6 / np.pi)
    latitude = np.floor(np.arctan2(z, np.hypot(x, y)) * 6 / np.pi)
    sphere.cell_data["checker"] = (longitude + latitude) % 2
    return sphere


class SimulationVisualizer:
    """Interactive view centered on the barycenter of the colliding bodies and debris."""

    def __init__(self, simdir="disruption_off_axis", nframes=1000):
        if nframes < 2:
            raise ValueError("nframes must be at least 2")
        self.sim = swiftest.Simulation(simdir=simdir, read_data=True, verbose=False)
        frame_times = self.sim.frames.time
        self.nframes = nframes
        self.times = np.linspace(frame_times[0], frame_times[-1], nframes)
        collisions = np.asarray(self.sim.collision_tree.time)
        self.impact_frame = 0
        if len(collisions):
            self.impact_frame = min(np.searchsorted(self.times, collisions.min()), nframes - 1)
        self.iframe = self.impact_frame

        # Split rotation steps exactly at impacts, even between display frames.
        timeline = np.union1d(self.times, collisions)
        display = np.searchsorted(timeline, self.times)
        self.ids, radius, position, velocity, spin = sample_tracks(self.sim, timeline)
        self.radius = radius[display]
        self.position = position[display]
        self.velocity = velocity[display]
        self.orientation = orientations(timeline, spin)[display]

        # Use a fixed scale for the whole run so arrow lengths remain comparable.
        speeds = np.linalg.norm(self.velocity, axis=2)
        peak = speeds[self.radius > 0].max()
        self.arrow_scale = 2 * self.radius.max() / peak if peak > 0 else 0.0

        self.plotter = pv.Plotter(title=f"Swiftest | {Path(simdir).name}")
        self.plotter.set_background("black")
        self.plotter.enable_lightkit()
        self.sphere_actors = {}
        self.arrow_actors = {}
        self.sphere = checker_sphere()
        self.arrow = pv.Arrow(shaft_radius=0.015, tip_radius=0.045, tip_length=0.18)
        self.arrow_visibility = True
        self.label = self.plotter.add_text("", position="upper_left", font_size=10, color="white")
        # PyVista binds b to picking by default.
        self.plotter.clear_events_for_key("b")
        self.plotter.add_key_event("n", self.update_time_plus)
        self.plotter.add_key_event("b", self.update_time_minus)
        self.plotter.add_key_event("c", self.jump_to_collision)
        self.plotter.add_key_event("a", self.velocity_toggle)
        self.update_time()
        self.plotter.reset_camera()

    def add_actors(self, key):
        self.sphere_actors[key] = self.plotter.add_mesh(
            self.sphere, name=f"body_{key}", scalars="checker", cmap=["dimgray", "snow"],
            show_scalar_bar=False, reset_camera=False, render=False,
        )
        self.arrow_actors[key] = self.plotter.add_mesh(
            self.arrow, name=f"velocity_{key}", color="chocolate", opacity=0.8, reset_camera=False, render=False,
        )

    def update_time(self):
        """Set each actor's transform from this frame, without modifying its mesh."""
        i = self.iframe
        for j, key in enumerate(self.ids):
            radius = self.radius[i, j]
            if radius <= 0:
                if key in self.sphere_actors:
                    self.sphere_actors[key].visibility = False
                    self.arrow_actors[key].visibility = False
                continue
            if key not in self.sphere_actors:
                self.add_actors(key)
            center = self.position[i, j]
            sphere = self.sphere_actors[key]
            sphere.visibility = True
            matrix = np.eye(4)
            matrix[:3, :3] = radius * self.orientation[i, j]
            matrix[:3, 3] = center
            sphere.user_matrix = matrix

            v = self.velocity[i, j]
            speed = np.linalg.norm(v)
            arrow = self.arrow_actors[key]
            arrow.visibility = self.arrow_visibility and bool(speed > 0)
            if arrow.visibility:
                # Build an orthonormal basis with +X along relative velocity.
                x = v / speed
                y = np.cross(x, np.eye(3)[np.argmin(np.abs(x))])
                y /= np.linalg.norm(y)
                matrix[:3, :3] = np.column_stack((x, y, np.cross(x, y))) * (speed * self.arrow_scale)
                matrix[:3, 3] = center + radius * x
                arrow.user_matrix = matrix

        self.label.set_text(
            "upper_left",
            f"Frame {i + 1}/{self.nframes}   t = {self.times[i]:.7g}   Bodies {np.count_nonzero(self.radius[i])}\n"
            "n/b step   c collision   a velocities   r fit",
        )
        self.plotter.reset_camera_clipping_range()
        self.plotter.render()

    def update_time_plus(self):
        self.iframe = min(self.iframe + 1, self.nframes - 1)
        self.update_time()

    def update_time_minus(self):
        self.iframe = max(self.iframe - 1, 0)
        self.update_time()

    def jump_to_collision(self):
        self.iframe = self.impact_frame
        self.update_time()

    def velocity_toggle(self):
        self.arrow_visibility = not self.arrow_visibility
        self.update_time()

    def show(self):
        """Open the interactive window after preparing the scene."""
        self.plotter.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("simdir", nargs="?", type=Path, default=Path(__file__).with_name("disruption_off_axis"))
    parser.add_argument("--nframes", type=int, default=1000, help="Number of frames across the full simulation")
    args = parser.parse_args()
    if not (args.simdir / "data.swiftest").is_dir():
        parser.error(f"Missing {args.simdir / 'data.swiftest'}. Run Fragmentation_Movie.py first or pass a run directory.")
    SimulationVisualizer(args.simdir, args.nframes).show()
