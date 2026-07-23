"""
Interactive double pendulum simulation (VPython).

The initial angles of both pendulums are set with the mouse right inside
the simulation window -- click once to set the direction of the first
pendulum, then click again to set the direction of the second one. After
that, TWO nearly identical systems start running automatically: the main
one (the angles you picked) and a "shadow" one (with a vanishingly small
EPSILON deviation from your angle). The way their trajectories diverge
over time is a visual demonstration of sensitivity to initial conditions
(deterministic chaos).

Controls:
    1st mouse click   -- angle of the first pendulum
    2nd mouse click    -- angle of the second pendulum (simulation starts
                           right after)
    "Hide/show trails" button -- toggles the fading trajectory trails on
                           and off

Physics:
    The equations of motion are derived from the Lagrangian of a system
    of two coupled pendulums of equal length (l1 = l2), assuming equal
    masses (m1 = m2) -- under this assumption the angular accelerations
    do not depend on the actual mass values, only on geometry and g.
    Quadratic damping (air resistance), proportional to v*|v| with
    coefficient k, has been added.
"""

import math

from vpython import (
    button,
    canvas,
    color,
    curve,
    cylinder,
    label,
    rate,
    sphere,
    vector,
)

# --- Physical and numerical parameters ----------------------------------
G = 1000.0            # "gravitational acceleration" in scene units
DT = 0.01              # integration step, s
L1 = 100.0             # length of the first pendulum
L2 = 100.0             # length of the second pendulum (visual only:
                       # the equations of motion assume L1 == L2)
K_DAMPING = 0.01        # quadratic damping coefficient (air resistance)
EPSILON = 1e-4          # initial angle perturbation of the "shadow" system, rad
N_STEPS = 20000          # how many simulation steps to run after start

# --- Trail (trajectory trace) parameters ---------------------------------
TRAIL_MAX_POINTS = 250   # how many recent trail points are kept on screen
TRAIL_FADE_EVERY = 2     # recompute the fade gradient every N simulation
                         # steps (keeps the animation smooth while still
                         # limiting the number of color updates per second)
BACKGROUND_COLOR = color.white  # trail points fade towards this color


def runge_kutta_step(x, y, h, func):
    """One step of the 4th-order Runge-Kutta method for y' = func(x, y)."""
    c0 = func(x, y)
    c1 = func(x + h, y + h * c0 / 2)
    c2 = func(x + h / 2, y + h * c1 / 2)
    c3 = func(x + h, y + h * c2)
    return y + h / 6 * (c0 + 2 * c1 + 2 * c2 + c3)


def calculate_step(fi1, fi2, v1, v2, dt=DT, g=G, l1=L1, k=K_DAMPING):
    """One evolution step of the state (fi1, fi2, v1, v2) of the double pendulum."""
    d_fi = fi2 - fi1

    def func1(_fi1, _v1):
        a1 = (
            v2 ** 2 * math.sin(d_fi)
            + _v1 ** 2 * math.sin(2 * d_fi) / 2
            - g / l1 * (2 * math.sin(_fi1) - math.sin(fi2) * math.cos(d_fi))
        ) / (1 + math.sin(d_fi) ** 2) - k * _v1 * abs(_v1)
        return a1

    def func2(_fi2, _v2):
        a2 = (
            -g / l1 * math.sin(_fi2)
            - v1 ** 2 * math.sin(d_fi)
            - func1(fi1, v1) * math.cos(d_fi)
            - k * _v2 * abs(_v2)
        )
        return a2

    v1_new = runge_kutta_step(fi1, v1, dt, func1)
    v2_new = runge_kutta_step(fi2, v2, dt, func2)
    fi1_new = fi1 + v1_new * dt
    fi2_new = fi2 + v2_new * dt
    return fi1_new, fi2_new, v1_new, v2_new


def bob_positions(fi1, fi2, l1=L1, l2=L2):
    """Cartesian coordinates of the first and second bob's pivot point."""
    point1 = vector(l1 * math.sin(fi1), -l1 * math.cos(fi1), 0)
    point2 = point1 + vector(l2 * math.sin(fi2), -l2 * math.cos(fi2), 0)
    return point1, point2


class FadingTrail:
    """
    A trajectory trail that keeps only the most recent points and fades
    older points towards the background color, so past trajectory
    segments gradually disappear instead of being cut off abruptly.

    Implemented as a single `curve` object (much cheaper than one shape
    per point) whose per-vertex colors are periodically recomputed.
    """

    def __init__(self, trail_color, max_points=TRAIL_MAX_POINTS):
        self.trail_color = trail_color
        self.max_points = max_points
        self.curve = curve(radius=1.2)
        self.n_points = 0
        self.enabled = True
        self._step_counter = 0

    def add_point(self, pos):
        if not self.enabled:
            return
        self.curve.append(pos=pos, color=self.trail_color)
        self.n_points += 1
        if self.n_points > self.max_points:
            self.curve.pop(0)
            self.n_points -= 1

        self._step_counter += 1
        if self._step_counter >= TRAIL_FADE_EVERY:
            self._step_counter = 0
            self._refresh_fade()

    def _refresh_fade(self):
        n = self.n_points
        if n < 2:
            return
        for i in range(n):
            # i == 0 is the oldest surviving point (fully faded),
            # i == n - 1 is the newest point (full color).
            t = i / (n - 1)
            faded = self.trail_color * t + BACKGROUND_COLOR * (1 - t)
            self.curve.modify(i, color=faded)

    def clear(self):
        while self.n_points > 0:
            self.curve.pop(0)
            self.n_points -= 1

    def set_enabled(self, enabled):
        self.enabled = enabled
        if not enabled:
            self.clear()


class PendulumView:
    """Visual representation of a single double pendulum on the scene."""

    def __init__(self, fi1, fi2, rod_color, bob_color, with_trail=False):
        point1, point2 = bob_positions(fi1, fi2)
        self.rod1 = cylinder(pos=vector(0, 0, 0), axis=point1, radius=1, color=rod_color)
        self.bob1 = sphere(pos=point1, radius=5, color=bob_color)
        self.rod2 = cylinder(pos=point1, axis=point2 - point1, radius=1, color=rod_color)
        self.bob2 = sphere(pos=point2, radius=5, color=bob_color)
        self.trail = FadingTrail(bob_color) if with_trail else None

    def update(self, fi1, fi2):
        point1, point2 = bob_positions(fi1, fi2)
        self.rod1.axis = point1
        self.bob1.pos = point1
        self.rod2.pos = point1
        self.rod2.axis = point2 - point1
        self.bob2.pos = point2
        if self.trail is not None:
            self.trail.add_point(point2)


def get_angle_from_click(scene, origin):
    """
    Waits for a mouse click on the scene and returns the deflection angle
    from the vertical (fi = 0 corresponds to the pendulum hanging straight
    down from `origin`).
    """
    scene.waitfor("click")
    click_pos = scene.mouse.pos
    direction = click_pos - origin
    # fi is measured from the "down" direction (-Y), clockwise for sin(fi) = x
    angle = math.atan2(direction.x, -direction.y)
    return angle


def setup_scene():
    scene = canvas(
        title="Double pendulum -- click to set the initial angles",
        width=900,
        height=650,
        background=color.white,
        center=vector(0, -L1 - L2 / 2, 0),
        range=L1 + L2 + 50,
    )
    instructions = label(
        pos=vector(0, L1 * 0.6, 0),
        text="Click #1: angle of the first pendulum",
        box=False,
        height=16,
        color=color.black,
    )
    return scene, instructions


def dual_pendulum():
    scene, instructions = setup_scene()
    pivot = vector(0, 0, 0)

    # --- Interactive setup of the initial angles with the mouse ----------
    fi1_0 = get_angle_from_click(scene, pivot)
    instructions.text = "Click #2: angle of the second pendulum"
    point1_preview, _ = bob_positions(fi1_0, fi1_0)
    fi2_0 = get_angle_from_click(scene, point1_preview)
    instructions.text = (
        "Simulation running. Red is your trajectory, "
        f"blue is the same system with the angle perturbed by {EPSILON:.0e} rad"
    )

    v1_0 = v2_0 = 0.0

    # "Shadow" system: identical setup, but the first pendulum's angle
    # differs by a vanishingly small EPSILON -- this is what demonstrates
    # chaos.
    fi1_0_shadow = fi1_0 + EPSILON
    fi2_0_shadow = fi2_0
    v1_0_shadow = v2_0_shadow = 0.0

    main_view = PendulumView(fi1_0, fi2_0, color.red, color.red, with_trail=True)
    shadow_view = PendulumView(
        fi1_0_shadow, fi2_0_shadow, color.blue, color.blue, with_trail=True
    )

    trails_enabled = {"value": True}

    def toggle_trails(b):
        trails_enabled["value"] = not trails_enabled["value"]
        main_view.trail.set_enabled(trails_enabled["value"])
        shadow_view.trail.set_enabled(trails_enabled["value"])
        b.text = "Show trails" if not trails_enabled["value"] else "Hide trails"

    scene.append_to_caption("\n")
    button(text="Hide trails", bind=toggle_trails)

    fi1, fi2, v1, v2 = fi1_0, fi2_0, v1_0, v2_0
    fi1_s, fi2_s, v1_s, v2_s = fi1_0_shadow, fi2_0_shadow, v1_0_shadow, v2_0_shadow

    for _ in range(N_STEPS):
        rate(1 / DT)  # sync with real time (frames per second = 1/DT)
        fi1, fi2, v1, v2 = calculate_step(fi1, fi2, v1, v2)
        fi1_s, fi2_s, v1_s, v2_s = calculate_step(fi1_s, fi2_s, v1_s, v2_s)
        main_view.update(fi1, fi2)
        shadow_view.update(fi1_s, fi2_s)


if __name__ == "__main__":
    dual_pendulum()
