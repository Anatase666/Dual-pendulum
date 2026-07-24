# Double Pendulum - Interactive Chaos Simulation

A double pendulum simulation (VPython) where you **set the initial
angles with the mouse** right inside the visualization window, together
with a clear demonstration of sensitivity to initial conditions:
alongside your trajectory (red pendulum), a second, "shadow" trajectory
(blue pendulum) is computed and drawn in real time -- the exact same
system, but with the first pendulum's initial angle deviated by just
10⁻⁴ radians. After a few seconds the two trajectories diverge
completely -- this is deterministic chaos.

The trajectory trails behind both bobs fade gradually rather than
cutting off abruptly, and can be hidden or shown at any time with a
button in the scene.

![double pendulum divergence](https://upload.wikimedia.org/wikipedia/commons/7/78/Double-pendulum.svg)

>  A small terminology note on the problem statement: the double
> pendulum is a classic example of a **nonlinear**, not linear,
> dynamical system. It is precisely the nonlinearity of the coupling
> between the two angles that produces chaos -- in a linear system a
> small perturbation of the initial conditions would only lead to a
> proportionally small divergence of trajectories, not the exponential
> separation you will see in this simulation.

---

## What this is for

This simulation is a useful learning tool when studying:

- **Mechanics of constrained systems** -- the double pendulum is a
  classic example of a system with two degrees of freedom and a
  nontrivial coupling between generalized coordinates.
- **Lagrangian mechanics** -- the equations of motion in the code are
  derived from the system's Lagrangian (see the "Physics and equations
  of motion" section below), not fitted empirically -- a convenient
  starting point for deriving your own version with unequal masses,
  a different kind of air resistance, etc.
- **Numerical modeling of dynamical systems** -- illustrated with the
  4th-order Runge-Kutta method (RK4) for integrating a system of
  second-order nonlinear ODEs.
- **Instability theory and deterministic chaos** -- the exponential
  divergence of two nearly identical trajectories (red and blue) over
  time is a clear demonstration of sensitivity to initial conditions
  (the effect underlying the concept of the "Lyapunov exponent"). By
  changing the starting angles with a mouse click, you can explore on
  the fly how quickly trajectories diverge in different regions of
  phase space -- for example, near the stable equilibrium the
  divergence is barely noticeable, while at large angles (pendulum
  "almost at the top") the system becomes extremely sensitive to
  initial conditions.

---

## Installation and running

```bash
git clone https://github.com/<your-username>/double-pendulum.git
cd double-pendulum

python3 -m venv venv
source venv/bin/activate        # Windows: venv\Scripts\activate

pip install -r requirements.txt

python dual_pendulum.py
```

On startup a browser window will open (VPython renders the scene
through a local web server) with a 3D scene.

### Controls

1. **First mouse click** -- sets the initial deflection angle of the
   first pendulum from the vertical (direction from the pivot point to
   the click location).
2. **Second mouse click** -- sets the initial angle of the second
   pendulum relative to the end of the first one. The simulation starts
   automatically right after this.

The red pair is the pendulum with the angles you chose. The blue pair
is the same system, but with the first pendulum's angle deviated by
10⁻⁴ radians. Each of the lower bobs is followed by a fading trail,
which makes it easy to see how quickly the trajectories diverge. Older
segments of the trail gradually fade towards the background color
instead of being cut off abruptly.

A **"Hide trails" / "Show trails"** button below the scene lets you
toggle the trails on and off at any time -- hiding them clears the
existing trail points completely, and showing them again starts
accumulating a fresh trail from the current position.

Restart the script (`python dual_pendulum.py`) to try other initial
conditions.

---

## Physics and equations of motion

The model is a planar double pendulum: two rigid rods of equal length
`l`, with point masses `m₁` and `m₂` attached at their ends, the first
rod fixed to a stationary pivot.

The equations of motion are derived from the system's Lagrangian

```
L = T - U
```

where `T` is the total kinetic energy of both bobs (accounting for the
fact that the second bob's velocity depends on the angular velocities
of both pendulums), and `U` is the gravitational potential energy. From
the Euler-Lagrange equations

```
d/dt (∂L/∂φ̇ᵢ) − ∂L/∂φᵢ = Qᵢ
```

(where `Qᵢ` is the generalized force of quadratic damping
`-k·φ̇ᵢ·|φ̇ᵢ|`, describing air resistance) two coupled second-order
nonlinear ODEs for the angles `φ₁(t)` and `φ₂(t)` are obtained.

**Important simplification built into the current implementation:** the
acceleration formulas in the code have no explicit dependence on `m₁`
and `m₂` -- that is, the code implicitly assumes **equal masses**
(`m₁ = m₂`) and **equal lengths** (`l₁ = l₂`). If you want to model a
pendulum with an arbitrary mass ratio, you will need to re-derive (or
take from a textbook) the general form of the equations, depending on
`μ = m₂/(m₁+m₂)`, and substitute it into `calculate_step()`.

The system is integrated with the **4th-order Runge-Kutta method** with
step `dt = 0.01` s (see `runge_kutta_step()` in the code).

---

## Repository structure

```
double-pendulum/
├── dual_pendulum.py   # the whole simulation: physics + visuals + mouse input
├── requirements.txt
├── LICENSE
└── README.md
```

---

## Possible improvements

- Move the parameters `G`, `L1`, `L2`, `K_DAMPING`, `EPSILON` into input
  fields on the scene (`vpython.winput`/`slider`) so they can be
  changed without editing the code.
- Add a plot of `|φ₁(t) − φ₁_shadow(t)|` over time on a logarithmic
  scale -- the slope of such a plot can be used to estimate the
  system's Lyapunov exponent.
- Implement the general (not simplified for `m₁ = m₂`) form of the
  equations of motion for pendulums with arbitrary masses and lengths.

---

## License

Released under the [MIT License] (LICENSE) — see the file for details.
