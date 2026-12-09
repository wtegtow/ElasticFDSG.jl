# Receivers & DAS

All receivers read the wavefield through the off-grid interpolation:

```math
f(\mathbf{x}) \approx \sum_{n} w_n \, f_{(I_n)}.
```

Due to the leapfrog scheme, velocities are recorded at the half time steps ``t^{n+1/2}`` and stresses at the full time steps ``t^{n}``.

## Point sensors

Point sensors simple record any field (``v_x``, ``v_y``, ``v_z``, ``\sigma_{xx}``, …) directly on the requested location.


## DAS

Distributed acoustic sensing (DAS) measures the axial strain (or strain rate) of an optical fiber, measured over a gauge length ``L``.
A fiber is given as a sequence of equally 
spaced channel positions, which defines a polyline with arc length ``s`` and piecewise constant unit tangent ``\mathbf{t}(s)``.

### Straight fiber

A straight piece of fiber from ``\mathbf{a}`` to ``\mathbf{b}`` has length ``\ell = |\mathbf{b} - \mathbf{a}|`` and unit tangent ``\mathbf{t} = (\mathbf{b} - \mathbf{a}) / \ell``.
Its length changes with the difference of the particle velocities at its ends, projected onto the fiber, so its axial strain rate is

```math
\dot{\varepsilon} = \frac{\dot{\ell}}{\ell} = \frac{1}{\ell} \, \mathbf{t} \cdot \big( \mathbf{v}(\mathbf{b}) - \mathbf{v}(\mathbf{a}) \big).
```

### Gauge length and curved fibers

A DAS channel at arc length ``s_c`` measures the strain rate of the fiber piece within its gauge window ``[s_c - L/2, \, s_c + L/2]``.
If the fiber is straight within the window, this is the formula above with ``\ell = L``.
If the fiber bends within the window, the window is split into straight pieces ``p`` from ``\mathbf{a}_p`` to ``\mathbf{b}_p``, and their length changes add up:

```math
\dot{\varepsilon}(s_c) = \frac{1}{L} \sum_{p} \mathbf{t}_p \cdot \big( \mathbf{v}(\mathbf{b}_p) - \mathbf{v}(\mathbf{a}_p) \big).
```

The strain rate of a channel thus only requires the particle velocities at the ends of the straight pieces of its gauge window, which are interpolated from the velocity grids.
Thus, a fiber can follow an arbitrary path, such as a deviated or horizontal well.
Channels whose gauge window extends beyond the ends of the fiber are not defined and set to `NaN`.
The output is strain rate. Strain can be obtained by integrating over time in post-processing.
