# Receivers & DAS

All receivers read the wavefield through the [off-grid interpolation](scheme.md#Off-grid-interpolation): a value at an arbitrary position is a weighted sum over the ``4^D`` surrounding nodes of the respective field grid,

```math
f(\mathbf{x}) \approx \sum_{n} w_n \, f_{(I_n)}.
```

The interpolation stencils are computed once before the simulation, and the receivers are evaluated directly on the compute device at every time step.
Due to the leapfrog scheme, velocities are recorded at the half time steps ``t^{n+1/2}`` and stresses at the full time steps ``t^{n}``.

## Point sensors

Point sensors record any field (``v_x``, ``v_y``, ``v_z``, ``\sigma_{xx}``, …) at arbitrary positions. Each field is interpolated on its own staggered grid, so all requested fields refer to the same physical position.

## Snapshots

Snapshots store fields at selected time steps on the nodes of the velocity model, either for the whole physical domain or, in 3D, for planes at fixed coordinates.
Along axes where a field is staggered, the values are interpolated to the model nodes with the 1D Lagrange weights. Along the other axes, the field already sits on the model nodes and is copied.

## DAS

Distributed acoustic sensing (DAS) measures the axial strain (or strain rate) of an optical fiber, averaged over a gauge length ``L``.
A fiber is given as a sequence of equally spaced channel positions, which defines a polyline with arc length ``s`` and piecewise constant unit tangent ``\mathbf{t}(s)``.

### Axial strain rate

The strain rate tensor is the symmetric part of the velocity gradient, ``\dot{\varepsilon}_{ij} = \tfrac{1}{2}(\partial_j v_i + \partial_i v_j)``.
Its component along the fiber is

```math
\dot{\varepsilon}_{tt} = t_i \, \dot{\varepsilon}_{ij} \, t_j = \mathbf{t} \cdot \frac{\partial \mathbf{v}}{\partial s},
```

i.e., the change of the tangential velocity along the fiber.

### Gauge length

A DAS channel at arc length ``s_c`` does not measure the strain rate at a point, but its average over the gauge window ``[s_c - L/2, \, s_c + L/2]``:

```math
\bar{\dot{\varepsilon}}(s_c) = \frac{1}{L} \int_{s_c - L/2}^{s_c + L/2} \mathbf{t}(s) \cdot \frac{\partial \mathbf{v}}{\partial s} \, \mathrm{d}s.
```

On a straight piece ``[a, b]`` of the window, ``\mathbf{t}`` is constant and the integral reduces to a velocity difference. Summing over all straight pieces ``p`` of the window gives

```math
\bar{\dot{\varepsilon}}(s_c) = \frac{1}{L} \sum_{p} \mathbf{t}_p \cdot \big( \mathbf{v}(b_p) - \mathbf{v}(a_p) \big).
```

The strain rate of a channel thus only requires the particle velocities at the start and end points of the straight pieces of its gauge window, which are interpolated from the velocity grids.
No numerical derivative along the fiber is needed, and the fiber can follow an arbitrary path, such as a deviated or horizontal well.
Channels whose gauge window extends beyond the ends of the fiber are not defined and set to `NaN`.

The gauge length acts as a spatial low-pass filter: wavelengths along the fiber that are close to or shorter than ``L`` are attenuated or suppressed (Dean et al., 2017; Lindsey et al., 2020).
The output is the strain rate (in 1/s). Strain can be obtained by integrating over time in post-processing.
