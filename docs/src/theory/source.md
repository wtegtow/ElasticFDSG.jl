# Source Injection

A point source at an arbitrary position ``\mathbf{x}_s`` is distributed onto the grid with the cubic Lagrange weights ``w_n`` of the off-grid interpolation scheme,
evaluated on the grid of each field the source acts on. Amplitude and time dependence are separated into a mechanism and a source time function.

## Moment tensor sources

The implementation of a moment tensor within the staggered-grid scheme requires care, because the normal and shear components act at different positions.
Each component is injected as a stress glut into its own stress field, after the stress update:

```math
\sigma_{ij(I_n)}^{n+1} \leftarrow \sigma_{ij(I_n)}^{n+1} - \frac{\Delta t}{\Delta V} \, M_0 \, \hat{M}_{ij} \, \dot{s}^{n+\frac{1}{2}} \, w_n,
```

where ``\Delta V`` is the volume of a grid cell (``\Delta x \Delta z`` in 2D, ``\Delta x \Delta y \Delta z`` in 3D), ``\dot{s}`` is the time derivative of the source time function, and ``I_n``, ``w_n`` are the interpolation nodes and weights of ``\mathbf{x}_s`` on the grid of ``\sigma_{ij}``.
The normal components ``\hat{M}_{xx}``, ``\hat{M}_{yy}``, ``\hat{M}_{zz}`` share the grid of the normal stresses, while each shear component uses the grid of its shear stress.

If the source lies on a normal-stress node, the normal components act on that single node, and the shear components are distributed symmetrically over the surrounding shear-stress nodes. The interpolation weights extend this to off-grid source positions.

## Force sources

A point force acts on the particle velocities. It is injected after the velocity update as a body force:

```math
v_{i(I_n)}^{n+\frac{1}{2}} \leftarrow v_{i(I_n)}^{n+\frac{1}{2}} + \frac{\Delta t}{\rho \, \Delta V} \, F_0 \, \hat{f}_i \, s^{n} \, w_n,
```

where ``F_0`` is the force amplitude, ``\hat{f}_i`` the normalized force direction, ``\rho`` the density at the grid point nearest to the source, ``s`` the source time function, and ``I_n``, ``w_n`` the interpolation nodes and weights on the grid of ``v_i``.