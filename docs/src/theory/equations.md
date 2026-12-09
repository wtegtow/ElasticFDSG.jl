# Governing Equations

Analytical solutions of the elastodynamic wave equation exist only for simple Earth models, such as homogeneous media.
For more complex and realistic subsurface structures, the wave equation must be solved numerically to generate synthetic seismograms.
A variety of numerical methods exist for this purpose, including finite-difference methods (e.g., Moczo et al., 2014),
spectral element methods (e.g., Komatitsch & Tromp, 1999) and discontinuous Galerkin methods (e.g., Dumbser & Käser, 2006),
each with specific advantages and disadvantages.

ElasticFDSG targets reservoir-scale problems: heterogeneous, anisotropic models on regular grids with extents from several hundred meters to a few kilometers,
high-frequency sources, and receivers (geophones, DAS fibers) at depth. 3D simulations should run with sufficient accuracy and speed on a single machine.
Since 3D problems require significant computational resources, this calls for a method with a good balance between accuracy and computational efficiency.
For instance, a single scalar field on a ``1000 \times 1000 \times 1000`` grid stored in single precision already requires about 3.7 GB of memory,
and in practice many fields and auxiliary variables must be stored at the same time.

Finite-difference methods fulfill these criteria particularly well. They are based on simple local stencil operations, resulting in a single degree of freedom per grid point and compact memory requirements.
Their structured grid layout allows a straightforward implementation and parallelization on GPUs.
For elastic wave propagation, finite-difference methods are often implemented on staggered grids (Virieux, 1986) using the first-order velocity–stress formulation described below.

## Velocity–stress formulation

The conservation of momentum and the time derivative of Hooke's law give a system of first-order equations for the particle velocity ``\mathbf{v}`` and the stress tensor ``\boldsymbol{\sigma}``:

```math
\begin{aligned}
\rho \, \partial_t v_i &= \partial_j \sigma_{ij} + f_i, \\
\partial_t \sigma_{ij} &= C_{ijkl} \, \partial_l v_k - \partial_t M_{ij},
\end{aligned}
```

where ``\rho`` is the mass density, ``C_{ijkl}`` the stiffness tensor, ``f_i`` a body force density, and ``M_{ij}`` a moment tensor density (stress glut) representing a seismic source.
Summation over repeated indices is implied.

For orthorhombic media (and its special cases VTI and isotropic, see [Anisotropy](material.md)) with symmetry planes aligned to the coordinate axes, the stiffness tensor in Voigt notation has nine independent components:

```math
\mathbf{C} =
\begin{bmatrix}
C_{11} & C_{12} & C_{13} & 0 & 0 & 0 \\
C_{12} & C_{22} & C_{23} & 0 & 0 & 0 \\
C_{13} & C_{23} & C_{33} & 0 & 0 & 0 \\
0 & 0 & 0 & C_{44} & 0 & 0 \\
0 & 0 & 0 & 0 & C_{55} & 0 \\
0 & 0 & 0 & 0 & 0 & C_{66}
\end{bmatrix}.
```

## 2D

In 2D, the model is invariant along ``y`` (plane strain) and only the P–SV system in the ``x``–``z`` plane remains, with five unknowns:

```math
\begin{aligned}
\rho \, \partial_t v_x &= \partial_x \sigma_{xx} + \partial_z \sigma_{xz} + f_x \\
\rho \, \partial_t v_z &= \partial_x \sigma_{xz} + \partial_z \sigma_{zz} + f_z \\[4pt]
\partial_t \sigma_{xx} &= C_{11} \partial_x v_x + C_{13} \partial_z v_z - \partial_t M_{xx} \\
\partial_t \sigma_{zz} &= C_{13} \partial_x v_x + C_{33} \partial_z v_z - \partial_t M_{zz} \\
\partial_t \sigma_{xz} &= C_{55} (\partial_x v_z + \partial_z v_x) - \partial_t M_{xz}.
\end{aligned}
```

A source in 2D is a line source, infinitely extended along ``y``. Its amplitude is therefore given per unit length.

## 3D

In 3D, the velocity–stress formulation yields a system of nine coupled first-order equations describing elastic wave propagation in an anisotropic, heterogeneous medium:

```math
\begin{aligned}
\rho \, \partial_t v_x &= \partial_x \sigma_{xx} + \partial_y \sigma_{xy} + \partial_z \sigma_{xz} + f_x \\
\rho \, \partial_t v_y &= \partial_x \sigma_{xy} + \partial_y \sigma_{yy} + \partial_z \sigma_{yz} + f_y \\
\rho \, \partial_t v_z &= \partial_x \sigma_{xz} + \partial_y \sigma_{yz} + \partial_z \sigma_{zz} + f_z \\[4pt]
\partial_t \sigma_{xx} &= C_{11} \partial_x v_x + C_{12} \partial_y v_y + C_{13} \partial_z v_z - \partial_t M_{xx} \\
\partial_t \sigma_{yy} &= C_{12} \partial_x v_x + C_{22} \partial_y v_y + C_{23} \partial_z v_z - \partial_t M_{yy} \\
\partial_t \sigma_{zz} &= C_{13} \partial_x v_x + C_{23} \partial_y v_y + C_{33} \partial_z v_z - \partial_t M_{zz} \\
\partial_t \sigma_{xy} &= C_{66} (\partial_x v_y + \partial_y v_x) - \partial_t M_{xy} \\
\partial_t \sigma_{xz} &= C_{55} (\partial_x v_z + \partial_z v_x) - \partial_t M_{xz} \\
\partial_t \sigma_{yz} &= C_{44} (\partial_y v_z + \partial_z v_y) - \partial_t M_{yz},
\end{aligned}
```

which needs to be solved for the three particle velocity components and the six components of the stress tensor.

## Sources

Point sources at ``\mathbf{x}_s`` enter the equations either as a stress glut (moment tensor) or as a body force:

```math
M_{ij}(\mathbf{x}, t) = M_0 \, \hat{M}_{ij} \, s(t) \, \delta(\mathbf{x} - \mathbf{x}_s),
\qquad
f_i(\mathbf{x}, t) = F_0 \, \hat{f}_i \, s(t) \, \delta(\mathbf{x} - \mathbf{x}_s),
```

where ``M_0`` is the scalar seismic moment, ``\hat{M}_{ij}`` the moment tensor, ``F_0`` the force amplitude, ``\hat{f}_i`` the unit force direction, and ``s(t)`` the normalized source time function.
How these terms are discretized is described in [Source Injection](source.md).

## Conventions

- The ``z`` axis points downward (depth). For double-couple sources, ``x`` points north and ``y`` east (Aki & Richards, 2002).
- Units are SI: m, s, m/s, kg/m³, Pa, N·m.
