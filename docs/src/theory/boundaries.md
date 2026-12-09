# Absorbing Boundaries

## Domain extension

Starting from the physical domain given by the velocity model, the grid is extended in two stages:

1. ``N_{\mathrm{PML}}`` absorbing layers are appended at each boundary marked as `absorbing` (`pml_layer` in the configuration).
2. ``N`` ghost node layers are added beyond, where ``N`` is the half-stencil length of the finite-difference operator (`spatial_derivative_order`). They allow the stencils to be evaluated at all updated grid points, including those next to the edges.

For example, a 10th-order operator (``N = 10``) and 20 PML layers add 30 grid points at each absorbing boundary.
Both the PML and the ghost node layers take the material properties of the nearest grid point of the physical domain.
This nearest-neighbor extrapolation avoids artificial interfaces that could generate spurious reflections.

![Domain extension. The physical domain (center) is surrounded by N_PML absorbing layers, followed by N_g ghost node layers. The top boundary is reflecting since it has no absorbing layers.](../assets/domain.png)

Boundaries marked as `reflecting` receive no absorbing layers, only ghost nodes. The fields in the ghost layers are never updated and remain zero, so waves reaching such a boundary are reflected back into the domain.

## Perfectly matched layer

Without special treatment, waves reaching the boundaries of the computational domain are reflected into the interior.
To simulate wave propagation in an unbounded medium, the boundaries must absorb outgoing waves with minimal reflection.
Among various approaches, the perfectly matched layer (PML) is one of the most effective and widely used techniques.
Originally introduced by Bérenger (1994) for electromagnetic waves, it has since been adapted in several variants to elastic waves, such as split-field (Collino & Tsogka, 2001),
multiaxial (Meza-Fajardo & Papageorgiou, 2008) and convolutional formulations (Komatitsch & Martin, 2007), each with specific advantages and disadvantages.

The underlying idea is to modify the wave equation such that it yields exponentially decaying plane-wave solutions in a complex-valued coordinate region.
Surrounding the physical domain with such a region (the PML), the amplitudes of incident waves decay inside it and cause negligible reflections at the outer boundaries.
By design, the interface between the physical domain and the PML is reflection-free in the continuous case, hence the name perfectly matched layer.

## Convolutional PML

ElasticFDSG uses the unsplit convolutional PML (C-PML) of Komatitsch & Martin (2007) and Martin et al. (2008), due to its low memory requirements and straightforward integration into the velocity–stress scheme.
Each spatial derivative ``\partial_x`` in the update equations is replaced by

```math
\tilde{\partial}_x f = \frac{1}{\kappa_x} \partial_x f + \psi_x,
```

where ``\psi_x`` is a memory variable associated with ``\partial_x f``. It is updated at every time step as

```math
\psi_x \leftarrow b_x \, \psi_x + a_x \, \partial_x f,
```

with the precomputed coefficients

```math
b_x = \exp\!\Big(-\big(\tfrac{d_x}{\kappa_x} + \alpha_x\big) \Delta t\Big), \qquad
a_x = \frac{d_x}{\kappa_x (d_x + \kappa_x \alpha_x)} \, (b_x - 1).
```

The damping profile ``d_x \geq 0`` increases smoothly from zero at the interface to a maximum at the outer edge of the PML:

```math
d_x = d_0 \left(\frac{\ell_x}{L}\right)^p, \qquad
d_0 = -\frac{(p + 1)\, c_{\max}}{2 L} \ln R,
```

where ``\ell_x`` is the distance from the interface, ``L = N_{\mathrm{PML}} \Delta x`` the PML thickness, ``p`` the polynomial degree, ``c_{\max}`` the maximum phase velocity, and ``R`` the theoretical reflection coefficient.
The frequency-shift parameter ``\alpha_x`` decreases linearly from ``\pi f_{\mathrm{dom}}`` at the interface to zero at the outer edge (Festa & Vilotte, 2005; Komatitsch & Martin, 2007), where ``f_{\mathrm{dom}}`` is the dominant frequency of the source.
ElasticFDSG uses ``p = 3``, ``R = 10^{-8}`` and ``\kappa_x = 1``.

The profiles are evaluated at the full and half grid nodes, so every derivative uses the coefficients that match the staggered position of the field it updates.
The derivatives along ``y`` and ``z`` are modified analogously, each with their own coefficients.
The C-PML introduces 8 memory variables in 2D and 18 in 3D, which are only stored for grid points inside the PML.

## Stability in anisotropic media

The PML is known to be intrinsically unstable for certain anisotropic media. Bécache et al. (2003) derived necessary stability conditions for a propagation plane with the reduced stiffness matrix

```math
\hat{\mathbf{C}} =
\begin{bmatrix}
\hat{C}_{11} & \hat{C}_{12} & 0 \\
\hat{C}_{12} & \hat{C}_{22} & 0 \\
0 & 0 & \hat{C}_{33}
\end{bmatrix}:
```

```math
\begin{aligned}
\big((\hat{C}_{12} + \hat{C}_{33})^2 - \hat{C}_{11}(\hat{C}_{22} - \hat{C}_{33})\big)\big((\hat{C}_{12} + \hat{C}_{33})^2 + \hat{C}_{33}(\hat{C}_{22} - \hat{C}_{33})\big) &\leq 0, \\
(\hat{C}_{12} + 2\hat{C}_{33})^2 - \hat{C}_{11}\hat{C}_{22} &\leq 0, \\
(\hat{C}_{12} + \hat{C}_{33})^2 - \hat{C}_{11}\hat{C}_{22} - \hat{C}_{33}^2 &\leq 0.
\end{aligned}
```

For orthorhombic media, the conditions must hold in each of the three coordinate planes, with the stiffness components

| Plane     | ``\hat{C}_{11}`` | ``\hat{C}_{22}`` | ``\hat{C}_{12}`` | ``\hat{C}_{33}`` |
|:----------|:-----------------|:-----------------|:-----------------|:-----------------|
| ``x``–``z`` | ``C_{11}``     | ``C_{33}``       | ``C_{13}``       | ``C_{55}``       |
| ``x``–``y`` | ``C_{11}``     | ``C_{22}``       | ``C_{12}``       | ``C_{66}``       |
| ``y``–``z`` | ``C_{22}``     | ``C_{33}``       | ``C_{23}``       | ``C_{44}``       |

In 2D, only the ``x``–``z`` plane is checked. ElasticFDSG checks these conditions for all stiffness tensors of the model and prints a warning if they are violated.

The instability arises when the slowness surface of the quasi-shear wave is non-convex, which unfortunately occurs for many anisotropic materials of interest, such as shale formations with strong anellipticity.
In such cases, the PML can cause numerical instabilities at the boundaries that may contaminate the entire solution.
In practice, sufficiently thick PML regions are often able to attenuate the affected wave modes before they re-enter the physical domain.
The required thickness needs to be determined empirically for each configuration, balancing stability and computational cost.
