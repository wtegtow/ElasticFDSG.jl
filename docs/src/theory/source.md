# Source Injection

A point source at an arbitrary position ``\mathbf{x}_s`` is distributed onto the grid with the cubic Lagrange weights ``w_n`` of the [off-grid interpolation](scheme.md#Off-grid-interpolation),
evaluated on the grid of each field the source acts on. Amplitude and time dependence are separated into a mechanism and a source time function.

## Source time function

The source time function ``s(t)`` is either a Ricker wavelet or the first derivative of a Gaussian,

```math
s_{\mathrm{ricker}}(t) = \big(1 - 2a (t - t_s)^2\big)\, e^{-a (t - t_s)^2}, \qquad
s_{\mathrm{gauss1d}}(t) = -2a (t - t_s)\, e^{-a (t - t_s)^2}, \qquad
a = (\pi f_{\mathrm{dom}})^2,
```

where ``f_{\mathrm{dom}}`` is the dominant frequency and ``t_s`` the center time of the wavelet. Both are normalized to a peak amplitude of 1.
The time derivative ``\dot{s}`` is computed by a forward difference, so that it is centered at the half time steps:

```math
\dot{s}^{n+\frac{1}{2}} = \frac{s^{n+1} - s^{n}}{\Delta t}.
```

The wavelet should start at zero amplitude, i.e., ``t_s \gtrsim 1.25 / f_{\mathrm{dom}}``. Otherwise, a warning is printed, since a truncated wavelet can cause numerical artifacts.

## Moment tensor sources

The implementation of a moment tensor within the staggered-grid scheme requires care, because the normal and shear components act at different positions.
Each component is injected as a stress glut into its own stress field, after the stress update:

```math
\sigma_{ij(I_n)}^{n+1} \leftarrow \sigma_{ij(I_n)}^{n+1} - \frac{\Delta t}{\Delta V} \, M_0 \, \hat{M}_{ij} \, \dot{s}^{n+\frac{1}{2}} \, w_n,
```

where ``\Delta V`` is the volume of a grid cell (``\Delta x \Delta z`` in 2D, ``\Delta x \Delta y \Delta z`` in 3D), and ``I_n``, ``w_n`` are the interpolation nodes and weights of ``\mathbf{x}_s`` on the grid of ``\sigma_{ij}``.
The normal components ``\hat{M}_{xx}``, ``\hat{M}_{yy}``, ``\hat{M}_{zz}`` share the grid of the normal stresses, while each shear component uses the grid of its shear stress.

If the source lies on a normal-stress node, the normal components act on that single node, and the shear components are distributed symmetrically over the surrounding shear-stress nodes,
similar to the approach of Shi et al. (2018). The interpolation weights extend this to arbitrary source positions.

Three ways to define the moment tensor are available:

- **Moment tensor**: the components ``\hat{M}_{ij}`` and the scalar moment ``M_0`` are given directly.
- **Explosion**: an isotropic source with ``\hat{M}_{ij} = \delta_{ij}`` and amplitude ``M_0``.
- **Double couple** (3D only): the moment tensor follows from strike ``\phi``, dip ``\delta`` and rake ``\lambda`` (Aki & Richards, 2002), with ``x`` pointing north, ``y`` east and ``z`` down:

```math
\begin{aligned}
\hat{M}_{xx} &= -\big(\sin\delta \cos\lambda \sin 2\phi + \sin 2\delta \sin\lambda \sin^2\phi\big) \\
\hat{M}_{xy} &= \sin\delta \cos\lambda \cos 2\phi + \tfrac{1}{2} \sin 2\delta \sin\lambda \sin 2\phi \\
\hat{M}_{xz} &= -\big(\cos\delta \cos\lambda \cos\phi + \cos 2\delta \sin\lambda \sin\phi\big) \\
\hat{M}_{yy} &= \sin\delta \cos\lambda \sin 2\phi - \sin 2\delta \sin\lambda \cos^2\phi \\
\hat{M}_{yz} &= -\big(\cos\delta \cos\lambda \sin\phi - \cos 2\delta \sin\lambda \cos\phi\big) \\
\hat{M}_{zz} &= \sin 2\delta \sin\lambda.
\end{aligned}
```

## Force sources

A point force acts on the particle velocities. It is injected after the velocity update as a body force:

```math
v_{i(I_n)}^{n+\frac{1}{2}} \leftarrow v_{i(I_n)}^{n+\frac{1}{2}} + \frac{\Delta t}{\rho \, \Delta V} \, F_0 \, \hat{f}_i \, s^{n} \, w_n,
```

where ``F_0`` is the force amplitude, ``\hat{f}_i`` the normalized force direction, ``\rho`` the density at the grid point nearest to the source, and ``I_n``, ``w_n`` the interpolation nodes and weights on the grid of ``v_i``.

## 2D sources

In 2D, a point source represents a line source, infinitely extended along ``y``. Amplitudes are therefore given per unit length (N·m/m for moment tensors, N/m for forces),
and only the in-plane components ``\hat{M}_{xx}``, ``\hat{M}_{xz}``, ``\hat{M}_{zz}`` or ``\hat{f}_x``, ``\hat{f}_z`` are used.
