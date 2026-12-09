# Anisotropy

The subsurface is described by a heterogeneous velocity model on a uniform grid. Instead of the stiffness coefficients ``C_{ij}``, the model is specified in terms of
vertical velocities, density and dimensionless anisotropy parameters: Thomsen (1986) parameters for VTI media and Tsvankin (1997) parameters for orthorhombic media.
These parameters are internally converted to the stiffness tensor at every grid point.

| Dimension | Model        | Parameters                                                                                    |
|:----------|:-------------|:----------------------------------------------------------------------------------------------|
| 2D        | isotropic    | ``V_{P0}, V_{S0}, \rho``                                                                      |
| 2D        | VTI          | ``V_{P0}, V_{S0}, \rho, \varepsilon, \delta``                                                 |
| 3D        | isotropic    | ``V_{P0}, V_{S0}, \rho``                                                                      |
| 3D        | VTI          | ``V_{P0}, V_{S0}, \rho, \varepsilon, \delta, \gamma``                                         |
| 3D        | orthorhombic | ``V_{P0}, V_{S0}, \rho, \varepsilon_1, \varepsilon_2, \gamma_1, \gamma_2, \delta_1, \delta_2, \delta_3`` |

The layout of the model array is described in [Velocity Model](../userguide/velmod.md).

## 2D: VTI and isotropic media

In 2D, only the ``x``–``z`` plane is modeled, which requires ``C_{11}``, ``C_{13}``, ``C_{33}`` and ``C_{55}``. With the Thomsen (1986) parameters

```math
V_{P0} = \sqrt{C_{33}/\rho}, \qquad
V_{S0} = \sqrt{C_{55}/\rho}, \qquad
\varepsilon = \frac{C_{11} - C_{33}}{2 C_{33}}, \qquad
\delta = \frac{(C_{13} + C_{55})^2 - (C_{33} - C_{55})^2}{2 C_{33} (C_{33} - C_{55})},
```

the stiffness coefficients used by the solver are

```math
C_{33} = \rho V_{P0}^2, \qquad
C_{55} = \rho V_{S0}^2, \qquad
C_{11} = (1 + 2\varepsilon)\, C_{33}, \qquad
C_{13} = \sqrt{2 C_{33} (C_{33} - C_{55})\, \delta + (C_{33} - C_{55})^2} - C_{55}.
```

An isotropic model sets ``\varepsilon = \delta = 0``.

## 3D: Orthorhombic media

The most general 3D model is orthorhombic, with symmetry planes aligned to the coordinate planes.
Following Tsvankin (1997), the superscripts of the anisotropy parameters denote the normal of the symmetry plane they refer to:

```math
\begin{aligned}
V_{P0} &= \sqrt{C_{33}/\rho}, &
V_{S0} &= \sqrt{C_{55}/\rho}, \\
\varepsilon_1 &= \frac{C_{22} - C_{33}}{2 C_{33}}, &
\varepsilon_2 &= \frac{C_{11} - C_{33}}{2 C_{33}}, \\
\gamma_1 &= \frac{C_{66} - C_{55}}{2 C_{55}}, &
\gamma_2 &= \frac{C_{66} - C_{44}}{2 C_{44}}, \\
\delta_1 &= \frac{(C_{23} + C_{44})^2 - (C_{33} - C_{44})^2}{2 C_{33} (C_{33} - C_{44})}, &
\delta_2 &= \frac{(C_{13} + C_{55})^2 - (C_{33} - C_{55})^2}{2 C_{33} (C_{33} - C_{55})}, \\
\delta_3 &= \frac{(C_{12} + C_{66})^2 - (C_{11} - C_{66})^2}{2 C_{11} (C_{11} - C_{66})}.
\end{aligned}
```

``V_{P0}`` is the vertical P-wave velocity and ``V_{S0}`` the vertical velocity of the S-wave polarized along ``x``.
Inverting these definitions gives the stiffness coefficients used by the solver:

```math
\begin{aligned}
C_{33} &= \rho V_{P0}^2, \qquad C_{55} = \rho V_{S0}^2, \\
C_{11} &= (1 + 2\varepsilon_2)\, C_{33}, \qquad C_{22} = (1 + 2\varepsilon_1)\, C_{33}, \\
C_{66} &= (1 + 2\gamma_1)\, C_{55}, \qquad C_{44} = \frac{C_{66}}{1 + 2\gamma_2}, \\
C_{13} &= \sqrt{2 C_{33} (C_{33} - C_{55})\, \delta_2 + (C_{33} - C_{55})^2} - C_{55}, \\
C_{23} &= \sqrt{2 C_{33} (C_{33} - C_{44})\, \delta_1 + (C_{33} - C_{44})^2} - C_{44}, \\
C_{12} &= \sqrt{2 C_{11} (C_{11} - C_{66})\, \delta_3 + (C_{11} - C_{66})^2} - C_{66}.
\end{aligned}
```

## 3D: VTI and isotropic media

VTI (vertical symmetry axis) and isotropic media are special cases of orthorhombic media. A 3D VTI model with Thomsen parameters ``\varepsilon``, ``\delta``, ``\gamma`` corresponds to

```math
\varepsilon_1 = \varepsilon_2 = \varepsilon, \qquad
\delta_1 = \delta_2 = \delta, \qquad
\gamma_1 = \gamma_2 = \gamma, \qquad
\delta_3 = 0,
```

which gives ``C_{11} = C_{22}``, ``C_{44} = C_{55}`` and ``C_{12} = C_{11} - 2 C_{66}``. An isotropic model sets all anisotropy parameters to zero.

## Velocity bounds

The time step, the absorbing boundaries and the dispersion check require the maximum and minimum phase velocities of the model.
They are computed from the stiffness tensors by evaluating the qP and qSV phase velocities in each symmetry plane for propagation angles ``\theta \in [0, \pi/2]``
from the vertical axis. For the ``x``–``z`` plane:

```math
2 \rho v^2 = (C_{11} + C_{55}) \sin^2\theta + (C_{33} + C_{55}) \cos^2\theta
\pm \sqrt{\big((C_{11} - C_{55}) \sin^2\theta - (C_{33} - C_{55}) \cos^2\theta\big)^2 + 4 (C_{13} + C_{55})^2 \sin^2\theta \cos^2\theta},
```

where the plus sign gives qP and the minus sign qSV. The ``y``–``z`` and ``x``–``y`` planes follow analogously with ``(C_{22}, C_{33}, C_{44}, C_{23})`` and ``(C_{11}, C_{22}, C_{66}, C_{12})``.
In 3D, the SH velocities ``\sqrt{C_{44}/\rho}``, ``\sqrt{C_{55}/\rho}``, ``\sqrt{C_{66}/\rho}`` are included as well.
Fluid regions (``V_{S0} \approx 0``) are ignored for the minimum velocity.

## Storage of the stiffness tensors

In heterogeneous models, the stiffness tensor must in principle be stored for every grid point, which requires up to nine arrays of the size of the grid plus the density.
In practice, however, many grid points share identical material properties, such as in layered models or models composed of a moderate number of distinct rock types.
To reduce memory consumption, only the unique stiffness tensors are stored, and each grid point holds an integer index to its stiffness tensor.
