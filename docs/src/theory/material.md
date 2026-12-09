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


## 2D: VTI and isotropic media

The most general 2D model is VTI, with symmetry planes aligned to the coordinate planes.
The stiffness coefficients are related to the Thomsen parameter:

```math
C_{33} = \rho V_{P0}^2, \qquad
C_{55} = \rho V_{S0}^2, \qquad
C_{11} = (1 + 2\varepsilon)\, C_{33}, \qquad
C_{13} = \sqrt{2 C_{33} (C_{33} - C_{55})\, \delta + (C_{33} - C_{55})^2} - C_{55}.
```

An isotropic model sets ``\varepsilon = \delta = 0``.

## 3D: Orthorhombic media

The most general 3D model is orthorhombic, with symmetry planes aligned to the coordinate planes.
The stiffness coefficients are related to the Tsvankin parameter:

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

VTI and isotropic media are special cases of orthorhombic media. A 3D VTI model with Thomsen parameters ``\varepsilon``, ``\delta``, ``\gamma`` corresponds to

```math
\varepsilon_1 = \varepsilon_2 = \varepsilon, \qquad
\delta_1 = \delta_2 = \delta, \qquad
\gamma_1 = \gamma_2 = \gamma, \qquad
\delta_3 = 0,
```

An isotropic model sets all anisotropy parameters to zero.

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
