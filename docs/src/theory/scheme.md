# Discretization

## Staggered grid

In the staggered-grid method, field quantities are not defined at the same spatial locations but at shifted positions within a grid cell.
This allows central difference operators that exploit the spatial and temporal distribution of velocity and stress fields.
ElasticFDSG uses the *standard* staggered grid shown below, which is the 3D extension of the 2D scheme of Virieux (1986).

![Elementary grid cell of the staggered grid.](../assets/staggergrid.png)

The normal stress components are defined at integer grid points ``(i, j, k)``, the velocity components at face centers, and the shear stress components at edge midpoints.
In 2D, the ``y`` index and the fields ``v_y``, ``\sigma_{yy}``, ``\sigma_{xy}``, ``\sigma_{yz}`` are dropped.

Unlike the conventional approach, ``\rho`` and ``\mathbf{C}`` are not staggered but are defined at the integer grid points, i.e., at the nodes of the velocity model.
This choice is made for practical reasons: otherwise, for heterogeneous orthorhombic models, up to ten material parameters would each have to be given at positions shifted by half a cell, which would be difficult to manage when creating the model.

## Update equations

For a uniform grid with spacings ``\Delta x``, ``\Delta y``, ``\Delta z``, the discrete form of the [velocity–stress equations](equations.md) for the particle velocities is

```math
\begin{aligned}
v_{x(I)}^{n+\frac{1}{2}} &= v_{x(I)}^{n-\frac{1}{2}} + \frac{\Delta t}{\rho_{(I)}} \big(\partial_x \sigma_{xx} + \partial_y \sigma_{xy} + \partial_z \sigma_{xz}\big)\Big|_{(I)}^{n}, & I &= (i-\tfrac{1}{2}, j, k) \\
v_{y(I)}^{n+\frac{1}{2}} &= v_{y(I)}^{n-\frac{1}{2}} + \frac{\Delta t}{\rho_{(I)}} \big(\partial_x \sigma_{xy} + \partial_y \sigma_{yy} + \partial_z \sigma_{yz}\big)\Big|_{(I)}^{n}, & I &= (i, j-\tfrac{1}{2}, k) \\
v_{z(I)}^{n+\frac{1}{2}} &= v_{z(I)}^{n-\frac{1}{2}} + \frac{\Delta t}{\rho_{(I)}} \big(\partial_x \sigma_{xz} + \partial_y \sigma_{yz} + \partial_z \sigma_{zz}\big)\Big|_{(I)}^{n}, & I &= (i, j, k-\tfrac{1}{2})
\end{aligned}
```

and for the stresses

```math
\begin{aligned}
\sigma_{xx(I)}^{n+1} &= \sigma_{xx(I)}^{n} + \Delta t \big(C_{11} \partial_x v_x + C_{12} \partial_y v_y + C_{13} \partial_z v_z\big)\Big|_{(I)}^{n+\frac{1}{2}}, & I &= (i, j, k) \\
\sigma_{yy(I)}^{n+1} &= \sigma_{yy(I)}^{n} + \Delta t \big(C_{12} \partial_x v_x + C_{22} \partial_y v_y + C_{23} \partial_z v_z\big)\Big|_{(I)}^{n+\frac{1}{2}}, & I &= (i, j, k) \\
\sigma_{zz(I)}^{n+1} &= \sigma_{zz(I)}^{n} + \Delta t \big(C_{13} \partial_x v_x + C_{23} \partial_y v_y + C_{33} \partial_z v_z\big)\Big|_{(I)}^{n+\frac{1}{2}}, & I &= (i, j, k) \\
\sigma_{xy(I)}^{n+1} &= \sigma_{xy(I)}^{n} + \Delta t \, C_{66} \big(\partial_x v_y + \partial_y v_x\big)\Big|_{(I)}^{n+\frac{1}{2}}, & I &= (i-\tfrac{1}{2}, j-\tfrac{1}{2}, k) \\
\sigma_{xz(I)}^{n+1} &= \sigma_{xz(I)}^{n} + \Delta t \, C_{55} \big(\partial_x v_z + \partial_z v_x\big)\Big|_{(I)}^{n+\frac{1}{2}}, & I &= (i-\tfrac{1}{2}, j, k-\tfrac{1}{2}) \\
\sigma_{yz(I)}^{n+1} &= \sigma_{yz(I)}^{n} + \Delta t \, C_{44} \big(\partial_y v_z + \partial_z v_y\big)\Big|_{(I)}^{n+\frac{1}{2}}, & I &= (i, j-\tfrac{1}{2}, k-\tfrac{1}{2})
\end{aligned}
```

where ``I`` indexes the respective grid point, the superscript ``n`` denotes the ``n``-th time step, ``\Delta t`` is the time increment, and ``\partial_x``, ``\partial_y``, ``\partial_z`` are central difference operators.
The half-integer offsets indicate the staggered positions of the respective field components.

## Spatial derivatives

On the staggered grid, a derivative is evaluated halfway between the nodes of the differentiated field. For a half-stencil length ``N`` with coefficients ``c_n``, the central difference operator along ``x`` reads

```math
\partial_x f \,\big|_{(i)} \approx \frac{1}{\Delta x} \sum_{n=1}^{N} c_n \big( f_{(i + n - \frac{1}{2})} - f_{(i - n + \frac{1}{2})} \big),
```

and analogously along ``y`` and ``z``. The operator uses ``2N`` points, and ``N`` is set by `spatial_derivative_order` (1–10).
``N = 1`` with ``c_1 = 1`` is the second-order scheme of Virieux (1986). For ``N \geq 2``, ElasticFDSG uses the least-squares optimized coefficients of Liu (2014),
which minimize the dispersion error over a wide wavenumber range instead of maximizing the formal order of accuracy. For ``N = 2`` they are close to the classical fourth-order coefficients ``9/8`` and ``-1/24`` (Levander, 1988).

Because the differences are taken over half a grid spacing, the truncation error is smaller than for the same operator on a co-located grid.

## Time integration

The time integration uses a staggered (leapfrog) scheme: velocities live at half time steps ``t^{n+1/2}``, stresses at full time steps ``t^{n}``, and each field is updated from the other.
This yields second-order accuracy in time with a first-order update formula and without additional solution states. In contrast, higher-order time integration schemes,
such as Runge–Kutta or Newmark methods, require storage of intermediate states, which increases the memory demand (Newmark, 1959; Butcher, 2016).

## Effective material parameters

Since ``\rho`` and ``\mathbf{C}`` are defined at the integer grid points, effective values at the staggered positions are computed from the neighboring grid points:

- **Density** at a velocity node: arithmetic mean of the two neighboring grid points, e.g., ``\rho_{(i-\frac{1}{2},j,k)} = \tfrac{1}{2}(\rho_{(i-1,j,k)} + \rho_{(i,j,k)})``.
- **Shear moduli** at a shear stress node: harmonic mean of the four surrounding grid points, e.g.,
  ```math
  C_{55,(i-\frac{1}{2},j,k-\frac{1}{2})} = 4 \Big( \tfrac{1}{C_{55,(i-1,j,k-1)}} + \tfrac{1}{C_{55,(i,j,k-1)}} + \tfrac{1}{C_{55,(i-1,j,k)}} + \tfrac{1}{C_{55,(i,j,k)}} \Big)^{-1}.
  ```
- **Normal stresses** sit on the grid points and use ``C_{11}, \dots, C_{33}`` directly.

## Stability and dispersion

All finite-difference operators are numerical approximations. They introduce small but accumulating errors with each update of a field, which can cause dispersion and instability.
Detailed analyses of dispersion and stability for this class of methods can be found, for example, in Virieux (1986) and Levander (1988).
To ensure stable and accurate simulations, both the temporal and the spatial discretization must satisfy certain constraints.

For the time increment, the Courant–Friedrichs–Lewy (CFL) condition (Courant et al., 1967) provides a necessary stability criterion. For the staggered leapfrog scheme it reads

```math
\Delta t \leq \frac{\mathcal{C}}{c_{\max} \sum_{n=1}^{N} |c_n| \, \sqrt{\dfrac{1}{\Delta x^2} + \dfrac{1}{\Delta y^2} + \dfrac{1}{\Delta z^2}}},
```

where ``c_{\max}`` is the maximum phase velocity of the model (see [Velocity bounds](material.md#Velocity-bounds)) and ``\mathcal{C} \leq 1`` the Courant number.
ElasticFDSG uses ``\mathcal{C} = 0.85`` as a safety margin. If the given time step violates this condition, it is reduced automatically and a warning is printed.

For the spatial discretization, a common rule of thumb is to use a fixed number of grid points per minimum wavelength ``\lambda_{\min}``:

```math
\Delta x, \Delta y, \Delta z \leq \frac{\lambda_{\min}}{n_{\lambda}} = \frac{v_{\min}}{n_{\lambda} f_{\max}},
```

where ``v_{\min}`` is the minimum phase velocity of the model, ``f_{\max}`` the maximum frequency of the source wavelet, and ``n_\lambda`` the number of points per wavelength (around 10 for low-order operators, fewer for high-order operators).
This criterion can be relaxed to some extent if the propagation distance, measured in wavelengths, remains small. The acceptable limit typically needs to be determined empirically for each configuration.
ElasticFDSG prints a warning if the grid spacing exceeds ``v_{\min} / (n_\lambda f_{\mathrm{dom}})`` with ``n_\lambda = 8`` in 2D and ``n_\lambda = 12`` in 3D, where ``f_{\mathrm{dom}}`` is the dominant frequency of the source.

These conditions impose rather strict limits on high-frequency wavelets in low-velocity media.
For example, modeling a 200 Hz wavelet in a medium with a minimum velocity of 2000 m/s requires a grid spacing of about 1 m, i.e., 1000 grid points per kilometer and direction.
One strategy to counteract this is the use of higher-order spatial operators. At some point, however, the error of the temporal discretization becomes dominant, which limits the benefit of increasing spatial accuracy.

## Off-grid interpolation

Sources and receivers can be placed at arbitrary positions inside the physical domain. Field values at such positions are obtained by cubic Lagrange interpolation on the grid of the respective field,
taking its staggered offset into account. Along one axis, a position ``x`` has the fractional grid index ``\xi`` on the grid of the field, and the four nodes ``i_0, \dots, i_0 + 3`` around ``\xi`` contribute with weights

```math
w_1 = -\frac{(r-1)(r-2)(r-3)}{6}, \quad
w_2 = \frac{r(r-2)(r-3)}{2}, \quad
w_3 = -\frac{r(r-1)(r-3)}{2}, \quad
w_4 = \frac{r(r-1)(r-2)}{6}, \qquad r = \xi - i_0.
```

In 2D and 3D, the weights are tensor products of the 1D weights of every axis, so a value at an arbitrary position is a weighted sum over ``4^2 = 16`` or ``4^3 = 64`` grid nodes:

```math
f(\mathbf{x}) \approx \sum_{n} w_n \, f_{(I_n)}.
```

A position that coincides with a grid node is reproduced exactly (``w = (0, 1, 0, 0)``). Near the edges of the grid, the stencil is shifted inward so that it only uses updated nodes.
The same weights are used to read fields at receivers ([Receivers & DAS](receivers.md)) and, transposed, to distribute a source onto the grid ([Source Injection](source.md)).

## Time loop

One time step from ``t^{n}`` to ``t^{n+1}`` consists of:

1. Update the velocities from ``t^{n-1/2}`` to ``t^{n+1/2}``, including the C-PML memory variables of the stress derivatives.
2. Inject a force source.
3. Record receivers: velocities at ``t^{n+1/2}``, stresses at ``t^{n}``.
4. Update the stresses from ``t^{n}`` to ``t^{n+1}``, including the C-PML memory variables of the velocity derivatives.
5. Inject a moment tensor source.

All updates are local stencil operations and run in parallel on CPU threads or GPUs.
