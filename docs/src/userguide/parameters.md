# Choosing Parameters

The accuracy, stability and cost of a simulation depend on a few parameters. This page gives practical guidance; the background is described in [Discretization](../theory/scheme.md#Stability-and-dispersion).
The summary printed before the simulation (`"verbose" => true`) shows the most important numbers, so a quick check is possible before a long run starts.

## Grid spacing

The grid spacing must resolve the shortest wavelength, given by the minimum velocity ``v_{\min}`` of the model (usually the S-wave velocity) and the frequency content of the source.
ElasticFDSG prints a warning if

```math
\Delta h > \frac{v_{\min}}{n_\lambda \, f_{\mathrm{dom}}}, \qquad n_\lambda = 8 \text{ (2D)}, \quad n_\lambda = 12 \text{ (3D)},
```

where ``\Delta h`` is the largest grid spacing and ``f_{\mathrm{dom}}`` the dominant frequency. The summary shows the actual value as *points per wavelength*.

These values are a lower limit. Consider a finer grid if

- waves travel over many wavelengths, since dispersion errors accumulate with distance,
- a low `spatial_derivative_order` is used,
- the high-frequency part of the wavelet matters: a Ricker wavelet has significant energy up to about ``2.5 f_{\mathrm{dom}}``.

The required grid spacing determines the number of grid nodes and thus memory and runtime. Halving the grid spacing in 3D increases the number of nodes by a factor of 8 and, through the time step, the number of time steps by a factor of 2.

## Finite-difference order

`spatial_derivative_order` sets the half-stencil length ``N`` of the spatial operators (1–10).
Higher orders reduce the dispersion error at the same grid spacing, so a coarser grid can be used. In turn, each update reads more neighbors, and ``N`` ghost layers are added at every side.
Beyond a certain order, the error of the time integration dominates and the benefit of higher spatial orders decreases. Orders between 4 and 8 are a good starting point.

## Time step

The time step must satisfy the stability (CFL) condition. A too large `timestep` is reduced automatically to the stable value, with a warning. The summary shows the CFL number of the simulation and its maximum.
The stable time step decreases with the grid spacing and with the maximum velocity of the model.

All receivers record at every time step, so the time step is also the sampling interval of the output.

## Wavelet center

The `wavelet_center` ``t_s`` should be at least ``1.25 / f_{\mathrm{dom}}``, so that the wavelet starts at zero amplitude. Otherwise, the truncated wavelet can cause artifacts.
All arrival times are shifted by ``t_s``.

## Absorbing layers

`pml_layer` sets the number of absorbing grid layers. Thicker layers absorb better but add grid nodes. 10–20 layers work well in most cases.

For some anisotropic models, the PML is intrinsically unstable (see [Stability in anisotropic media](../theory/boundaries.md#Stability-in-anisotropic-media)). ElasticFDSG prints a warning if the model violates the stability conditions.
In practice, sufficiently thick layers often attenuate the affected waves before they become unstable: in a strongly anisotropic layered VTI model, 10 layers led to an unstable simulation, while 25 layers remained stable.
The required thickness needs to be found empirically, e.g. by checking late snapshots for growing amplitudes near the boundaries.

## Simulation time

The `end` time should be long enough for the slowest phase of interest to reach the receivers, but not longer: the runtime grows linearly with the number of time steps.
Waves leaving the domain through absorbing boundaries do not return, but reflecting boundaries and slow phases trapped in low-velocity layers can keep energy in the model for a long time.

## Checklist

Before a long run, check the summary:

- **Points per wavelength**: no warning, and enough for the propagation distance.
- **CFL number**: below its maximum (the time step is reduced automatically otherwise).
- **Memory (device)**: fits on the device, see [GPU & Performance](gpu.md#Memory).
- **Warnings**: about the time step, the wavelet center or the PML stability.

A short test run with a reduced `end` time shows the runtime per time step and allows an estimate for the full simulation.
