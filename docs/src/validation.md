# Validation

ElasticFDSG is validated against analytical solutions in homogeneous isotropic media. This page shows two validation experiments, one for point sensors and one for DAS. The scripts of both experiments are in the `examples/` folder:

| Script                            | Validates |
|:----------------------------------|:----------|
| `examples/05_validation_sensors.jl` | moment tensor sources and point sensors |
| `examples/06_validation_das.jl`     | DAS strain and the gauge length response |


## Moment tensor sources

The first experiment tests the moment tensor source and the off-grid interpolation of sources and receivers.
Source and receivers were placed between grid nodes. Three simulations were carried out for an isotropic (ISO), a double-couple (DC) and a compensated linear vector dipole (CLVD) source:

```math
\hat{M}_{\mathrm{ISO}} = \begin{bmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{bmatrix}, \qquad
\hat{M}_{\mathrm{DC}} = \begin{bmatrix} 0 & 0 & 1 \\ 0 & 0 & 0 \\ 1 & 0 & 0 \end{bmatrix}, \qquad
\hat{M}_{\mathrm{CLVD}} = \begin{bmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & -2 \end{bmatrix}.
```

The numerical velocity seismograms are compared with the analytical solution for a moment tensor point source in a homogeneous medium, including near-, intermediate- and far-field terms (Aki & Richards, 2002, eq. 4.29).
The agreement is quantified with two metrics:

- The normalized cross-correlation coefficient measures the similarity of the waveforms in shape and phase:
  ```math
  \mathrm{CC} = \frac{\sum_n v_n^{\mathrm{ana}} \, v_n^{\mathrm{num}}}{\sqrt{\sum_n (v_n^{\mathrm{ana}})^2} \sqrt{\sum_n (v_n^{\mathrm{num}})^2}},
  ```
  where ``v_n^{\mathrm{ana}}`` and ``v_n^{\mathrm{num}}`` are the analytical and numerical samples.
- The amplitude ratio in decibels measures the relative difference of the peak amplitudes:
  ```math
  \mathrm{AR} = 20 \log_{10} \left( \frac{\max |v^{\mathrm{num}}|}{\max |v^{\mathrm{ana}}|} \right).
  ```

![Numerical (blue) and analytical (red, dashed) velocity seismograms for the ISO, DC and CLVD sources (columns) and the components vx, vy, vz (rows). Each trace is normalized.](assets/validation_sensors.png)

For all sources and components, the numerical and analytical seismograms are in good agreement, with cross-correlation coefficients above 0.997 and amplitude ratios within 0.1 dB.
This validates the radiation patterns of the moment tensor sources and the interpolation of sources and receivers between grid nodes.

## DAS gauge length

The second experiment tests the DAS receivers. It reproduces the gauge length analysis of Dean et al. (2017, Figs. 8 and 9) for a P-wave that travels along a straight fiber.
The gauge length ``L`` averages the strain along the fiber over a moving window of length ``L``. This makes it a filter in wavenumber ``k = 1/\lambda`` along the fiber, with the response ``|\operatorname{sinc}(k L)|``.
The experiment tests whether the numerical gauge length averaging reproduces this wavenumber filter.
For a plane wave with velocity ``v`` along the fiber, ``k = f / v``, and the response in frequency is

```math
H(f) = \left| \operatorname{sinc}\!\left(\frac{f L}{v}\right) \right|, \qquad \operatorname{sinc}(x) = \frac{\sin(\pi x)}{\pi x},
```
which suppresses wavelengths ``v / f`` close to ``L`` and has its first zero at ``f = v / L`` (Dean et al., 2017).

With a `gauss1d` source wavelet, the fiber strain of the P-wave is a 40 Hz Ricker wavelet. The fiber with a gauge length of 1 m serves as the reference for a point measurement.
The strain is obtained by integrating the recorded strain rate over time, and the P-wave is evaluated at the channel at ``z = 620`` m, i.e., 600 m below the source.



![Left: Ricker amplitude spectrum and gauge length response H(f). Middle: change of the gauge length ΔL over time. Right: amplitude spectra of ΔL. Colored lines are the analytical plane-wave solutions, black dashed lines the numerical results.](assets/validation_das.png)

The numerical results reproduce the analytical gauge length response, the waveforms and the spectra of all gauge lengths, including the notches at ``f = v / L``.
The remaining small differences originate from the point source, which the plane-wave theory does not include:

- geometrical spreading: the two ends of a gauge see amplitudes that differ by about ``L / r``, which makes the waveforms slightly asymmetric,
- near-field terms of the point force, which are of the order ``\lambda / (2 \pi r)``.

Both decrease with the distance ``r`` between source and channel.