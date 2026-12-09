# Source

A simulation has one point source. It is defined in the `source` section of the [configuration](config.md):

| Key                  | Type     | Description |
|:---------------------|:---------|:------------|
| `location`           | `Dict`   | Source position `x`, `z` (and `y` in 3D) [m]. |
| `wavelet_type`       | `String` | `"ricker"` or `"gauss1d"`. |
| `dominant_frequency` | `Real`   | Dominant frequency ``f_{\mathrm{dom}}`` of the wavelet [Hz]. |
| `wavelet_center`     | `Real`   | Time of the wavelet center ``t_s`` [s]. |
| `mechanism`          | `Dict`   | Exactly one of `moment_tensor`, `explosion`, `double_couple` or `force`. |

## Location

The source can be placed anywhere inside the physical domain given by the [velocity model](velmod.md), also between grid nodes.
It is distributed onto the surrounding grid nodes by interpolation (see [Source Injection](../theory/source.md)).

```julia
"location" => Dict("x" => 1500.0, "z" => 600.0)                  # 2D
"location" => Dict("x" => 1000.0, "y" => 1000.0, "z" => 1000.0)  # 3D
```

## Wavelet

| `wavelet_type` | Source time function |
|:---------------|:---------------------|
| `"ricker"`     | Ricker wavelet (second derivative of a Gaussian) |
| `"gauss1d"`    | First derivative of a Gaussian |

Both are normalized to a peak amplitude of 1. The Ricker wavelet has its spectral peak at ``f_{\mathrm{dom}}`` and significant energy up to about ``2.5\, f_{\mathrm{dom}}``,
which matters for the choice of the grid spacing (see [Choosing Parameters](parameters.md)).

The `wavelet_center` should be at least ``1.25 / f_{\mathrm{dom}}``, so that the wavelet starts at zero amplitude. Otherwise, a warning is printed.
The source time function and its time derivative are stored in the results file.

## Mechanisms

### Moment tensor

A general moment tensor, given by its components and the scalar seismic moment ``M_0`` [N·m]. The components are multiplied by ``M_0`` as given; they are not normalized.

```julia
# 2D
"mechanism" => Dict(
    "moment_tensor" => Dict(
        "seismic_moment" => 1e13,
        "Mxx" => 1.0, "Mxz" => 0.0, "Mzz" => -1.0,
    ),
)

# 3D
"mechanism" => Dict(
    "moment_tensor" => Dict(
        "seismic_moment" => 1e13,
        "Mxx" => 1.0, "Mxy" => 0.0, "Mxz" => 0.0,
        "Myy" => 0.0, "Myz" => 0.0, "Mzz" => -1.0,
    ),
)
```

### Explosion

An isotropic source, ``\hat{M}_{ij} = \delta_{ij}``, with the given amplitude [N·m].

```julia
"mechanism" => Dict("explosion" => Dict("amplitude" => 1e13))
```

### Double couple (3D only)

A shear dislocation given by strike, dip and rake in degrees, following the convention of Aki & Richards (2002) with ``x`` pointing north, ``y`` east and ``z`` down.
The resulting moment tensor is given in [Source Injection](../theory/source.md#Moment-tensor-sources).

```julia
"mechanism" => Dict(
    "double_couple" => Dict(
        "seismic_moment" => 1e13,
        "strike" => 30.0,
        "dip" => 60.0,
        "rake" => -90.0,   # normal faulting
    ),
)
```

### Force

A point force with amplitude [N] and direction. The direction is normalized internally, so only its orientation matters.

```julia
"mechanism" => Dict("force" => Dict("amplitude" => 1e9, "fx" => 0.0, "fz" => 1.0))                # 2D
"mechanism" => Dict("force" => Dict("amplitude" => 1e9, "fx" => 0.0, "fy" => 0.0, "fz" => 1.0))   # 3D
```

## Amplitudes in 2D

A 2D simulation represents a line source that is infinitely extended along ``y``. Seismic moments and force amplitudes are therefore given per unit length (N·m/m and N/m).
2D amplitudes are not directly comparable to those of a 3D point source.
