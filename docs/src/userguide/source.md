# Source

A simulation has one point source. It is defined in the `source` section of the configuration:

| Key                  | Type     | Description |
|:---------------------|:---------|:------------|
| `location`           | `Dict`   | Source position `x`, `z` (and `y` in 3D) [m]. |
| `wavelet_type`       | `String` | `"ricker"` or `"gauss1d"`. |
| `dominant_frequency` | `Real`   | Dominant frequency ``f_{\mathrm{dom}}`` of the wavelet [Hz]. |
| `wavelet_center`     | `Real`   | Time of the wavelet peak ``t_s`` [s]. |
| `mechanism`          | `Dict`   | `moment_tensor`, `explosion`, `double_couple` or `force`. |

## Location

```julia
"location" => Dict("x" => 1500.0, "z" => 600.0)                  # 2D
"location" => Dict("x" => 1000.0, "y" => 1000.0, "z" => 1000.0)  # 3D
```

## Wavelet

| `wavelet_type` | Source time function |
|:---------------|:---------------------|
| `"ricker"`     | Ricker wavelet (second derivative of a Gaussian) |
| `"gauss1d"`    | First derivative of a Gaussian |

The `wavelet_center` should be at least ``1.25 / f_{\mathrm{dom}}``, so that the wavelet starts at zero amplitude. Otherwise, a warning is printed.

## Mechanisms

The following mechanism are available:

### Force

Point forces act on the velocity components. The direction fx,(fy),fz is normalized internally.

```julia
"mechanism" => Dict("force" => Dict("amplitude" => 1e9, "fx" => 0.0, "fz" => 1.0))                # 2D
"mechanism" => Dict("force" => Dict("amplitude" => 1e9, "fx" => 0.0, "fy" => 0.0, "fz" => 1.0))   # 3D
```


### Moment tensor

Moment tensor sources act on the stress components.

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

```julia
"mechanism" => Dict("explosion" => Dict("amplitude" => 1e13))
```

### Double couple (3D only)

Convention ``x`` pointing north, ``y`` east and ``z`` down.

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