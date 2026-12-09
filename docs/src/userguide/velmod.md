# Velocity Model

The velocity model is a single array whose first dimension holds the fields: grid coordinates, velocities, density and, optionally, anisotropy parameters.
The model type follows from the number of fields.

## 2D

A 2D model has the shape `(nfields, nx, nz)`:

| Index | Field   | Unit  | isotropic (5) | VTI (7) |
|:------|:--------|:------|:-------------:|:-------:|
| 1     | `X`     | m     | ✓             | ✓       |
| 2     | `Z`     | m     | ✓             | ✓       |
| 3     | `vp`    | m/s   | ✓             | ✓       |
| 4     | `vs`    | m/s   | ✓             | ✓       |
| 5     | `rho`   | kg/m³ | ✓             | ✓       |
| 6     | `eps`   | –     |               | ✓       |
| 7     | `del`   | –     |               | ✓       |

## 3D

A 3D model has the shape `(nfields, nx, ny, nz)`:

| Index | Field   | Unit  | isotropic (6) | VTI (9) | orthorhombic (13) |
|:------|:--------|:------|:-------------:|:-------:|:-----------------:|
| 1     | `X`     | m     | ✓             | ✓       | ✓                 |
| 2     | `Y`     | m     | ✓             | ✓       | ✓                 |
| 3     | `Z`     | m     | ✓             | ✓       | ✓                 |
| 4     | `vp`    | m/s   | ✓             | ✓       | ✓                 |
| 5     | `vs`    | m/s   | ✓             | ✓       | ✓                 |
| 6     | `rho`   | kg/m³ | ✓             | ✓       | ✓                 |
| 7     |         | –     |               | `eps`   | `eps1`            |
| 8     |         | –     |               | `del`   | `eps2`            |
| 9     |         | –     |               | `gam`   | `gam1`            |
| 10    |         | –     |               |         | `gam2`            |
| 11    |         | –     |               |         | `del1`            |
| 12    |         | –     |               |         | `del2`            |
| 13    |         | –     |               |         | `del3`            |

`vp` and `vs` are the vertical P- and S-wave velocities. VTI models use the Thomsen parameters ``\varepsilon``, ``\delta``, ``\gamma``, orthorhombic models the Tsvankin parameters.
Their definitions and the conversion to stiffness coefficients are given in [Anisotropy](../theory/material.md).

## Grid requirements

- `X`, `Z` (and `Y`) are meshgrids with *ij*-indexing, i.e., `X[i, k] = x[i]` and `Z[i, k] = z[k]`.
- The coordinates must be strictly increasing with uniform spacing along each axis. The spacing may differ between axes.
- The ``z`` axis points downward: the smallest ``z`` is the top of the model. The origin can be chosen freely.
- The array must not contain `NaN` or `Inf` values.
- Fluid regions, such as a water layer, can be modeled with `vs = 0` (see the Marmousi example in `examples/`).

The model defines the physical domain. Sources and receivers must lie within its extent. Absorbing layers are added outside the model automatically (see [Absorbing Boundaries](../theory/boundaries.md)), so the model does not need any padding.

## Building a model in Julia

Coordinates can be filled by broadcasting the coordinate vectors along the respective axis.
A 2D layered VTI model:

```julia
h = 5.0
x = 0:h:3000
z = 0:h:2000
nx, nz = length(x), length(z)

velmod = zeros(7, nx, nz)
velmod[1, :, :] .= x            # X
velmod[2, :, :] .= z'           # Z
for k in 1:nz
    if z[k] < 800               # top layer
        velmod[3:7, :, k] .= [2600, 1300, 2200, 0.0, 0.0]
    else                        # shale
        velmod[3:7, :, k] .= [3200, 1700, 2400, 0.2, -0.05]
    end
end
```

A 3D isotropic model with two layers:

```julia
h = 5.0
x = 0:h:2000
y = 0:h:2000
z = 0:h:2000
nx, ny, nz = length(x), length(y), length(z)

velmod = zeros(6, nx, ny, nz)
velmod[1, :, :, :] .= x                      # X
velmod[2, :, :, :] .= reshape(y, 1, :)       # Y
velmod[3, :, :, :] .= reshape(z, 1, 1, :)    # Z

top = velmod[3, :, :, :] .< 750
velmod[4, :, :, :] .= ifelse.(top, 3000, 4500)  # vp
velmod[5, :, :, :] .= ifelse.(top, 2000, 2600)  # vs
velmod[6, :, :, :] .= ifelse.(top, 2200, 2600)  # rho
```

The array is passed directly to [`runsim`](@ref):

```julia
runsim(config, velmod)
```

## Loading from file

Instead of an array, `runsim` accepts a path to a file:

| Format  | Content                              |
|:--------|:-------------------------------------|
| `.jld2` | array stored under the key `velmod`  |
| `.npz`  | array stored under the key `velmod`  |
| `.npy`  | the array itself                     |

```julia
using JLD2
jldsave("model.jld2"; velmod)
runsim(config, "model.jld2")
```

NumPy files allow building the model in Python. The array has the same shape and index order as in Julia:

```python
import numpy as np

x = np.arange(0, 3001, 5.0)
z = np.arange(0, 2001, 5.0)
X, Z = np.meshgrid(x, z, indexing="ij")

velmod = np.zeros((5, len(x), len(z)))
velmod[0], velmod[1] = X, Z
velmod[2], velmod[3], velmod[4] = 3000.0, 1800.0, 2400.0   # vp, vs, rho
np.save("model.npy", velmod)
```

The model is converted to the floating-point precision given in the [configuration](config.md).
