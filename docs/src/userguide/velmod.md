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


## Building a model in Julia

A homogeneous 2D VTI model:

```julia
h = 5.0
x = 0:h:3000
z = 0:h:2000
nx, nz = length(x), length(z)

velmod = zeros(7, nx, nz)
X = zeros(nx, nz)
Z = zeros(nx, nz)
for i in 1:nx, k in 1:nz
    X[i,k] = x[i]
    Z[i,k] = z[k]
end
velmod[1, :, :] .= X
velmod[2, :, :] .= Z
velmod[3, :, :] .= 3000.0   # vp
velmod[4, :, :] .= 1800.0   # vs
velmod[5, :, :] .= 2400.0   # rho
velmod[6, :, :] .= 0.1      # eps
velmod[7, :, :] .= 0.05     # del
```

A homogeneous 3D isotropic model:

```julia
h = 5.0
x = 0:h:2000
y = 0:h:2000
z = 0:h:2000
nx, ny, nz = length(x), length(y), length(z)

velmod = zeros(6, nx, ny, nz)
X = zeros(nx, ny, nz)
Y = zeros(nx, ny, nz)
Z = zeros(nx, ny, nz)
for i in 1:nx, j in 1:ny, k in 1:nz
    X[i,j,k] = x[i]
    Y[i,j,k] = y[j]
    Z[i,j,k] = z[k]
end
velmod[1, :, :, :] .= X
velmod[2, :, :, :] .= Y
velmod[3, :, :, :] .= Z
velmod[4, :, :, :] .= 3000.0   # vp
velmod[5, :, :, :] .= 1800.0   # vs
velmod[6, :, :, :] .= 2400.0   # rho

```

The array can be passed directly to [`runsim`](@ref):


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

## Building a model in Python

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