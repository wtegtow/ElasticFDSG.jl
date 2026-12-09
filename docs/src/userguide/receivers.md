# Receivers

Three types of receivers are available, all defined in the `receivers` section of the [configuration](config.md):

| Key             | Records |
|:----------------|:--------|
| `point_sensors` | any field (velocities, stresses) at individual positions |
| `das`           | axial strain rate along a fiber |
| `snapshots`     | fields on the whole model or on planes at selected times |

Each key holds a list, so any number of point sensor groups, fibers and snapshot groups can be combined. All of them are optional; omit a key, or leave `receivers` empty, if it is not needed.
Receivers can be placed anywhere inside the physical domain, also between grid nodes. Field values are interpolated from the surrounding nodes (see [Receivers & DAS](../theory/receivers.md)).

All receivers record at every time step. Velocities are recorded at the half time steps (`t_half`), stresses at the full time steps (`t_full`), see [Results](results.md).

## Point sensors

A point sensor group records a list of fields at a list of positions. Each group is stored as one group in the results.

| Key      | Type           | Description |
|:---------|:---------------|:------------|
| `fields` | list of `String` | Fields to record, see below. |
| `x`, `z` | list of `Real` | Positions [m], one entry per sensor. |
| `y`      | list of `Real` | 3D only. |
| `file`   | `String`       | Alternative to `x`, `y`, `z`: read the positions from a file. |

Valid fields:

| Dimension | Fields |
|:----------|:-------|
| 2D        | `vx`, `vz`, `sxx`, `szz`, `sxz` |
| 3D        | `vx`, `vy`, `vz`, `sxx`, `syy`, `szz`, `sxy`, `sxz`, `syz` |

```julia
# 2D: a surface array and a vertical array
"point_sensors" => [
    Dict("fields" => ["vx", "vz"], "x" => collect(500.0:100.0:2500.0), "z" => fill(0.0, 21)),
    Dict("fields" => ["vx", "vz", "sxx"], "x" => fill(2700.0, 10), "z" => collect(125.0:125.0:1250.0)),
]

# 3D: a vertical array
"point_sensors" => [
    Dict("fields" => ["vx", "vy", "vz"], "x" => fill(1750.0, 21), "y" => fill(1750.0, 21), "z" => collect(0.0:100.0:2000.0)),
]
```

## DAS

A DAS fiber is defined by the positions of its channels. ElasticFDSG connects neighboring channels with straight segments and records the strain rate along the local fiber direction, averaged over the gauge length.
The fiber can follow any path, e.g. a deviated or horizontal well.

| Key            | Type           | Description |
|:---------------|:---------------|:------------|
| `x`, `z`       | list of `Real` | Channel positions [m], in order along the fiber. |
| `y`            | list of `Real` | 3D only. |
| `gauge_length` | `Real`         | Gauge length ``L`` [m], between 0 and the fiber length. |
| `file`         | `String`       | Alternative to `x`, `y`, `z`: read the channel positions from a file. |

- A fiber needs at least two channels.
- The channels must be equally spaced along the fiber, with a tolerance of 10 %. The tolerance allows measured channel positions, but catches missing channels.
- Channels whose gauge window extends beyond an end of the fiber are set to `NaN`. These are roughly the first and last ``L / (2 \Delta s)`` channels, where ``\Delta s`` is the channel spacing.
- The output is the strain rate in 1/s. Strain is obtained by integrating over time.

```julia
# 2D: an L-shaped well with a channel every meter
x0, R = 500.0, 400.0                  # well head, curve radius
L1, L2, L3 = 1000.0, π/2 * R, 1500.0  # vertical part, curve, horizontal part

function well(s)                      # position (x, z) at distance s along the fiber
    if s <= L1
        return x0, s
    elseif s <= L1 + L2
        θ = (s - L1) / R
        return x0 + R * (1 - cos(θ)), L1 + R * sin(θ)
    else
        return x0 + R + (s - L1 - L2), L1 + R
    end
end
fiber = well.(0:1.0:L1+L2+L3)

"das" => [Dict(
    "x" => first.(fiber),
    "z" => last.(fiber),
    "gauge_length" => 10.0,
)]
```

In 3D, the channel positions are given by `x`, `y` and `z` in the same way.

## Snapshots

A snapshot group stores fields at selected times, interpolated onto the nodes of the velocity model.

| Key      | Type             | Description |
|:---------|:-----------------|:------------|
| `region` | `String`         | `"full"`: the whole model. `"planes"`: planes at fixed coordinates (3D only). |
| `planes` | `Dict`           | Only for `"planes"`: plane positions per axis, e.g. `Dict("z" => [1000.0], "y" => [500.0, 1500.0])`. |
| `times`  | list of `Real`   | Snapshot times [s]. Each is rounded to the nearest time step. |
| `fields` | list of `String` | Fields to store, as for point sensors. |

```julia
# 2D: the whole model at 12 times
"snapshots" => [Dict(
    "region" => "full",
    "times" => collect(0.075:0.075:0.9),
    "fields" => ["vx", "vz"],
)]

# 3D: three planes through the source at 6 times
"snapshots" => [Dict(
    "region" => "planes",
    "planes" => Dict("x" => [1000.0], "y" => [1000.0], "z" => [1000.0]),
    "times" => collect(0.15:0.15:0.9),
    "fields" => ["vx", "vy", "vz"],
)]
```

Every plane is stored as a separate snapshot group in the results.
Snapshots are kept in host memory until the end of the simulation. Full 3D snapshots need ``n_x n_y n_z`` values per field and time, which adds up quickly; planes are much cheaper.

## Receivers from file

Point sensor and DAS positions can be read from a text file with the key `file`, instead of giving `x`, `y`, `z` in the configuration:

```julia
"point_sensors" => [Dict("fields" => ["vx", "vz"], "file" => "geophones.csv")]
"das" => [Dict("gauge_length" => 10.0, "file" => "fiber.csv")]
```

- The file needs a header row with the column names `x` and `z` (and `y` in 3D). Further columns are ignored.
- Files ending in `.csv` are comma-separated, all other files whitespace-separated.
- Lines starting with `#` are comments.
- A relative path refers to the current working directory.
- A receiver cannot have both `file` and coordinates.

```text
# geophones.csv
x,z
500.0,0.0
600.0,0.0
700.0,0.0
```
