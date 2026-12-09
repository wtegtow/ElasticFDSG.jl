# Migration from v1.0

Version 1.1 introduces off-grid sources and receivers, DAS fibers of arbitrary shape, new source mechanisms and a revised configuration schema.
Configurations and post-processing scripts written for v1.0 need to be updated. Velocity models remain valid.

## Overview

| Topic | v1.0 | v1.1 |
|:------|:-----|:-----|
| dimension | detected from the velocity model | `settings.dimension` (required) |
| no output file | `output_file` = `nothing` or `"null"` | `output_file = "none"` |
| precision | string only | string or type, e.g. `Float32` |
| source | `seismic_moment` and `moment_tensor` directly in `source` | `source.mechanism` with `moment_tensor`, `explosion`, `double_couple` or `force` |
| reflecting boundary | `"none"` | `"reflecting"` |
| geophones | `geophones`: one `Dict` per geophone, velocities only | `point_sensors`: groups with coordinate lists and selectable fields |
| DAS | `das.x_aligned`, …: straight, axis-aligned fibers | `das`: list of fibers with arbitrary channel positions and `gauge_length` |
| snapshots | one `Dict`, 3D planes through center points | list of snapshot groups with `region` |
| receiver positions | nearest grid node | arbitrary, interpolated |
| velocity model | 7 (2D) or 13 (3D) fields | additionally 5, 6 and 9 fields |

## Settings

Add the dimension. It must match the velocity model.

```julia
# v1.0
"settings" => Dict("device" => "cpu", "precision" => "Float32", "spatial_derivative_order" => 4,
                   "verbose" => true, "output_file" => "output.h5")

# v1.1
"settings" => Dict("dimension" => 2, "device" => "cpu", "precision" => "Float32", "spatial_derivative_order" => 4,
                   "verbose" => true, "output_file" => "output.h5")
```

## Source

The seismic moment and the moment tensor move into `mechanism`:

```julia
# v1.0
"source" => Dict(
    "dominant_frequency" => 30.0, "wavelet_type" => "ricker", "wavelet_center" => 0.05,
    "seismic_moment" => 1e9,
    "location" => Dict("x" => 500.0, "z" => 500.0),
    "moment_tensor" => Dict("Mxx" => 0.0, "Mxz" => 1.0, "Mzz" => 0.0),
)

# v1.1
"source" => Dict(
    "dominant_frequency" => 30.0, "wavelet_type" => "ricker", "wavelet_center" => 0.05,
    "location" => Dict("x" => 500.0, "z" => 500.0),
    "mechanism" => Dict(
        "moment_tensor" => Dict("seismic_moment" => 1e9, "Mxx" => 0.0, "Mxz" => 1.0, "Mzz" => 0.0),
    ),
)
```

The new mechanisms `explosion`, `double_couple` and `force` are described in [Source](userguide/source.md).

## Boundaries

Replace `"none"` with `"reflecting"`:

```julia
"zstart" => "none"         # v1.0
"zstart" => "reflecting"   # v1.1
```

## Geophones → point sensors

Geophones become point sensor groups. A group holds lists of coordinates and the fields to record, which may now include stresses:

```julia
# v1.0
"geophones" => [
    Dict("x" => 800.0, "z" => 300.0),
    Dict("x" => 900.0, "z" => 300.0),
]

# v1.1
"point_sensors" => [
    Dict("fields" => ["vx", "vz"], "x" => [800.0, 900.0], "z" => [300.0, 300.0]),
]
```

In v1.0, each geophone recorded the velocities at the nearest staggered grid nodes. In v1.1, all fields are interpolated to the exact sensor position.

## DAS

Axis-aligned fibers given by `start`, `step` and `end` become fibers with explicit channel positions and a gauge length:

```julia
# v1.0
"das" => Dict(
    "x_aligned" => [Dict("x" => Dict("start" => 100.0, "step" => 5.0, "end" => 900.0), "z" => 400.0)],
    "z_aligned" => [Dict("x" => 100.0, "z" => Dict("start" => 100.0, "step" => 5.0, "end" => 900.0))],
)

# v1.1
"das" => [
    Dict("x" => collect(100.0:5.0:900.0), "z" => fill(400.0, 161), "gauge_length" => 10.0),
    Dict("x" => fill(100.0, 161), "z" => collect(100.0:5.0:900.0), "gauge_length" => 10.0),
]
```

The recorded quantity changed as well. v1.0 recorded the strain rate at each channel position, i.e., at a point. v1.1 records the strain rate averaged over the gauge length,
as a real DAS system does (see [Receivers & DAS](theory/receivers.md)). A gauge length equal to the channel spacing comes closest to the v1.0 output.
Channels whose gauge window extends beyond an end of the fiber are `NaN`.

## Snapshots

Snapshots become a list of snapshot groups with a `region`. In 2D, the whole model is stored:

```julia
# v1.0
"snapshots" => Dict("times" => [0.5, 1.0], "fields" => ["vx", "vz"])

# v1.1
"snapshots" => [Dict("region" => "full", "times" => [0.5, 1.0], "fields" => ["vx", "vz"])]
```

In 3D, v1.0 stored three planes through each center point. In v1.1, the planes are given per axis, and the whole volume is available with `"region" => "full"`:

```julia
# v1.0
"snapshots" => Dict(
    "plane_positions" => [Dict("x" => 500.0, "y" => 125.0, "z" => 250.0)],
    "times" => [0.4, 0.8], "fields" => ["vx", "vy", "vz"],
)

# v1.1
"snapshots" => [Dict(
    "region" => "planes",
    "planes" => Dict("x" => [500.0], "y" => [125.0], "z" => [250.0]),
    "times" => [0.4, 0.8], "fields" => ["vx", "vy", "vz"],
)]
```

Snapshots are now interpolated onto the nodes of the velocity model, so all fields share the same coordinates.

## Velocity model

Velocity models of v1.0 with 7 fields (2D) or 13 fields (3D) work without changes.
Isotropic and VTI models can now also be given with fewer fields, see [Velocity Model](userguide/velmod.md).

## Results

The layout of the results file changed. The most important paths:

| v1.0 | v1.1 |
|:-----|:-----|
| `grid/x_coordinates` | `grid/x` |
| `time/time` | `time/t_full` (stresses), `time/t_half` (velocities) |
| `time/t0`, `time/tend` | first and last entry of `time/t_full` |
| `source/source_time_function` | `source/stf` |
| `source/Mxx`, … | `source/mechanism/xx`, …, with `source/mechanism/m0` |
| `geophones/geophone_<i>/data` `(ncomp, nt)` | `point_sensors/group_<i>/<field>` `(nsensors, nt)` |
| `geophones/geophone_<i>/location` | `point_sensors/group_<i>/location` `(ndim, nsensors)` |
| `das/<axis>/fiber_<i>/data` | `das/fiber_<i>/strain_rate` |
| `das/<axis>/fiber_<i>/location` | `das/fiber_<i>/location`, `das/fiber_<i>/arc_length` |
| `snapshots/XZ` `(ntime, nfields, nx, nz)` | `snapshots/snapshot_<i>/fields/<field>` `(nx, nz, nsnap)` |
| `snapshots/plane_<p>/XY_data`, … | one `snapshots/snapshot_<i>` per plane, with `plane_axis` and `plane_pos` |
| `snapshots/times` | `snapshots/snapshot_<i>/t_full`, `t_half` |

Fields are now stored by name instead of by component index, and DAS fibers are numbered in the order of the configuration. The complete layout is described in [Results](userguide/results.md).

## runsim

The call `runsim(config, velmod)` is unchanged. The new keyword `block_size` sets the kernel workgroup size, see [GPU & Performance](userguide/gpu.md#Block-size).
