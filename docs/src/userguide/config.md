# Configuration

A simulation is configured with a nested `Dict` or, equivalently, a YAML file. It has five sections:

| Section      | Content                                                         |
|:-------------|:----------------------------------------------------------------|
| `settings`   | dimension, device, precision, finite-difference order, output file |
| `time`       | start, end and time step                                        |
| `source`     | position, wavelet and mechanism, see [Source](source.md)       |
| `boundaries` | `absorbing` or `reflecting` for each side, PML thickness        |
| `receivers`  | point sensors, DAS fibers and snapshots, see [Receivers](receivers.md) |

All five sections are required. Before the simulation starts, [`runsim`](@ref) checks that all required keys exist and have the right type, and stops with an error otherwise.

!!! warning "Unknown keys are ignored"
    Keys that ElasticFDSG does not know are ignored without a warning. A misspelled optional key, e.g. `"point_sensor"` instead of `"point_sensors"`, therefore silently removes the receivers.

## Example

A complete 2D configuration:

```julia
config = Dict(
    "settings" => Dict(
        "dimension" => 2,
        "device" => "cpu",
        "precision" => Float32,
        "spatial_derivative_order" => 4,
        "verbose" => true,
        "output_file" => "output.h5",
    ),
    "time" => Dict(
        "start" => 0.0,
        "end" => 1.0,
        "timestep" => 0.0005,
    ),
    "source" => Dict(
        "dominant_frequency" => 30.0,
        "wavelet_type" => "ricker",
        "wavelet_center" => 0.05,
        "location" => Dict("x" => 1500.0, "z" => 600.0),
        "mechanism" => Dict(
            "moment_tensor" => Dict(
                "seismic_moment" => 1e13,
                "Mxx" => 1.0,
                "Mxz" => 0.0,
                "Mzz" => 1.0,
            ),
        ),
    ),
    "boundaries" => Dict(
        "xstart" => "absorbing",
        "xend" => "absorbing",
        "zstart" => "reflecting",
        "zend" => "absorbing",
        "pml_layer" => 15,
    ),
    "receivers" => Dict(
        "point_sensors" => [Dict(
            "fields" => ["vx", "vz"],
            "x" => collect(500.0:100.0:2500.0),
            "z" => fill(0.0, 21),
        )],
        "snapshots" => [Dict(
            "region" => "full",
            "times" => [0.2, 0.4, 0.6],
            "fields" => ["vx", "vz"],
        )],
    ),
)
```

A 3D configuration has the same structure, with the following additions:

- `"dimension" => 3`
- a `"y"` coordinate for the source location and all receivers
- the boundaries `"ystart"` and `"yend"`
- the moment tensor components `"Mxy"`, `"Myy"` and `"Myz"`

## YAML

The same configuration as a YAML file:

```yaml
settings:
  dimension: 2
  device: cpu
  precision: Float32
  spatial_derivative_order: 4
  verbose: true
  output_file: output.h5
time:
  start: 0.0
  end: 1.0
  timestep: 0.0005
source:
  dominant_frequency: 30.0
  wavelet_type: ricker
  wavelet_center: 0.05
  location: {x: 1500.0, z: 600.0}
  mechanism:
    moment_tensor: {seismic_moment: 1.0e13, Mxx: 1.0, Mxz: 0.0, Mzz: 1.0}
boundaries:
  xstart: absorbing
  xend: absorbing
  zstart: reflecting
  zend: absorbing
  pml_layer: 15
receivers:
  point_sensors:
    - fields: [vx, vz]
      file: geophones.csv
  snapshots:
    - region: full
      times: [0.2, 0.4, 0.6]
      fields: [vx, vz]
```

```julia
runsim("config.yaml", "model.npy")
```

Long coordinate lists are easier to keep in a separate file, see [Receivers from file](receivers.md#Receivers-from-file).

## Settings

| Key                        | Type             | Description |
|:---------------------------|:-----------------|:------------|
| `dimension`                | `Int`            | `2` or `3`. Must match the [velocity model](velmod.md). |
| `device`                   | `String`         | `"cpu"`, `"cuda"`, `"metal"`, `"amd"` or `"oneapi"`, see [GPU & Performance](gpu.md). |
| `precision`                | type or `String` | `Float32` or `Float64` (also as string, e.g. `"Float32"`). |
| `spatial_derivative_order` | `Int`            | Half-stencil length ``N`` of the finite-difference operator, 1–10, see [Discretization](../theory/scheme.md#Spatial-derivatives). |
| `verbose`                  | `Bool`           | Print a summary before and a progress bar during the simulation. |
| `output_file`              | `String`         | Path of the HDF5 results file, see [Results](results.md). An existing file is overwritten. `"none"` writes no file. |

## Time

| Key        | Type   | Description |
|:-----------|:-------|:------------|
| `start`    | `Real` | Start time [s]. |
| `end`      | `Real` | End time [s]. |
| `timestep` | `Real` | Time step ``\Delta t`` [s]. Reduced automatically if it violates the stability (CFL) condition. |

The stresses are computed at the times `start:dt:end`, the particle velocities half a time step later.
All receivers record at every time step, so ``\Delta t`` is also the sampling interval of the output.

## Boundaries

| Key                  | Type     | Description |
|:---------------------|:---------|:------------|
| `xstart`, `xend`     | `String` | `"absorbing"` or `"reflecting"` |
| `ystart`, `yend`     | `String` | 3D only |
| `zstart`, `zend`     | `String` | `zstart` is the top of the model |
| `pml_layer`          | `Int`    | Number of absorbing grid layers at each absorbing side. Required even if all sides are reflecting. |

`start` refers to the side with the smallest coordinate, `end` to the side with the largest coordinate.
Absorbing sides are surrounded by a convolutional PML outside the model, reflecting sides reflect incoming waves, see [Absorbing Boundaries](../theory/boundaries.md).

## Types

Numbers may be given as integers or floats; they are converted to the configured precision.
Coordinate lists may be vectors or ranges, e.g. `collect(0:10:500)` or `0:10:500`.
