# Running a Simulation

A simulation needs two inputs: a **velocity model** and a **configuration**.
Both are passed to [`runsim`](@ref), which runs the simulation and writes the recorded data to an HDF5 file.
[`load_results`](@ref) reads the file back.

```text
velocity model ──┐
                 ├──►  runsim  ──►  output_file (.h5)  ──►  load_results
configuration ───┘
```

| Input          | Content                                                        | Given as                                 |
|:---------------|:---------------------------------------------------------------|:-----------------------------------------|
| Velocity model | grid coordinates, velocities, density, optionally anisotropy parameters | array, or `.jld2`, `.npy`, `.npz` file |
| Configuration  | settings, time, source, boundaries and receivers               | `Dict`, or `.yaml` file                  |

The velocity model defines the grid and the material. Its shape sets the dimension of the simulation,
`(nfields, nx, nz)` in 2D and `(nfields, nx, ny, nz)` in 3D, which must match `dimension` in the configuration.
Everything else is set in the configuration: device and precision, time axis, source, boundaries and receivers.

## Running

```julia
using ElasticFDSG

velmod = ...   # array, see Velocity Model
config = Dict(
    "settings"   => Dict(...),
    "time"       => Dict(...),
    "source"     => Dict(...),
    "boundaries" => Dict(...),
    "receivers"  => Dict(...),
)

runsim(config, velmod)
results = load_results(config["settings"]["output_file"])
```

A complete, runnable example is the [Quick start](../index.md#Quick-start).
Both inputs can also be given as file paths, in any combination:

```julia
runsim("config.yaml", "model.npy")
runsim(config, "model.jld2")
```

`runsim` returns `nothing`; all recorded data are in `output_file`, see [Results](results.md).

## What runsim does

1. The configuration and the velocity model are read and checked. Missing keys, wrong types, inconsistent receiver coordinates or an irregular grid stop with an error before the simulation starts.
2. The grid is extended by the absorbing layers and the halo of the finite-difference operator, and the material parameters are converted to stiffness tensors on the staggered grid (see [Discretization](../theory/scheme.md) and [Absorbing Boundaries](../theory/boundaries.md)).
3. The time step is checked against the stability condition and reduced if necessary. Source and receivers are located on the grid.
4. With `"verbose" => true`, a summary is printed, followed by a progress bar during the time loop.
5. After the time loop, all recorded data are written to `output_file`.

## Summary

The summary of the [Quick start](../index.md#Quick-start) example, started with 8 threads:

```text
┌────────────────────────────────────────────────────────────────────────────────
│  ElasticFDSG — 2D Summary
├────────────────────────────────────────────────────────────────────────────────
├── System
│    Device                     CPU | Threads: 8
│    Precision                  Float32
│    Memory (device)            22.8 MB
├────────────────────────────────────────────────────────────────────────────────
├── Grid
│    x (model)                  0.0 : 5.00 : 2000.0  (n = 401)
│    x (padded)                 -120.0 : 5.00 : 2120.0  (n = 449)
│    z (model)                  0.0 : 5.00 : 2000.0  (n = 401)
│    z (padded)                 -120.0 : 5.00 : 2120.0  (n = 449)
│    Spatial order              4
│    Grid nodes                 201601
│    Points per wavelength      17.0  ✓
│    PML nodes                  34320
│    Absorbing sides            xstart, xend, zstart, zend
├────────────────────────────────────────────────────────────────────────────────
├── Model
│    Stiffness tensors          1 unique
│    vmin / vmax                1700.0 / 3000.0
├────────────────────────────────────────────────────────────────────────────────
├── Time
│    Interval                   0.0000 : 5.000e-04 : 0.8000
│    Time steps                 1601
│    CFL number (max)           0.424 (0.640)  ✓
├────────────────────────────────────────────────────────────────────────────────
├── Source
│    Position (x, z)            1500.0, 1500.0
│    Mechanism                  explosion
│    Wavelet                    ricker
│    fdom / center              20.0 Hz / 0.0800 s
├────────────────────────────────────────────────────────────────────────────────
├── Receivers
│    Point sensors              1 groups, 19 locations
│    DAS                        1 fibers, 1257 channels
│    Snapshots                  1 full, 0 planes
└────────────────────────────────────────────────────────────────────────────────
```

The two checks, points per wavelength and CFL number, are explained in [Choosing Parameters](parameters.md).
Warnings from the setup, e.g. a reduced time step or an existing output file that will be overwritten, are printed before the summary.

## Keywords

| Keyword      | Default   | Description |
|:-------------|:----------|:------------|
| `log_level`  | `:warn`   | `:warn`, `:info` or `:debug`, see [Logging](gpu.md#Logging). |
| `block_size` | `nothing` | Workgroup size of the kernels, see [Block size](gpu.md#Block-size). |

## Next pages

The following pages follow the workflow: build the [Velocity Model](velmod.md), write the [Configuration](config.md)
with its [Source](source.md) and [Receivers](receivers.md), and read the [Results](results.md).
[GPU & Performance](gpu.md) and [Choosing Parameters](parameters.md) help to run large models fast and accurately.
