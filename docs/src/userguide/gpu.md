# GPU & Performance

The finite-difference kernels are written with [KernelAbstractions.jl](https://github.com/JuliaGPU/KernelAbstractions.jl) and run on multithreaded CPUs and on GPUs of several vendors.
The device is selected with `device` in the [settings](config.md#Settings).

## Devices

| `device`   | Aliases            | Required package | Notes |
|:-----------|:-------------------|:-----------------|:------|
| `"cpu"`    |                    | –                | multithreaded |
| `"cuda"`   | `"nvidia"`         | CUDA.jl          | NVIDIA GPUs |
| `"metal"`  | `"apple"`, `"mac"` | Metal.jl         | Apple GPUs, `Float32` only |
| `"amd"`    | `"rocm"`, `"amdgpu"` | AMDGPU.jl      | not tested |
| `"oneapi"` | `"intel"`          | oneAPI.jl        | not tested |

## Running on a GPU

The GPU package must be installed in the active environment and loaded *before* calling [`runsim`](@ref):

```julia
using CUDA
using ElasticFDSG

config["settings"]["device"]    = "cuda"
config["settings"]["precision"] = Float32
runsim(config, velmod)
```

ElasticFDSG uses the first available GPU. Before the simulation starts, a small test operation is run on the device, so a missing or broken GPU setup is reported right away.
All arrays are moved to the GPU once and stay there during the simulation; only snapshots are copied back to the host at their time steps.

## Running on the CPU

On the CPU, the kernels run on the Julia threads. Start Julia with several threads, e.g.

```bash
julia --threads=auto
```

or set the environment variable `JULIA_NUM_THREADS`. The number of threads is shown in the simulation summary.

## Precision

`Float32` halves the memory compared to `Float64` and is considerably faster on most GPUs. It is accurate enough for most applications.
Some GPUs, such as Apple GPUs, do not support `Float64` at all.

## Memory

The summary printed before the simulation (`"verbose" => true`) shows the memory required on the device.
Most of it is taken by the fields, which are stored on the padded grid, i.e., the model plus absorbing and ghost layers (see [Absorbing Boundaries](../theory/boundaries.md)):

| Per                 | 2D                        | 3D                        |
|:--------------------|:--------------------------|:--------------------------|
| padded grid node    | 5 fields + 2 index arrays | 9 fields + 2 index arrays |
| PML node            | 8 memory variables        | 18 memory variables       |

With `Float32`, this is about 28 bytes per node in 2D and 44 bytes per node in 3D, plus 32 or 72 bytes per PML node.
For example, a 3D model with ``400^3`` nodes, `spatial_derivative_order = 4` and 10 PML layers on all sides needs about 3.9 GB.
Receiver records (`nreceivers × nt`) are stored on the device as well. Snapshots are kept in host memory.

Only unique stiffness tensors are stored (see [Anisotropy](../theory/material.md#Storage-of-the-stiffness-tensors)), so layered models or models with few rock types need little memory for the material.

## Block size

The keyword `block_size` of [`runsim`](@ref) sets the workgroup size of the kernels, `(bx, bz)` in 2D and `(bx, by, bz)` in 3D:

```julia
runsim(config, velmod; block_size=(16, 16, 4))
```

The defaults are `(32, 32)` in 2D, `(128, 8, 8)` for 3D on the CPU and `(8, 8, 8)` for 3D on GPUs. The best value depends on the hardware and is worth a few test runs for large simulations.

## Logging

The keyword `log_level` of [`runsim`](@ref) controls the messages printed during the setup: `:warn` (default) prints only warnings, `:info` additional information, and `:debug` every setup step.
