# GPU & Performance

The finite-difference kernels are written with [KernelAbstractions.jl](https://github.com/JuliaGPU/KernelAbstractions.jl) and run on single machines with multithreaded CPUs and on GPUs of several vendors.
The device is selected with `device` in the settings.

## Devices

| `device`   | Aliases            | Required package | Notes |
|:-----------|:-------------------|:-----------------|:------|
| `"cpu"`    |                    | –                | multithreaded |
| `"cuda"`   | `"nvidia"`         | CUDA.jl          | NVIDIA GPUs |
| `"metal"`  | `"apple"`, `"mac"` | Metal.jl         | Apple GPUs, `Float32` only |
| `"amd"`    | `"rocm"`, `"amdgpu"` | AMDGPU.jl      | not tested |
| `"oneapi"` | `"intel"`          | oneAPI.jl        | not tested |

## Running on a GPU

The GPU package must be installed in the active environment and loaded before:

```julia
using CUDA
using ElasticFDSG

config["settings"]["device"]    = "cuda"
config["settings"]["precision"] = Float32
runsim(config, velmod)
```

ElasticFDSG uses the first available GPU. Before the simulation starts, a small test operation is run on the device, so a missing or broken GPU setup is reported right away.


## Running on the CPU

On the CPU, the kernels run on multiple threads. To start Julia with several threads:

```bash
julia --threads=auto
```
or set the environment variable `JULIA_NUM_THREADS`. The number of available threads is shown in the simulation summary.

## Block size

The keyword `block_size` of [`runsim`](@ref) sets the workgroup size of the kernels, `(bx, bz)` in 2D and `(bx, by, bz)` in 3D:

```julia
runsim(config, velmod; block_size=(16, 16, 4))
```
The defaults are `(32, 32)` in 2D, `(128, 8, 8)` for 3D on the CPU and `(8, 8, 8)` for 3D on GPUs. The best value depends on the hardware and is worth a few test runs for large simulations.

## Logging

The keyword `log_level` of [`runsim`](@ref) controls the messages printed during the setup: `:warn` (default) prints only warnings, `:info` additional information, and `:debug` every setup step.
