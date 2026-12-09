# ElasticFDSG.jl

[![Build Status](https://github.com/wtegtow/ElasticFDSG.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/wtegtow/ElasticFDSG.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14752931.svg)](https://doi.org/10.5281/zenodo.14752931)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](https://github.com/wtegtow/ElasticFDSG.jl/blob/main/LICENSE)

**ElasticFDSG.jl** simulates seismic wave propagation in 2D and 3D heterogeneous, anisotropic elastic media.
It solves the elastic wave equation in velocity–stress form with a finite-difference staggered-grid (FDSG) scheme
and records point sensors, distributed acoustic sensing (DAS), and wavefield snapshots.
The package is designed to be easy to use and flexible: every simulation is defined by a velocity model and a single configuration (a Julia `Dict` or YAML file),
in which sources, receivers and boundaries can be combined freely, from surface and marine surveys to borehole and microseismic monitoring.

```@raw html
<video src="assets/readme.mp4" autoplay loop muted playsinline controls style="display:block; width:100%; margin:1.5em 0;"></video>
```

!!! note
    Version 1.1 changes the configuration format, e.g. `geophones` became `point_sensors` and DAS fibers are now given by their coordinates.
    See [Migration from v1.0](migration.md) when updating.

## Features

- 2D and 3D elastic forward modelling on regular grids.
- Vendor-neutral CPU and GPU kernels (CUDA, Metal, AMDGPU, oneAPI) via [KernelAbstractions.jl](https://github.com/JuliaGPU/KernelAbstractions.jl).
- Spatial finite-difference operators of order 1-10.
- Second-order leapfrog time integration.
- Heterogeneous isotropic and VTI 2D models (Thomsen parameters).
- Heterogeneous isotropic, VTI, and orthorhombic 3D models (Tsvankin parameters).
- Convolutional Perfectly Matched Layer (C-PML) absorbing or reflecting boundaries.
- Explosion, point force and moment tensor sources, double couple from strike, dip and rake in 3D.
- Point sensors at arbitrary positions, recording any particle velocity or stress component.
- DAS receivers (strain rate along arbitrarily curved fibers, with gauge length integration).
- Wavefield snapshots of the full domain, or of planes in 3D.
- Configuration as a Julia `Dict` or YAML file, velocity models as arrays or `.npy`, `.npz` and `.jld2` files.
- Results saved to HDF5.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/wtegtow/ElasticFDSG.jl")
```

## Quick start

An explosion in a homogeneous 2D medium, recorded by point sensors, a curved DAS fiber and wavefield snapshots:

```julia
using ElasticFDSG

# model coordinates
x, z = 0:5.0:2000, 0:5.0:2000
nx, nz = length(x), length(z)
X, Z = zeros(nx, nz), zeros(nx, nz)
for i in 1:nx, k in 1:nz
    X[i, k] = x[i]
    Z[i, k] = z[k]
end

# isotropic model: X, Z, vp, vs, rho
velmod = zeros(5, nx, nz)
velmod[1, :, :] .= X
velmod[2, :, :] .= Z
velmod[3, :, :] .= 3000.0   # vp  [m/s]
velmod[4, :, :] .= 1700.0   # vs  [m/s]
velmod[5, :, :] .= 2400.0   # rho [kg/m³]

# point sensors: line at 100 m depth, 100 m spacing
sensor_x = 100.0:100.0:1900.0
sensor_z = fill(100.0, length(sensor_x))

# curved fiber: quarter circle, ~1 m channel spacing
θ = 0:1/800:π/2
fiber_x, fiber_z = 200 .+ 800 .* (1 .- cos.(θ)), 200 .+ 800 .* sin.(θ)

config = Dict(
    "settings" => Dict(
        "dimension" => 2,
        "device" => "cpu",
        "precision" => Float32,
        "spatial_derivative_order" => 4,
        "verbose" => true,
        "output_file" => "quickstart.h5",
    ),
    "time" => Dict(
        "start" => 0.0,
        "end" => 0.8,
        "timestep" => 0.0005,
    ),
    "source" => Dict(
        "dominant_frequency" => 20.0,
        "wavelet_type" => "ricker",
        "wavelet_center" => 0.08,
        "location" => Dict("x" => 1500.0, "z" => 1500.0),
        "mechanism" => Dict(
            "explosion" => Dict(
                "amplitude" => 1e13,
            ),
        ),
    ),
    "boundaries" => Dict(
        "xstart" => "absorbing",
        "xend" => "absorbing",
        "zstart" => "absorbing",
        "zend" => "absorbing",
        "pml_layer" => 20,
    ),
    "receivers" => Dict(
        "point_sensors" => [Dict(
            "fields" => ["vx", "vz"],
            "x" => sensor_x,
            "z" => sensor_z,
        )],
        "das" => [Dict(
            "x" => fiber_x,
            "z" => fiber_z,
            "gauge_length" => 10.0,
        )],
        "snapshots" => [Dict(
            "region" => "full",
            "times" => [0.2, 0.4, 0.6],
            "fields" => ["vx", "vz"],
        )],
    ),
)

runsim(config, velmod)
results = load_results(config["settings"]["output_file"])

results["point_sensors"]["group_1"]["vz"]           # (n_sensors, n_t)
results["das"]["fiber_1"]["strain_rate"]            # (n_channels, n_t)
results["snapshots"]["snapshot_1"]["fields"]["vz"]  # (nx, nz, n_snapshots)
```

`results` contains all the information required for post-processing and can be used to visualize the specified receivers.
For GPUs, load the backend package before running, e.g. `using CUDA` or `using Metal`, and set `"device"` in the configuration.

## Examples

| Example | Content |
|---|---|
| [`01_demo2d.ipynb`](https://github.com/wtegtow/ElasticFDSG.jl/blob/main/examples/01_demo2d.ipynb) | 2D layered model, point sensors and DAS along a deviated well |
| [`02_demo3d.ipynb`](https://github.com/wtegtow/ElasticFDSG.jl/blob/main/examples/02_demo3d.ipynb) | 3D two-layer model on the GPU, snapshots on three planes |
| [`03_marmousi.ipynb`](https://github.com/wtegtow/ElasticFDSG.jl/blob/main/examples/03_marmousi.ipynb) | Marmousi2 marine survey with streamer, ocean-bottom nodes and a DAS VSP |
| [`04_anisotropy.ipynb`](https://github.com/wtegtow/ElasticFDSG.jl/blob/main/examples/04_anisotropy.ipynb) | 3D VTI and orthorhombic media: shear-wave splitting and cusps |
| [`05_validation_sensors.jl`](https://github.com/wtegtow/ElasticFDSG.jl/blob/main/examples/05_validation_sensors.jl) | Point sensors vs. analytical solution for ISO, DC and CLVD moment tensors |
| [`06_validation_das.jl`](https://github.com/wtegtow/ElasticFDSG.jl/blob/main/examples/06_validation_das.jl) | DAS gauge-length response vs. analytical solution |

## Citing

If you find ElasticFDSG.jl useful for your work, please consider citing it (see [`CITATION.cff`](https://github.com/wtegtow/ElasticFDSG.jl/blob/main/CITATION.cff)):

```bibtex
@misc{ElasticFDSG,
  author = {William Tegtow},
  title  = {ElasticFDSG.jl: Simulating elastic wave propagation in 2D and 3D anisotropic media},
  year   = {2025},
  doi    = {10.5281/zenodo.14752931}
}
```

## Contributing

Bug reports, questions, suggestions and contributions are welcome.
