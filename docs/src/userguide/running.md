# Running a Simulation

A simulation needs two inputs: a **velocity model** and a **configuration**.
Both are passed to [`runsim`](@ref), which runs the simulation and writes the recorded data to an HDF5 file.
[`load_results`](@ref) reads the file back.

```julia
using ElasticFDSG

velmod = ...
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

Both inputs can also be given as file paths, in any combination:

```julia
runsim("config.yaml", "model.npy")
runsim(config, "model.jld2")
```

The following pages follow the workflow: build the [Velocity Model](velmod.md), write the [Configuration](config.md)
with its [Source](source.md) and [Receivers](receivers.md), and read the [Results](results.md).
[GPU & Performance](gpu.md) and [Choosing Parameters](parameters.md) help to run large models fast and accurately.
