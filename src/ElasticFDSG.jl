module ElasticFDSG

export runsim, load_results

using ProgressMeter
using KernelAbstractions
using YAML, HDF5, NPZ, JLD2
using LinearAlgebra, Printf, Dates, DelimitedFiles

include(joinpath(@__DIR__, "utils", "logger.jl"))

include(joinpath(@__DIR__, "input", "config.jl"))
include(joinpath(@__DIR__, "input", "device.jl"))
include(joinpath(@__DIR__, "input", "velmod.jl"))

include(joinpath(@__DIR__, "model", "domain.jl"))
include(joinpath(@__DIR__, "model", "stagger.jl"))
include(joinpath(@__DIR__, "model", "interpolate.jl"))
include(joinpath(@__DIR__, "model", "elastic.jl"))
include(joinpath(@__DIR__, "model", "time.jl"))

include(joinpath(@__DIR__, "source", "wavelet.jl"))
include(joinpath(@__DIR__, "source", "mechanism.jl"))
include(joinpath(@__DIR__, "source", "source.jl"))

include(joinpath(@__DIR__, "wavefield", "fields.jl"))
include(joinpath(@__DIR__, "wavefield", "cpml.jl"))

include(joinpath(@__DIR__, "receiver", "recorder.jl"))
include(joinpath(@__DIR__, "receiver", "point_sensors.jl"))
include(joinpath(@__DIR__, "receiver", "das.jl"))
include(joinpath(@__DIR__, "receiver", "snapshots.jl"))

mutable struct FDSG
    config::Config
    device::Device
    domain::Domain
    elastic::Elastic
    fields::Fields
    time::SimTime
    source::Source
    pml::PML
    point_sensors::Vector{PointSensor}
    das::Vector{DAS}
    snapshots::Vector{Snapshot}
end

include(joinpath(@__DIR__, "kernel", "inject.jl"))
include(joinpath(@__DIR__, "kernel", "forward.jl"))
include(joinpath(@__DIR__, "kernel", "solver.jl"))

include(joinpath(@__DIR__, "output", "summary.jl"))
include(joinpath(@__DIR__, "output", "write.jl"))
include(joinpath(@__DIR__, "output", "load.jl"))

"""
    runsim(config, velmod; log_level=:warn, block_size=nothing) -> nothing

Run an elastic forward simulation and write the results to the HDF5 file given by
`config["settings"]["output_file"]` (read it back with [`load_results`](@ref)).

# Arguments
- `config`: simulation configuration, a `Dict` or a path to a `.yaml` / `.yml` file.
- `velmod`: velocity model, an `AbstractArray` or a path to a `.jld2`, `.npy` or `.npz` file.

# Keywords
- `log_level`: one of `:debug`, `:info`, `:warn`.
- `block_size`: kernel workgroup size, `(bx, bz)` in 2D or `(bx, by, bz)` in 3D.
  If `nothing`, a backend-dependent default is used.

# Examples
```julia
runsim(config, velmod)                  # from Dict and array
runsim("config.yaml", "velmod.jld2")    # from file paths
runsim("config.yaml", "velmod.npy"; log_level=:info, block_size=(16, 16))
```
"""
function runsim(
    config::Union{String, Dict},
    velmod::Union{String, AbstractArray};
    log_level::Symbol=:warn,
    block_size::Union{Nothing,Tuple{Int,Int}, Tuple{Int,Int,Int}}=nothing, 
    _return::Bool=false)

    set_log_level!(log_level)
    @logger :debug "Hello from ElasticFDSG"

    config = parse_config(config)
    device = parse_device(config)
    velmod = parse_velmod(velmod)

    domain  = init_domain(config, velmod)
    elastic = init_elastic(config, velmod, domain)
    time    = init_time(config, domain, elastic)
    source  = init_source(config, domain, elastic, time)
    velmod  = nothing; GC.gc() # free velmod memory before allocating new fields
    fields  = init_fields(config, domain)
    pml     = init_cpml(config, domain, elastic, time, source)

    point_sensors = init_point_sensors(config, domain, time)
    das = init_das(config, domain, time)
    snapshots = init_snapshots(config, domain, time)

    fdsg = FDSG(config, device, domain, elastic, fields, time, source, pml, point_sensors, das, snapshots)
    config["settings"]["verbose"] && _print_summary(fdsg)
    
    fdsg = solve!(fdsg; block_size=block_size)
    write_results(fdsg)

    if _return 
        return fdsg
    else 
        return nothing 
    end
end

end