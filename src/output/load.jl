"""
    load_results(path) -> Dict{String, Any}

Load a results file written by `runsim` into a nested dictionary.

```julia
results = load_results("output.h5")
results["time"]["t"]                               # (nt)
results["point_sensors"]["group_1"]["vx"]          # (nsensors, nt)
results["das"]["fiber_1"]["strain_rate"]           # (nchannels, nt)
results["snapshots"]["snapshot_1"]["fields"]["vx"] # (nx, nz, nsnap)
```
"""
function load_results(path::String)
    if !isfile(path)
        error("Results file not found: $path")
    end
    results = h5open(path, "r") do file
        _read_group(file)
    end
    return results
end

function _read_group(group)
    d = Dict{String, Any}()
    for key in keys(group)
        obj = group[key]
        if obj isa HDF5.Group
            d[key] = _read_group(obj)
        else
            d[key] = read(obj)
        end
    end
    return d
end
