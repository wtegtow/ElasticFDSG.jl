const Config = Dict{String, Dict{String, Any}}

# Loads `config`:
#   - checks if required keys exist
#   - checks if values have the right type 
#   - cast types in place
# NOTE: values are not checked for physical correctness.
function parse_config(config::Union{String, Dict})::Config

    # Copy nested typed dicts as Dict{String, Any}. Required to typecast floating point precision below
    local function _untyped_config(v)
        if v isa AbstractDict
            d = Dict{String, Any}()
            for (key, value) in v
                d[String(key)] = _untyped_config(value)
            end
            return d
        elseif v isa AbstractVector && !isempty(v) && all(x -> x isa AbstractDict, v)
            list = Any[]
            for x in v
                push!(list, _untyped_config(x))
            end
            return list
        else
            return v
        end
    end

    local function read_receiver_from_file!(receiver::Dict, axis)
        path = receiver["file"]
        path isa String || error("Invalid type for receiver \"file\": expected String, got $(typeof(path))")
        ispath(path)    || error("Receiver file does not exist, got: $path")

        for a in axis
            haskey(receiver, a) && error("Receiver gives both \"file\" and \"$a\" coordinates, use only one of them")
        end

        if endswith(lowercase(path), ".csv")
            data, header = readdlm(path, ','; header=true, comments=true)
        else
            data, header = readdlm(path; header=true, comments=true)
        end
        header = lowercase.(strip.(vec(header)))

        for a in axis
            j = findfirst(==(a), header)
            j === nothing && error("Receiver file $path needs a column \"$a\", found columns: $(join(header, ", "))")
            receiver[a] = data[:, j]
        end

        @logger :debug "Read $(size(data, 1)) receiver locations from file"
        return receiver
    end

    # Reads a (nested) config key, checks its type, optionally parses it and writes it back.
    #   check key:              check_key!(cf, "settings", Dict)
    #   check nested key:       check_key!(cf, ("time", "start"), Real)
    #   check + cast nested:    check_key!(cf, ("settings", "precision"), Union{String, DataType}, parse_precision)
    # Returns the (parsed) value; errors on a missing key or a wrong type.
    local function check_key!(cf::Dict, path, T::Type, parse_fn=identity)
        keys = path isa String ? (path,) : path
        for key in keys[1:end-1]
            haskey(cf, key) || error("Missing required config key: \"$(join(keys, "."))\"")
            cf = cf[key]
        end
        key = keys[end]
        haskey(cf, key) || error("Missing required config key: \"$(join(keys, "."))\"")
        cf[key] isa T   || error("Invalid type for \"$(join(keys, "."))\": expected $T, got $(typeof(cf[key]))")
        return cf[key] = parse_fn(cf[key])
    end


    # String -> Dict
    if config isa String
        @assert ispath(config) "Path to config file does not exist, got: $config"
        supported_formats = [".yaml", ".yml"]
        if endswith(lowercase(config), ".yaml") || endswith(lowercase(config), ".yml")
            config = YAML.load_file(config)
        else
            error("Unsupported config file format. Only $(join(supported_formats, ", ")) files are supported.")
        end
    end
    config = _untyped_config(config)

    # top level configs
    settings   = check_key!(config, "settings",   Dict)
    time       = check_key!(config, "time",       Dict)
    source     = check_key!(config, "source",     Dict)
    boundaries = check_key!(config, "boundaries", Dict)
    receivers  = check_key!(config, "receivers",  Dict)

    # check settings
    _PRECISIONS = Dict("float32" => Float32, "float64" => Float64)
    function parse_precision(p::DataType)
        return p in values(_PRECISIONS) ? p : error("Unsupported precision: $p")
    end
    function parse_precision(p::String)
        p = lowercase(p)
        return p in keys(_PRECISIONS) ?  _PRECISIONS[p] : error("Unsupported precision: $p")
    end
    required_settings = [
        ("dimension",  Int),
        ("device",     String),
        ("precision",  Union{String, DataType}, parse_precision),
        ("spatial_derivative_order", Int),
        ("verbose", Bool),
        ("output_file", String),
    ]
    for spec in required_settings
        check_key!(settings, spec...)
    end
    dim = settings["dimension"]
    dim ∉ [2,3] && error("Dimension must be 2 or 3, got $(dim)")
    fp  = settings["precision"]

    # warn before the simulation, so it can still be aborted
    output_file = settings["output_file"]
    if output_file != "none" && isfile(output_file)
        @logger :warn "Output file $output_file already exists, it will be overwritten after the simulation."
    end

    # check time
    required_time = [
        ("start", Real, fp),
        ("end", Real, fp),
        ("timestep", Real, fp),
    ]
    for spec in required_time
        check_key!(time, spec...)
    end

    # check source
    required_source = [
        ("dominant_frequency", Real, fp),
        ("wavelet_type", String),
        ("wavelet_center", Real, fp),
        (("location","x"), Real, fp),
        (("location","z"), Real, fp),
    ]
    if dim == 3
        push!(required_source, (("location", "y"), Real, fp))
    end
    for spec in required_source
        check_key!(source, spec...)
    end

    # check mechanism: "mechanism" => Dict("moment_tensor" => Dict(...))
    mechanism = check_key!(source, "mechanism", Dict)
    if haskey(mechanism, "explosion")
        required_mechanism = [
            (("explosion", "amplitude"), Real, fp),
        ]
    elseif haskey(mechanism, "double_couple")
        required_mechanism = [
            (("double_couple", "seismic_moment"), Real, fp),
            (("double_couple", "strike"), Real, fp),
            (("double_couple", "dip"),    Real, fp),
            (("double_couple", "rake"),   Real, fp),
        ]
    elseif haskey(mechanism, "moment_tensor")
        required_mechanism = [
            (("moment_tensor", "seismic_moment"), Real, fp),
            (("moment_tensor", "Mxx"), Real, fp),
            (("moment_tensor", "Mxz"), Real, fp),
            (("moment_tensor", "Mzz"), Real, fp),
        ]
        if dim == 3
            push!(required_mechanism, (("moment_tensor", "Mxy"), Real, fp))
            push!(required_mechanism, (("moment_tensor", "Myy"), Real, fp))
            push!(required_mechanism, (("moment_tensor", "Myz"), Real, fp))
        end
    elseif haskey(mechanism, "force")
        required_mechanism = [
            (("force", "amplitude"), Real, fp),
            (("force", "fx"), Real, fp),
            (("force", "fz"), Real, fp),
        ]
        if dim == 3
            push!(required_mechanism, (("force", "fy"), Real, fp))
        end
    else
        error("Invalid source mechanism, valid mechanisms are \"explosion\", \"double_couple\", \"moment_tensor\" and \"force\"")
    end
    for spec in required_mechanism
        check_key!(mechanism, spec...)
    end

    # check boundaries
    required_boundaries = [
        ("pml_layer", Int),
        ("xstart", String),
        ("xend", String),
        ("zstart", String),
        ("zend", String),
    ]
    if dim == 3
        push!(required_boundaries, ("ystart", String))
        push!(required_boundaries, ("yend", String))
    end
    for spec in required_boundaries
        check_key!(boundaries, spec...)
    end
    for (key, _) in required_boundaries
        if key != "pml_layer" && !(boundaries[key] in ("absorbing", "reflecting"))
            error("Invalid boundary \"$key\" => \"$(boundaries[key])\", valid values are \"absorbing\" and \"reflecting\"")
        end
    end

    # check optional receivers
    _to_fp_vector(v) = all(x -> x isa Real, v) ? fp.(v) : error("Expected a list of numbers, got $v")
    axis = dim == 2 ? ("x", "z") : ("x", "y", "z")

    # vector of point sensors
    if haskey(receivers, "point_sensors")
        required_point_sensors = [
            ("fields", AbstractVector),
            ("x", AbstractVector, _to_fp_vector),
            ("z", AbstractVector, _to_fp_vector),
        ]
        if dim == 3
            push!(required_point_sensors, ("y", AbstractVector, _to_fp_vector))
        end
        point_sensors = check_key!(receivers, "point_sensors", AbstractVector)
        for point_sensor in point_sensors
            if haskey(point_sensor, "file")
                read_receiver_from_file!(point_sensor, axis)
            end
            for spec in required_point_sensors
                check_key!(point_sensor, spec...)
            end

            n = length(point_sensor["x"])
            if n == 0
                error("Point sensor needs at least one location, got empty coordinates")
            end
            for a in axis
                if length(point_sensor[a]) != n
                    error("Point sensor coordinates must have equal length, got x with $n and $a with $(length(point_sensor[a])) entries")
                end
            end
        end
    end

    # vector of fibers
    if haskey(receivers, "das")
        required_das = [
            ("x", AbstractVector, _to_fp_vector),
            ("z", AbstractVector, _to_fp_vector),
            ("gauge_length", Real, fp),
        ]
        if dim == 3
            push!(required_das, ("y", AbstractVector, _to_fp_vector))
        end
        fibers = check_key!(receivers, "das", AbstractVector)
        for fiber in fibers
            if haskey(fiber, "file")
                read_receiver_from_file!(fiber, axis)
            end
            for spec in required_das
                check_key!(fiber, spec...)
            end

            n = length(fiber["x"])
            if n < 2
                error("DAS fiber needs at least 2 channels, got $n")
            end
            for a in axis
                if length(fiber[a]) != n
                    error("DAS fiber coordinates must have equal length, got x with $n and $a with $(length(fiber[a])) entries")
                end
            end
        end
    end

    # vector of snapshot groups
    #   "region" => "full":    the whole physical domain (2D planes, 3D volume)
    #   "region" => "planes" => Dict("z" => [1000.0], "y" => [800.0])
    if haskey(receivers, "snapshots")
        required_snapshots = [
            ("region", String),
            ("times",  AbstractVector, _to_fp_vector),
            ("fields", AbstractVector, v -> String.(v)),
        ]
        snapshots = check_key!(receivers, "snapshots", AbstractVector)
        for snapshot in snapshots
            for spec in required_snapshots
                check_key!(snapshot, spec...)
            end

            region = snapshot["region"]
            if region == "full"
                if haskey(snapshot, "planes")
                    error("Snapshot \"planes\" are only used with region \"planes\", got region \"full\"")
                end
            elseif region == "planes"
                if dim == 2
                    error("Snapshot region \"planes\" is only available in 3D, use region \"full\" in 2D")
                end

                planes = check_key!(snapshot, "planes", Dict)
                for a in keys(planes)
                    if !(a in axis)
                        error("Invalid snapshot plane axis \"$a\", valid axes are $axis")
                    end
                end
                nplanes = 0
                for a in axis
                    if haskey(planes, a)
                        nplanes += length(check_key!(planes, a, AbstractVector, _to_fp_vector))
                    end
                end
                if nplanes == 0
                    error("Snapshot region \"planes\" needs at least one plane, e.g. \"planes\" => Dict(\"z\" => [1000.0])")
                end
            else
                error("Invalid snapshot region \"$region\", valid regions are \"full\" and \"planes\"")
            end
        end
    end

    @logger :debug "Parsed config"
    return Dict{String, Dict{String, Any}}(
        "settings" => settings,
        "time" => time, 
        "source"=>source,
        "boundaries"=>boundaries,
        "receivers"=>receivers 
    )
end