abstract type VelocityModel end

struct VelocityModel2D{T<:AbstractArray} <: VelocityModel
    X::T  # (nx, nz)
    Z::T
    vp::T
    vs::T
    rho::T
    eps::T
    del::T
end

struct VelocityModel3D{T<:AbstractArray} <: VelocityModel
    X::T  # (nx, ny, nz)
    Y::T
    Z::T
    vp::T
    vs::T
    rho::T
    eps1::T
    eps2::T
    gam1::T
    gam2::T
    del1::T
    del2::T
    del3::T
end

function _load_velmod_from_file(path::String)::AbstractArray
    
    if !ispath(path)
        error("Velocity model file not found: $path")
    end

    if endswith(path, ".npz")
        file = npzread(path)
        if !haskey(file, "velmod")
            error("NPZ file does not contain key \"velmod\"")
        end
        return file["velmod"]

    elseif endswith(path, ".npy")
        return npzread(path)

    elseif endswith(path, ".jld2")
        file = jldopen(path)
        if !haskey(file, "velmod")
            close(file)
            error("JLD2 file does not contain key \"velmod\"")
        end
        arr = file["velmod"]
        close(file)
        return arr

    else
        error("Unsupported velocity model format. Supported: .npy, .npz, .jld2")
    end
end

function _check_velmod(arr::AbstractArray)
    nf = size(arr, 1)

    if ndims(arr) == 3
        if !(nf in (5, 7))
            error("Velmod check failed: a 2D model needs 5 fields (isotropic: X, Z, vp, vs, rho) " *
                  "or 7 fields (VTI: X, Z, vp, vs, rho, eps, del) in dim 1, got $nf")
        end
    elseif ndims(arr) == 4
        if !(nf in (6, 9, 13))
            error("Velmod check failed: a 3D model needs 6 fields (isotropic: X, Y, Z, vp, vs, rho), " *
                  "9 fields (VTI: ..., eps, del, gam) " *
                  "or 13 fields (orthorhombic: ..., eps1, eps2, gam1, gam2, del1, del2, del3) in dim 1, got $nf")
        end
    else
        error("Velmod check failed: expected a 3-D (2D sim) or 4-D (3D sim) array, got $(ndims(arr))-D")
    end

    if !all(isfinite, arr)
        error("Velmod check failed: array contains NaN or Inf values")
    end
end

function _check_axis(c, name, dim)
    d = c[2] - c[1]
    if !(d > 0 && all(x -> abs(x - d) <= d/1000, diff(c)))
        error("$name must be strictly increasing with uniform spacing along dim $dim (meshgrid with ij-indexing)")
    end
end

function _build_velmod(arr::AbstractArray)
    nf = size(arr, 1)

    # 2D
    if ndims(arr) == 3
        _check_axis(@view(arr[1, :, 1]), "X", 1)
        _check_axis(@view(arr[2, 1, :]), "Z", 2)

        X   = @view arr[1, :, :]
        Z   = @view arr[2, :, :]
        vp  = @view arr[3, :, :]
        vs  = @view arr[4, :, :]
        rho = @view arr[5, :, :]

        if nf == 7
            model = "VTI"
            eps   = @view arr[6, :, :]
            del   = @view arr[7, :, :]
        else
            model = "isotropic"
            zero_arr   = fill!(similar(arr, 1, size(arr, 2), size(arr, 3)), 0)
            zero_field = @view zero_arr[1, :, :]
            eps   = zero_field
            del   = zero_field
        end

        @logger :debug "Parsed velmod: 2D $model"
        return VelocityModel2D(X, Z, vp, vs, rho, eps, del)
    end

    # 3D
    _check_axis(@view(arr[1, :, 1, 1]), "X", 1)
    _check_axis(@view(arr[2, 1, :, 1]), "Y", 2)
    _check_axis(@view(arr[3, 1, 1, :]), "Z", 3)

    X   = @view arr[1, :, :, :]
    Y   = @view arr[2, :, :, :]
    Z   = @view arr[3, :, :, :]
    vp  = @view arr[4, :, :, :]
    vs  = @view arr[5, :, :, :]
    rho = @view arr[6, :, :, :]

    if nf == 13
        model = "orthorhombic"
        eps1  = @view arr[7,  :, :, :]
        eps2  = @view arr[8,  :, :, :]
        gam1  = @view arr[9,  :, :, :]
        gam2  = @view arr[10, :, :, :]
        del1  = @view arr[11, :, :, :]
        del2  = @view arr[12, :, :, :]
        del3  = @view arr[13, :, :, :]

    elseif nf == 9
        # the same eps, del, gam in the xz- and yz-plane, no anisotropy in the xy-plane
        model = "VTI"
        eps1  = @view arr[7, :, :, :]
        eps2  = eps1
        del1  = @view arr[8, :, :, :]
        del2  = del1
        gam1  = @view arr[9, :, :, :]
        gam2  = gam1
        zero_arr   = fill!(similar(arr, 1, size(arr, 2), size(arr, 3), size(arr, 4)), 0)
        zero_field = @view zero_arr[1, :, :, :]
        del3  = zero_field

    else
        model = "isotropic"
        zero_arr   = fill!(similar(arr, 1, size(arr, 2), size(arr, 3), size(arr, 4)), 0)
        zero_field = @view zero_arr[1, :, :, :]
        eps1  = zero_field
        eps2  = zero_field
        gam1  = zero_field
        gam2  = zero_field
        del1  = zero_field
        del2  = zero_field
        del3  = zero_field
    end

    @logger :debug "Parsed velmod: 3D $model"
    return VelocityModel3D(X, Y, Z, vp, vs, rho, eps1, eps2, gam1, gam2, del1, del2, del3)
end

function parse_velmod(input::Union{String, AbstractArray})::VelocityModel
    if input isa String
        arr = _load_velmod_from_file(input)
    else
        arr = input
    end
    _check_velmod(arr)
    return _build_velmod(arr)
end
