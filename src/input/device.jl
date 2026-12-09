struct Device
    name::String
    backend             # KernelAbstractions backend instance
    array               # Array constructor (Array, CuArray, MtlArray, …)
end

function parse_device(config::Config)::Device
    device_str = lowercase(String(config["settings"]["device"]))

    # CPU 
    if device_str in ["cpu"]
        dvc = Device("cpu", KernelAbstractions.CPU(), Array) 

    # NVIDIA CUDA
    elseif device_str in ["cuda", "nvidia"]
        isdefined(Main, :CUDA) || error("CUDA.jl not loaded in Main. Run `using CUDA` first.")
        devs = Main.CUDA.devices()
        isempty(devs) && error("No CUDA device found.")
        name = String(Main.CUDA.name(Main.CUDA.device!(0)))
        dvc = Device(name, Main.CUDA.CUDABackend(), Main.CuArray)

    # Apple Metal
    elseif device_str in ["metal", "apple", "mac"]
        isdefined(Main, :Metal) || error("Metal.jl not loaded in Main. Run `using Metal` first.")
        devs = Main.Metal.MTL.devices()
        isempty(devs) && error("No Metal device found.")
        name = String(devs[1].name)
        dvc = Device(name, Main.Metal.MetalBackend(), Main.MtlArray)

    # AMD ROCm (not tested, but added for completeness)
    elseif device_str in ["amd", "rocm","amdgpu"]
        isdefined(Main, :AMDGPU) || error("AMDGPU.jl not loaded in Main. Run `using AMDGPU` first.")
        devs = Main.AMDGPU.devices()
        isempty(devs) && error("No AMD device found.")
        name = String(devs[1])
        dvc = Device(name, Main.AMDGPU.ROCBackend(), Main.ROCArray)

    # Intel oneAPI (not tested, but added for completeness)
    elseif device_str in ["intel", "oneapi"]
        isdefined(Main, :oneAPI) || error("oneAPI.jl not loaded in Main. Run `using oneAPI` first.")
        dev = Main.oneAPI.device()
        isnothing(dev) && error("No oneAPI device found.")
        name = String(dev)
        dvc = Device(name, Main.oneAPI.oneAPIBackend(), Main.oneArray)

    else
        error("Unknown device: \"$device_str\". Valid options: cpu, cuda, metal, amd, oneapi")
    end

    # array operation test on device
    fp = config["settings"]["precision"]
    try
        arr1 = dvc.array(zeros(fp, 10))
        arr2 = dvc.array(ones(fp, 10))
        arr1 + arr2
    catch e
        error("Array operation failed on $(dvc.name):\n $(sprint(showerror, e))")
    end

    @logger :debug "Parsed device $(dvc.name)"
    return dvc
end