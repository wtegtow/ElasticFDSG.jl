#=
This script validates the numerical solution of ElasticFDSG against the
analytical solution for a point moment tensor source in a homogeneous medium.
It runs three simulations with different moment tensor types (ISO, DC, CLVD)
and compares numerical seismograms with their analytical solution.
=#

using Pkg; Pkg.activate(@__DIR__)
using Metal
using GLMakie
using ElasticFDSG
using LinearAlgebra
include(joinpath(@__DIR__, "..", "test", "utils.jl")) # for analytical solution

# velocity model
h = 5.0;
x = 0:h:1000;
y = 0:h:300;
z = 0:h:1000;
nx, ny, nz = length(x), length(y), length(z);

X, Y, Z = zeros(nx, ny, nz), zeros(nx, ny, nz), zeros(nx, ny, nz)
for i in 1:nx, j in 1:ny, k in 1:nz
    X[i,j,k] = x[i]
    Y[i,j,k] = y[j]
    Z[i,j,k] = z[k]
end
vm = (; vp=3000, vs=2000, rho=2500)
velmod = zeros(6, nx, ny ,nz);
velmod[1,:,:,:] .= X;
velmod[2,:,:,:] .= Y;
velmod[3,:,:,:] .= Z;
velmod[4,:,:,:] .= vm.vp;
velmod[5,:,:,:] .= vm.vs;
velmod[6,:,:,:] .= vm.rho;

# config
config = Dict(
    "settings" => Dict(
        "dimension" => 3,
        "device" => "metal",
        "precision" => Float32,
        "spatial_derivative_order" => 4,
        "verbose" => true,
        "output_file" => "none"
    ),
    "time" => Dict(
        "start" => 0.0,
        "end" => 0.7,
        "timestep" => 0.001
    ),
    "source" => Dict(
        "dominant_frequency" => 20,
        "wavelet_type" => "ricker",
        "wavelet_center" => 0.0625,
        "location" => Dict(
            "x" => 52.42,
            "y" => 102.31,
            "z" => 498.21
        ),
        "mechanism" => Dict(
            "moment_tensor" => Dict(
                "seismic_moment" => 1e15,
                "Mxx" => 0,
                "Myy" => 0,
                "Mzz" => 0,
                "Mxy" => 0,
                "Mxz" => 0,
                "Myz" => 0,
            )
        )
    ),
    "boundaries" => Dict(
        "xstart" => "absorbing",
        "xend" => "absorbing",
        "ystart" => "absorbing",
        "yend" => "absorbing",
        "zstart" => "absorbing",
        "zend" => "absorbing",
        "pml_layer" => 10
    ),
    "receivers" => Dict(
        "point_sensors" => [Dict( # some off-grid sensors
            "fields" => ["vx", "vy", "vz"],
            "x" => [950.0, 951.3, 950.0, 951.3, 950.0, 951.3, 950.0, 951.3, 950.0, 951.3],
            "y" => [200.0, 198.7, 200.0, 198.7, 200.0, 198.7, 200.0, 198.7, 200.0, 198.7],
            "z" => [50.0, 153.6, 250.0, 353.6, 450.0, 553.6, 650.0, 753.6, 850.0, 953.6]
        )]
    )
)

# moment tensors
M_iso = Dict(
    "seismic_moment" => 1e15,
    "Mxx" => 1,
    "Myy" => 1,
    "Mzz" => 1,
    "Mxy" => 0,
    "Mxz" => 0,
    "Myz" => 0,
)

M_dc = Dict(
    "seismic_moment" => 1e15,
    "Mxx" => 0,
    "Myy" => 0,
    "Mzz" => 0,
    "Mxy" => 0,
    "Mxz" => 1,
    "Myz" => 0,
)

M_clvd = Dict(
    "seismic_moment" => 1e15,
    "Mxx" => 1,
    "Myy" => 1,
    "Mzz" => -2,
    "Mxy" => 0,
    "Mxz" => 0,
    "Myz" => 0,
)

# run simulation for each source
simulations = []
for mt in (M_iso, M_dc, M_clvd)
    config["source"]["mechanism"]["moment_tensor"] = mt
    sim = runsim(config, velmod; _return=true)
    push!(simulations, sim)
end

nrm(x) = x ./ maximum(abs, x)
cc(a, b) = dot(a, b) / (norm(a) * norm(b))
amp_ratio_dB(a, b) = 20 * log10(maximum(abs, b) / maximum(abs, a))

begin
    fig = Figure(size=(1000,1000))
    sensors = config["receivers"]["point_sensors"][1]
    sensor_locs = [(x,y,z) for (x,y,z) in zip(sensors["x"],sensors["y"],sensors["z"])]
    tlims = (0.25, 0.7)

    for (i,m) in enumerate(("ISO", "DC", "CLVD"))
        fdsg = simulations[i]
        t    = fdsg.time.t_half
        rec  = fdsg.point_sensors[1].recorders
        tids = findall(tlims[1] .<= t .<= tlims[2])

        # numerical and analytical seismograms per component, each (nsensors, nt)
        num = (rec.vx.data, rec.vy.data, rec.vz.data)
        ana = (zeros(size(rec.vx.data)), zeros(size(rec.vy.data)), zeros(size(rec.vz.data)))
        for (n, loc) in enumerate(sensor_locs)
            sol = analytic_3d(vm, fdsg, loc)                       # (nt, 3) with columns vx, vy, vz
            for j in 1:3
                ana[j][n, :] = sol[:, j]
            end
        end

        for (j,c) in enumerate(("vx","vy","vz"))
            N, A = num[j], ana[j]
            # misfit over all sensors within the time window
            CC = cc(A[:, tids], N[:, tids])
            AR = amp_ratio_dB(A[:, tids], N[:, tids])

            ax = Axis(fig[j,i], yreversed=true, xlabel="time [s]", ylabel="Sensor id",
                      title="$m-$c | CC: $(round(CC, digits=4)) | AR: $(round(AR, digits=2)) dB")
            for n in eachindex(sensor_locs)
                lines!(ax, t, nrm(N[n,:]) .+ n, color="blue", label="Numeric")
                lines!(ax, t, nrm(A[n,:]) .+ n, color="red", linestyle=:dash, label="Analytic")
            end
            xlims!(ax, tlims...)
            i == j == 1 && axislegend(ax, unique=true)
        end
    end
    save(joinpath(@__DIR__, "05_validation_sensors.png"), fig)
    display(fig)
end