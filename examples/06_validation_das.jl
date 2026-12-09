#=
Gauge length response of DAS, numerical vs analytical, with the parameters of Dean, Cuny & Hartog (2017), Figs. 8 and 9.
With a gauss1d source wavelet, the fibre strain at a point gauge is a 40 Hz Ricker wavelet.
Analytical (plane wave) solution:
    H(f)  = sinc(f GL / v)                                      (Fig. 8)
    ΔL(t) = A v [I1(t + GL/2v) - I1(t - GL/2v)],  I1' = Ricker  (Fig. 9a)
=#

using Pkg; Pkg.activate(@__DIR__)
using Metal
using GLMakie
using ElasticFDSG
using FFTW

h = 1.0
x = 0:h:200
y = 0:h:200
z = 0:h:700

nx, ny, nz = length(x), length(y), length(z)
X, Y, Z = zeros(nx,ny,nz), zeros(nx,ny,nz), zeros(nx,ny,nz)
for i in 1:nx, j in 1:ny, k in 1:nz
    X[i,j,k] = x[i]
    Y[i,j,k] = y[j]
    Z[i,j,k] = z[k]
end

vp, f0, ts = 1000.0, 40.0, 0.04
zs = 20

velmod = zeros(6, nx, ny, nz)
velmod[1,:,:,:] .= X
velmod[2,:,:,:] .= Y
velmod[3,:,:,:] .= Z
velmod[4,:,:,:] .= vp          # vp
velmod[5,:,:,:] .= vp/sqrt(3)  # vs
velmod[6,:,:,:] .= 2300;       # rho

# vertical force above a vertical fiber (VSP) with different GL
gl = [1, 5, 10, 15, 20, 25]
fiber_z = collect(100:1:680)
fiber_x = fill(100, length(fiber_z))
fiber_y = fill(100, length(fiber_z))
config = Dict(
    "settings" => Dict(
        "dimension" => 3,
        "device" => "metal",
        "precision" => Float32,
        "spatial_derivative_order" => 4,
        "verbose" => true,
        "output_file" => "none",
    ),
    "time" => Dict(
        "start" => 0.0,
        "end" => 0.7,
        "timestep" => 3e-4,
    ),
    "source" => Dict(
        "dominant_frequency" => f0,
        "wavelet_type" => "gauss1d",
        "wavelet_center" => ts,
        "location" => Dict(
            "x" => 100,
            "y" => 100,
            "z" => zs
        ),
        "mechanism" => Dict(
            "force" => Dict(
                "amplitude" => 1,
                "fx" => 0.0,
                "fy" => 0.0,
                "fz" => 1.0
            ),
        ),
    ),
    "boundaries" => Dict(
        "xstart" => "absorbing",
        "xend" => "absorbing",
        "ystart" => "absorbing",
        "yend" => "absorbing",
        "zstart" => "absorbing",
        "zend" => "absorbing",
        "pml_layer" => 20,
    ),
    "receivers" => Dict(
        "das" => [Dict("x" => fiber_x, "y" => fiber_y, "z"=>fiber_z, "gauge_length"=>g) for g in gl]
    ),
)

fdsg = runsim(config, velmod; _return=true);

t, dt = fdsg.time.t_half, fdsg.time.dt
f = rfftfreq(length(t), 1/dt)

# fibre strain at channel zc
function fibre_strain(zc)
    c  = findfirst(==(zc), fiber_z)
    ε̇  = reduce(hcat, [ElasticFDSG.strain_rate(d)[c, :] for d in fdsg.das])
    t_arr = (zc - zs)/vp + ts                             # P arrival at the channel
    ε̇ .*= abs.(t .- t_arr) .< maximum(gl)/(2vp) + 0.03    # keep the P pulse: longest gauge + half pulse length
    return cumsum(ε̇, dims=1) .* dt                        # fibre strain ε_f = ΔL / GL
end

# analytical (Dean et al., 2017)
R(f)        = (f/f0)^2 * exp(1 - (f/f0)^2)                # Ricker amplitude spectrum, eq.(17)
H_GL(f, GL) = abs(sinc(f * GL / vp))                      # moving average over GL, eq.(15)
I1(τ)       = τ * exp(-(π*f0*τ)^2)                        # ∫ Ricker dτ
ΔL(GL, tp)  = @. vp * (I1(t - tp + GL/2vp) - I1(t - tp - GL/2vp))   # ΔL / A = ∫ ε dx / A over the gauge, eqs.(10)-(11)

#=
NOTE:
Discrepancies between ana and num originate from point source vs the plane wave theory of Dean et al., which does not include:
    - geometrical spreading: the two gauge ends see amplitudes that differ by ≈ GL/r, which makes the wavelets asymmetric,
    - near-field terms of a point force, so the strain is not a pure Ricker (≈ λ/(2πr)).
Both decrease with the source-channel distance r (choose several channel depths below to compare).
=#
begin
    depths = [620]

    fig = Figure(size=(1000, 400))
    colors = [:green, :red, :cyan, :magenta, :olive]
    ana = (linewidth=2,)
    num = (color=:black, linestyle=:dash)

    for (row, zc) in enumerate(depths)
        # numerical
        ε  = fibre_strain(zc)
        E  = abs.(rfft(ε, 1))                             # amplitude spectra |ε_f(f)|
        H  = E ./ E[:, 1]                                 # gauge response |ε_f(f, GL)| / |ε_f(f, point)|
        En = E ./ maximum(E[:, 1])                        # spectra, normalized to the point gauge
        i0 = argmax(abs.(ε[:, 1]))
        tp, A = t[i0], ε[i0, 1]                           # peak time and peak of the point strain
        τ  = t .- tp .+ 0.05                              # time axis as in Fig. 9a

        ax1 = Axis(fig[row,1], xlabel="Frequency [Hz]", ylabel="Response",       limits=(0, 100, 0, 1.02))
        ax2 = Axis(fig[row,2], xlabel="Time [s]",       ylabel="ΔL / ε_max [m]", limits=((0, 0.1), nothing))
        ax3 = Axis(fig[row,3], xlabel="Frequency [Hz]", ylabel="Amplitude",      limits=((0, 100), nothing))
        Label(fig[row,0], "r = $(zc - zs)m", rotation=π/2, tellheight=false)

        lines!(ax1, f, R.(f); color=:blue, ana...)
        lines!(ax1, f, En[:, 1]; num...)
        for (k, GL, col) in zip(2:length(gl), gl[2:end], colors)
            lines!(ax1, f, H_GL.(f, GL); color=col, ana...)                 # Fig. 8:  response
            lines!(ax1, f, H[:, k]; num...)
            lines!(ax2, τ, ΔL(GL, tp); color=col, ana...)                   # Fig. 9a: ΔL(t)
            lines!(ax2, τ, GL .* ε[:, k] ./ A; num...)
            lines!(ax3, f, GL .* H_GL.(f, GL) .* R.(f); color=col, ana...)  # Fig. 9b: |ΔL(f)|
            lines!(ax3, f, GL .* En[:, k]; num...)
        end
    end
    Legend(fig[length(depths)+1, 1:3],
        [LineElement(; num...); LineElement(; color=:blue, ana...); [LineElement(; color=col, ana...) for col in colors]],
        ["Numeric"; "Ricker"; ["GL = $GL m" for GL in gl[2:end]]];
        orientation=:horizontal, framevisible=false)
    save(joinpath(@__DIR__, "06_validation_das.png"), fig)
    display(fig)
end
