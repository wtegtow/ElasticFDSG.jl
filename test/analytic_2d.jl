@testset "homogeneous 2D vs analytic" begin
    vm = hom_velmod(SETUP_2D)

    for wavelet in ("ricker", "gauss1d")
        @testset "force, $wavelet" begin
            cf   = hom_config(SETUP_2D, MECHANISMS_2D["force"]; wavelet = wavelet)
            
            fdsg = runsim(cf, vm; _return = true)
            rec  = fdsg.point_sensors[1].recorders

            for (i, loc) in enumerate(SETUP_2D.recs)
                num = [rec.vx.data[i, :] rec.vz.data[i, :]]
                ana = analytic_2d(SETUP_2D, fdsg, loc)
                @test misfit(num, ana) < 0.05
            end
        end
    end
end
