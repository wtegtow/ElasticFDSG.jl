@testset "homogeneous 3D vs analytic" begin
    vm = hom_velmod(SETUP_3D)

    for (name, mech) in MECHANISMS_3D
        wavelet =  rand(("ricker", "gauss1d")) # select a random one, testing both in 3D takes too long
        @testset "$name, $wavelet" begin
            cf   = hom_config(SETUP_3D, mech; wavelet = wavelet, order=4)

            fdsg = runsim(cf, vm; _return = true)
            rec  = fdsg.point_sensors[1].recorders

            for (i, loc) in enumerate(SETUP_3D.recs)
                num = [rec.vx.data[i, :] rec.vy.data[i, :] rec.vz.data[i, :]]
                ana = analytic_3d(SETUP_3D, fdsg, loc)
                @test misfit(num, ana) < 0.03
            end
        end
    end
end