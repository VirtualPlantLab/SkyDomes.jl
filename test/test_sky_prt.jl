using SkyDomes
using PlantGeomPrimitives
import PlantGeomPrimitives as PGP
using PlantRayTracer
using Test
using Logging

include("legacy_sky.jl")

# Two sources are the same if all their fields are identical (bit for bit)
same_source(a, b) = a.geom === b.geom && a.angle === b.angle && a.power === b.power &&
                    a.nrays == b.nrays

let
    # Scene with a grid cloner, as in test_raytracing.jl
    r = Rectangle(length = 2.0, width = 1.0)
    rotatey!(r, -90.0)
    translate!(r, Vec(0.0, 0.5, 0.0))
    mesh = Mesh([r])
    PGP.add_property!(mesh, :materials, [Black(1), Black(1)])
    settings = RTSettings(nx = 3, ny = 3, dx = 2.0, dy = 1.0)
    acc_mesh = accelerate(mesh, settings = settings)

    # The refactored sky returns exactly the same sources as SkyDomes 1.0.2
    cases = [
        (;),
        (Idir = (0.4, 0.3), Idif = (0.2, 0.1), theta_dir = 35.0, phi_dir = 120.0),
        (sky_model = UniformSky, dome_method = equal_angle_intervals, ntheta = 5, nphi = 8),
        (sky_model = CIE, Idir = 0.3, Idif = 0.7, theta_dir = 50.0),
        (α = 30.0, alpha_soil = 20.0, beta_soil = 90.0, theta_dir = 60.0, phi_dir = 10.0),
        (α = 0.0, alpha_soil = 45.0, beta_soil = 0.0, nrays_dif = 12_345),
        (Idir = 0.0, Idif = 0.5, nrays_dif = 1_000),
        (Idir = 0.5, Idif = 0.0, nrays_dir = 777, theta_dir = 80.0, phi_dir = 300.0),
    ]
    for kw in cases
        old, new = with_logger(NullLogger()) do
            LegacySky.legacy_sky(acc_mesh; kw...), sky(acc_mesh; kw...)
        end
        @test length(old) == length(new)
        @test all(same_source.(old, new))
    end

    # The same warnings are emitted
    kw = (alpha_soil = 45.0, beta_soil = 0.0)
    @test_logs (:warn,) match_mode = :any sky(acc_mesh; kw...)
    @test_nowarn sky(acc_mesh; kw..., warn_slope = false)

    # DirectionalSource on a DiscreteSky gives the same sources as sky
    dsky = discrete_sky(Idir = 0.4, Idif = 0.6, theta_dir = 25.0)
    @test all(same_source.(
        DirectionalSource(dsky, acc_mesh; nrays_dir = 10, nrays_dif = 100),
        sky(acc_mesh; Idir = 0.4, Idif = 0.6, theta_dir = 25.0, nrays_dir = 10,
            nrays_dif = 100)))

    # The directions of a DiscreteSky are those of PlantRayTracer (reversed)
    for (θ, Φ, α, as, bs) in ((0.0, 0.0, 180.0, 0.0, 180.0),
        (35.0, 120.0, 180.0, 0.0, 180.0),
        (60.0, 10.0, 30.0, 20.0, 90.0), (85.0, 300.0, 0.0, 45.0, 0.0),
        (12.5, 200.0, 270.0, 10.0, 250.0))
        u = SkyDomes._sky_direction(θ, Φ, α, as, bs)
        @test u ≈ -FixedSource(θ, Φ, α, as, bs).dir atol = 1e-14
    end

    # Turtle domes: sources point along the turtle directions and carry the irradiance
    sources = sky(acc_mesh; Idir = 0.4, Idif = 0.6, theta_dir = 25.0,
        dome_method = turtle(46), nrays_dif = 46_000, nrays_dir = 1_000)
    dsky = discrete_sky(Idir = 0.4, Idif = 0.6, theta_dir = 25.0, dome_method = turtle(46))
    @test length(sources) == 47
    @test all(sources[i].angle.dir == -sector_directions(dsky)[i] for i in 1:46)
    @test sources[end].angle.dir == FixedSource(25.0, 0.0).dir
    @test all(s.nrays == 1_000 for s in sources[1:46])
    box_area = 2.0 * 1.0
    @test sum(s.power[1] * s.nrays for s in sources[1:46]) ≈ 0.6 * box_area
    @test sources[end].power[1] * sources[end].nrays ≈ 0.4 * box_area

    # Keyword arguments for CIE are passed on
    sources = sky(acc_mesh; sky_model = CIE, type = 12, θₛ = 30.0, Φₛ = 90.0)
    @test length(sources) == 109

    # A mesh without grid cloner
    @test_logs (:error,) sky(mesh)
end
