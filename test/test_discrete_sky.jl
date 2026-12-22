using SkyDomes
using Test
using StaticArrays
import LinearAlgebra: norm

let
    # Turtle domes: size, unit directions above the horizon, exact zenith first, and the
    # elevation of the lowest direction
    lowest = Dict(6 => 26.6, 16 => 10.8, 46 => 4.0, 136 => 1.5, 406 => 0.6)
    for n in (1, 6, 16, 46, 136, 406)
        dirs = turtle(n).directions
        @test length(turtle(n)) == n
        @test dirs[1] == SVector(0.0, 0.0, 1.0)
        @test all(d -> isapprox(norm(d), 1.0, atol = 1e-6), dirs)
        @test all(d -> d[3] > 0.0, dirs)
        @test allunique(dirs)
        n > 1 && @test isapprox(minimum(d -> asind(d[3]), dirs), lowest[n], atol = 0.05)
    end
    @test_throws ArgumentError turtle(10)

    # Every sky model on a turtle dome: one sun sector last with zero weight, weights of
    # sky sectors add up to 1, irradiance adds up to Idif and Idir in every waveband
    models = (UniformSky, StandardSky, CIE, ArchimedSky,
        CIE(type = 12, θₛ = 30.0, Φₛ = 45.0),
        ArchimedSky(theta_sun = 30.0, phi_sun = 45.0, diffuse_fraction = 0.4))
    for model in models
        s = discrete_sky(Idir = (0.5, 0.2), Idif = (0.3, 0.1), theta_dir = 30.0,
            phi_dir = 45.0, sky_model = model, dome_method = turtle(46))
        @test length(s) == 47
        @test dome_name(s) == :turtle
        @test sector_kinds(s)[end] == :sun
        @test count(==(:sun), sector_kinds(s)) == 1
        @test sector_weights(s)[end] == 0.0
        @test sum(sector_weights(s)[1:46]) ≈ 1.0
        @test sum(sector_irradiance(s)[1:46]) ≈ SVector(0.3, 0.1)
        @test sector_irradiance(s)[end] == SVector(0.5, 0.2)
        @test all(sector_irradiance(s)[i][1] > 0.0 for i in 1:46)
        @test sector_directions(s)[1:46] == turtle(46).directions
    end

    # Uniform sky on a turtle: irradiance proportional to the cosine of the zenith angle
    s = discrete_sky(Idir = 0.0, Idif = 1.0, sky_model = UniformSky,
        dome_method = turtle(46))
    @test length(s) == 46
    c = [d[3] for d in sector_directions(s)]
    @test first.(sector_irradiance(s)) ≈ c ./ sum(c)

    # Turtle directions are fixed in the scene: alpha only changes their azimuth angles
    s1 = discrete_sky(Idir = 0.0, Idif = 1.0, dome_method = turtle(16), alpha = 180.0)
    s2 = discrete_sky(Idir = 0.0, Idif = 1.0, dome_method = turtle(16), alpha = 90.0)
    @test sector_directions(s1) == sector_directions(s2)
    @test all(isapprox.(mod.(sector_azimuths(s1) .- sector_azimuths(s2), 360.0), 90.0,
        atol = 1e-9))
    # ... and the angles reproduce the directions (which are normalised in Float32, as in
    # ArchimedLight, so they are unit vectors to about 1e-8 only)
    for (u, θ, Φ) in zip(sector_directions(s2), sector_zeniths(s2), sector_azimuths(s2))
        @test SkyDomes._sky_direction(θ, Φ, 90.0, 0.0, 180.0) ≈ u / norm(u) atol = 1e-12
    end

    # The sun at the zenith points up; the sun direction follows alpha - phi_dir as the
    # azimuth measured from the X axis
    s = discrete_sky(Idir = 1.0, Idif = 0.0, theta_dir = 0.0)
    @test length(s) == 1
    @test sector_kinds(s) == [:sun]
    @test sector_directions(s)[1] ≈ SVector(0.0, 0.0, 1.0) atol = 1e-15
    s = discrete_sky(Idir = 1.0, Idif = 0.0, theta_dir = 60.0, phi_dir = 90.0,
        alpha = 180.0)
    @test sector_directions(s)[1] ≈ SVector(sind(60.0) * cosd(90.0),
        sind(60.0) * sind(90.0), cosd(60.0)) atol = 1e-12

    # ArchimedSky with diffuse fraction 1 is the standard overcast sky
    for dome in (turtle(46), turtle(406))
        a = discrete_sky(Idir = 0.0, Idif = 1.0, dome_method = dome,
            sky_model = ArchimedSky(diffuse_fraction = 1.0))
        b = discrete_sky(Idir = 0.0, Idif = 1.0, dome_method = dome,
            sky_model = StandardSky)
        @test first.(sector_irradiance(a)) ≈ first.(sector_irradiance(b)) rtol = 1e-12
    end
    a = discrete_sky(Idir = 0.0, Idif = 1.0,
        sky_model = ArchimedSky(diffuse_fraction = 1.0))
    b = discrete_sky(Idir = 0.0, Idif = 1.0, sky_model = StandardSky)
    @test first.(sector_irradiance(a)) ≈ first.(sector_irradiance(b)) rtol = 1e-6

    # ArchimedSky given as a type uses the diffuse fraction of each waveband
    for dome in (turtle(46), equal_solid_angles)
        s = discrete_sky(Idir = (0.6, 0.1), Idif = (0.4, 0.3), theta_dir = 40.0,
            phi_dir = 10.0, sky_model = ArchimedSky, dome_method = dome)
        for (b, f) in ((1, 0.4), (2, 0.75))
            m = ArchimedSky(theta_sun = 40.0, phi_sun = 10.0, diffuse_fraction = f)
            sb = discrete_sky(Idir = 1.0, Idif = 1.0, theta_dir = 40.0, phi_dir = 10.0,
                sky_model = m, dome_method = dome)
            n = length(s) - 1
            Is = getindex.(sector_irradiance(s)[1:n], b)
            Isb = first.(sector_irradiance(sb)[1:n]) .* (b == 1 ? 0.4 : 0.3)
            @test Is ≈ Isb rtol = 1e-12
        end
    end

    # Zenith/azimuth domes: weights add up to 1 and the irradiance to Idif
    for dome in (equal_solid_angles, equal_angle_intervals)
        for model in (UniformSky, StandardSky, ArchimedSky)
            s = discrete_sky(Idir = 0.5, Idif = 0.5, theta_dir = 20.0, sky_model = model,
                dome_method = dome, ntheta = 5, nphi = 8)
            @test length(s) == 41
            @test dome_name(s) == nameof(dome)
            @test sum(sector_weights(s)) ≈ 1.0
            @test sum(sector_irradiance(s)[1:40])[1] ≈ 0.5
        end
    end

    # Errors
    @test_throws ArgumentError discrete_sky(Idir = 0.0, Idif = 0.0)
    @test_throws ArgumentError discrete_sky(Idir = (1.0, 1.0), Idif = (1.0, 1.0, 1.0))
    @test_throws ArgumentError discrete_sky(dome_method = turtle(46), alpha_soil = 10.0)
    @test_throws ArgumentError discrete_sky(ntheta = 0)
    @test_throws ArgumentError ArchimedSky(diffuse_fraction = 1.5)

    # Accessors
    s = discrete_sky(alpha = 30.0, alpha_soil = 5.0, beta_soil = 90.0)
    @test x_azimuth(s) == 30.0
    @test soil_slope(s) == (alpha_soil = 5.0, beta_soil = 90.0)
    @test sprint(show, s) ==
          "DiscreteSky with 108 sky sector(s) (equal_solid_angles), 1 sun sector(s) and " *
          "1 waveband(s)"
end

@testset "Named wavebands" begin
    dome = turtle(16)
    direct = (PAR = 200.0, NIR = 250.0)
    diffuse = (NIR = 60.0, PAR = 50.0)
    for model in (ArchimedSky, UniformSky, StandardSky)
        plain = discrete_sky(Idir = (200.0, 250.0), Idif = (50.0, 60.0),
            sky_model = model, dome_method = dome)
        named = discrete_sky(Idir = direct, Idif = diffuse,
            sky_model = model, dome_method = dome)
        @test waveband_names(plain) === nothing
        @test waveband_names(named) == (:PAR, :NIR)
        @test sector_irradiance(named) == sector_irradiance(plain)
        @test sector_directions(named) == sector_directions(plain)
        @test sector_weights(named) == sector_weights(plain)
        @test sector_kinds(named) == sector_kinds(plain)
    end
    diffuse_only = discrete_sky(Idir = 0.0, Idif = diffuse, dome_method = dome)
    @test waveband_names(diffuse_only) == (:NIR, :PAR)
    @test sum(sector_irradiance(diffuse_only)) ≈ SVector(60.0, 50.0)
    zero_direct = discrete_sky(Idir = (PAR = 0, NIR = 0), Idif = diffuse, dome_method = dome)
    @test waveband_names(zero_direct) == (:PAR, :NIR)
    @test sum(sector_irradiance(zero_direct)) ≈ SVector(50.0, 60.0)
    # Names are arbitrary and each band retains its own numerical scale.
    custom = discrete_sky(Idir = (red = 800.0, blue = 6.0), Idif = (blue = 4.0, red = 200.0),
        dome_method = dome)
    @test waveband_names(custom) == (:red, :blue)
    @test sum(sector_irradiance(custom)) ≈ SVector(1000.0, 10.0)
    @test waveband_names(discrete_sky(Idir = 0.5, Idif = 0.5)) === nothing
    sun = discrete_sky(Idir = (PAR = 80.0,), Idif = 0.0)
    @test waveband_names(sun) == (:PAR,)
    @test only(sector_irradiance(sun)) == SVector(80.0)
    @test_throws ArgumentError discrete_sky(Idir = direct, Idif = (NIR = 0.0, UV = 3.0))
    @test_throws ArgumentError discrete_sky(Idir = direct, Idif = (3.0, 5.0))
    @test_throws ArgumentError discrete_sky(Idir = 1.0, Idif = diffuse)
    @test_throws ArgumentError discrete_sky(Idir = (;), Idif = 0.0)

    fields = ntuple(i -> getfield(diffuse_only, i), 10)
    for ctor in (DiscreteSky, DiscreteSky{2})
        restored = ctor(fields...)
        @test sector_irradiance(restored) == sector_irradiance(diffuse_only)
        @test waveband_names(restored) === nothing
    end
end
