### This file contains public API ###
# ArchimedSky
# DiscreteSky
# discrete_sky
# dome_name
# sector_azimuths
# sector_directions
# sector_irradiance
# sector_kinds
# sector_weights
# sector_zeniths
# soil_slope
# waveband_names
# x_azimuth

################################################################################
############################# Directions in the scene ##########################
################################################################################

# Rotations about the Z and Y axes (angles in degrees), as in PlantGeomPrimitives
_rotz(v, a) = SVector(cosd(a) * v[1] - sind(a) * v[2], sind(a) * v[1] + cosd(a) * v[2],
    v[3])
_roty(v, a) = SVector(cosd(a) * v[1] + sind(a) * v[3], v[2],
    -sind(a) * v[1] + cosd(a) * v[3])

#=
    Unit vector pointing to the sky for a zenith angle θ and azimuth Φ, in scene
coordinates, given the azimuth of the X axis (α) and the soil slope (alpha_soil,
beta_soil). All angles in degrees. Same rotation as PlantRayTracer's FixedSource, whose
ray direction is the opposite of this vector.
=#
function _sky_direction(θ, Φ, α, alpha_soil, beta_soil)
    v = SVector(-sind(θ), 0.0, cosd(θ))
    v = _rotz(v, beta_soil - 180.0 - Φ)
    v = _roty(v, -alpha_soil)
    v = _rotz(v, α - beta_soil)
    return v
end

# Zenith and azimuth angles (degrees) of a scene direction over a horizontal soil
function _sky_angles(u, α)
    θ = acosd(clamp(u[3] / norm(u), -1.0, 1.0))
    Φ = mod(α - atand(u[2], u[1]), 360.0)
    return θ, Φ
end

################################################################################
########################### ArchimedLight sky model ############################
################################################################################

"""
    ArchimedSky(; theta_sun = 0.0, phi_sun = 0.0, diffuse_fraction = 1.0)

Angular distribution of diffuse radiance used by ArchimedLight and ARCHIMED: a mix of the
standard overcast sky and a clear sky, weighted by the diffuse fraction of global
radiation (`diffuse_fraction`) and centred on the sun position (`theta_sun` and
`phi_sun`, zenith and azimuth angles in degrees, same conventions as `theta_dir` and
`phi_dir` in [`discrete_sky`](@ref)).

When the type `ArchimedSky` (rather than an instance) is passed as `sky_model` to
[`discrete_sky`](@ref) or [`sky`](@ref), the sun position is taken from `theta_dir` and
`phi_dir`, and the diffuse fraction of each waveband from `Idif / (Idir + Idif)`.

## Examples
```jldoctest
julia> model = ArchimedSky(theta_sun = 30.0, phi_sun = 90.0, diffuse_fraction = 0.3);
```
"""
struct ArchimedSky <: RadianceDistribution
    theta_sun::Float64
    phi_sun::Float64
    diffuse_fraction::Float64
end

function ArchimedSky(; theta_sun = 0.0, phi_sun = 0.0, diffuse_fraction = 1.0)
    0.0 <= diffuse_fraction <= 1.0 ||
        throw(ArgumentError("diffuse_fraction must be between 0 and 1."))
    return ArchimedSky(theta_sun, phi_sun, diffuse_fraction)
end

#=
    Relative radiance of the ArchimedLight sky, projected on the horizontal plane
(i.e., including the cosine of the zenith angle), for a sky direction `dir_up` and a sun
direction `sun_up` (unit vectors in the same frame). Ported from ArchimedLight.jl
(src/turtle.jl, v0.3.0, `_diffuse_raw_weight_java_like` and helpers), MIT licence,
Copyright (c) 2025 Rémi Vezy and contributors. Note that the mixing coefficient uses the
elevation of the sky direction, as in ARCHIMED.
=#
function _soc_fraction(diffuse_fraction, elevation_rad)
    elevation_rad <= 0.0 && return 0.5
    sin_elev = sin(elevation_rad)
    r_clear = 0.847 - (1.61 * sin_elev) + (1.04 * sin_elev * sin_elev)
    return max((diffuse_fraction - r_clear) / (1.0 - r_clear), 0.0)
end

_brightness_soc(elevation_rad) = (1.0 + 2.0 * sin(elevation_rad)) / 3.0

function _brightness_clear(dir_up, sun_up)
    cos_sun_zen = cos(acos(clamp(sun_up[3], -1.0, 1.0)))
    sin_elevation = sin(asin(clamp(dir_up[3], -1.0, 1.0)))
    sin_elevation <= 0.0 && return 0.0
    angle = acos(clamp(dot(sun_up, dir_up), -1.0, 1.0))
    cos_angle = cos(angle)
    brightness = 0.91 + 10.0 * exp(-3.0 * angle)
    brightness += 0.45 * (cos_angle * cos_angle)
    brightness *= 1.0 - exp(-0.32 / sin_elevation)
    denom = 0.91 + (10.0 * exp(-3.0 * acos(clamp(sun_up[3], -1.0, 1.0)))) +
            (0.45 * cos_sun_zen * cos_sun_zen)
    brightness /= max(denom, eps(Float64))
    brightness /= 0.27385
    return brightness
end

function _archimed_horizontal_radiance(diffuse_fraction, dir_up, sun_up)
    elev = asin(clamp(dir_up[3], -1.0, 1.0))
    coeff_soc = _soc_fraction(diffuse_fraction, elev)
    coeff_clear = 1.0 - coeff_soc
    b = coeff_soc * _brightness_soc(elev) + coeff_clear * _brightness_clear(dir_up, sun_up)
    return b * max(dir_up[3], 0.0)
end

# Unit vector of zenith θ and azimuth Φ in a frame with azimuth measured from the X axis
_unit_vector(θ, Φ) = SVector(sind(θ) * cosd(Φ), sind(θ) * sind(Φ), cosd(θ))

"""
    radiosity(m::ArchimedSky, sky::SkySectors, Idif::SVector{nw, Float64}; rtol, atol,
              maxevals)

Calculate the radiosity of each section of `sky` on the horizontal plane given diffuse
irradiance on the horizontal plane (`Idif` with `nw` wavebands) assuming the ArchimedLight
sky model. The radiance is integrated numerically over each section (`rtol`, `atol` and
`maxevals` control the numerical integration).
"""
function radiosity(m::ArchimedSky, sky::SkySectors,
    Idif::SVector{nw, Float64} = SVector{1, Float64}(1.0);
    rtol = sqrt(eps(Float64)), atol = 0.0, maxevals = typemax(Int)) where {nw}
    sun_up = _unit_vector(m.theta_sun, m.phi_sun)
    f(x) = _archimed_horizontal_radiance(m.diffuse_fraction, _unit_vector(x[1], x[2]),
        sun_up) * sind(x[1])
    raw = [hcubature(f, (s.θₗ, s.Φₗ), (s.θᵤ, s.Φᵤ); rtol = rtol, atol = atol,
               maxevals = maxevals)[1] for s in sky]
    total = sum(raw)
    I = SVector{nw, Float64}[SVector{nw, Float64}(r / total * Idif[i] for i in 1:nw)
                             for r in raw]
    return SkyDome(sky, I)
end

################################################################################
######################## Irradiance of turtle sectors ##########################
################################################################################

#=
    Relative radiance projected on the horizontal plane for a turtle direction `u`
(scene coordinates) with geographic angles θ and Φ. `sun_up` is the sun direction in scene
coordinates (only used by ArchimedSky).
=#
_turtle_radiance(::UniformSky, u, θ, Φ, sun_up) = max(u[3], 0.0)
function _turtle_radiance(::StandardSky, u, θ, Φ, sun_up)
    return (1.0 + 2.0 * u[3]) / 3.0 * max(u[3], 0.0)
end
_turtle_radiance(m::CIE, u, θ, Φ, sun_up) = radiance(m, θ, Φ) * max(u[3], 0.0)
function _turtle_radiance(m::ArchimedSky, u, θ, Φ, sun_up)
    return _archimed_horizontal_radiance(m.diffuse_fraction, u, sun_up)
end

#=
    Diffuse irradiance on the horizontal plane of each direction of a turtle dome: the
radiance in that direction × cos θ × weight, normalised to Idif (as ArchimedLight does).
=#
function _turtle_irradiance(m::RadianceDistribution, dome::TurtleDome,
    Idif::SVector{nw, Float64}, α) where {nw}
    w = 1.0 / length(dome)
    sun_up = m isa ArchimedSky ?
             _sky_direction(m.theta_sun, m.phi_sun, α, 0.0, 180.0) : SVector(0.0, 0.0, 1.0)
    raw = map(dome.directions) do u
        θ, Φ = _sky_angles(u, α)
        return _turtle_radiance(m, u, θ, Φ, sun_up) * w
    end
    total = sum(raw)
    return SVector{nw, Float64}[SVector{nw, Float64}(r / total * Idif[i] for i in 1:nw)
                                for r in raw]
end

################################################################################
############################### DiscreteSky ####################################
################################################################################

"""
    DiscreteSky

Engine-neutral description of a sky discretised into sectors, as created by
[`discrete_sky`](@ref). Each sector has a direction pointing to the sky (scene
coordinates, Z up), its zenith and azimuth angles, a weight (solid angle as a fraction of
the hemisphere; 0 for the sun), the irradiance on the horizontal plane for each waveband,
and a kind (`:sky` or `:sun`). Diffuse sectors come first and the sun, if any, last.

Use the accessors [`sector_directions`](@ref), [`sector_zeniths`](@ref),
[`sector_azimuths`](@ref), [`sector_weights`](@ref), [`sector_irradiance`](@ref),
[`sector_kinds`](@ref), [`waveband_names`](@ref), [`dome_name`](@ref), [`x_azimuth`](@ref)
and [`soil_slope`](@ref) to read it. With PlantRayTracer loaded, `DirectionalSource(sky,
acc_mesh)` converts it into light sources for ray tracing.
"""
struct DiscreteSky{nw}
    directions::Vector{SVector{3, Float64}}
    zeniths::Vector{Float64}
    azimuths::Vector{Float64}
    weights::Vector{Float64}
    irradiance::Vector{SVector{nw, Float64}}
    kinds::Vector{Symbol}
    dome::Symbol
    alpha::Float64
    alpha_soil::Float64
    beta_soil::Float64
    names::Union{Nothing, NTuple{nw, Symbol}}
end

# Preserve the positional constructors for unlabelled skies.
function DiscreteSky{nw}(directions, zeniths, azimuths, weights, irradiance, kinds,
    dome, alpha, alpha_soil, beta_soil) where {nw}
    return DiscreteSky{nw}(directions, zeniths, azimuths, weights, irradiance, kinds,
        dome, alpha, alpha_soil, beta_soil, nothing)
end

function DiscreteSky(directions, zeniths, azimuths, weights,
    irradiance::Vector{SVector{nw, Float64}}, kinds, dome, alpha, alpha_soil,
    beta_soil) where {nw}
    return DiscreteSky{nw}(directions, zeniths, azimuths, weights, irradiance, kinds,
        dome, alpha, alpha_soil, beta_soil)
end

length(s::DiscreteSky) = length(s.kinds)

function Base.show(io::IO, s::DiscreteSky{nw}) where {nw}
    nsky = count(==(:sky), s.kinds)
    nsun = count(==(:sun), s.kinds)
    print(io, "DiscreteSky with $nsky sky sector(s) ($(s.dome)), $nsun sun sector(s) and ",
        "$nw waveband(s)")
    return nothing
end

"""
    sector_directions(sky::DiscreteSky)

Unit vectors pointing from the scene to each sector of `sky`, in scene coordinates.
"""
sector_directions(s::DiscreteSky) = s.directions

"""
    sector_zeniths(sky::DiscreteSky)

Zenith angle (degrees) of each sector of `sky`: the midpoint of the zenith range of a
zenith/azimuth sector, the angle of the direction of a turtle sector, or `theta_dir` for
the sun.
"""
sector_zeniths(s::DiscreteSky) = s.zeniths

"""
    sector_azimuths(sky::DiscreteSky)

Azimuth angle (degrees) of each sector of `sky`, with the same conventions as
[`sector_zeniths`](@ref) and `phi_dir`.
"""
sector_azimuths(s::DiscreteSky) = s.azimuths

"""
    sector_weights(sky::DiscreteSky)

Solid angle of each sector of `sky` as a fraction of the hemisphere (0 for the sun). The
weights of the diffuse sectors add up to 1.
"""
sector_weights(s::DiscreteSky) = s.weights

"""
    sector_irradiance(sky::DiscreteSky)

Irradiance on the horizontal plane of each sector of `sky`, as one `SVector` per sector
with one value per waveband.
"""
sector_irradiance(s::DiscreteSky) = s.irradiance

"""
    waveband_names(sky::DiscreteSky)

Waveband names in the order used by [`sector_irradiance`](@ref), or `nothing` for
a sky constructed from unlabelled inputs.
"""
waveband_names(s::DiscreteSky) = s.names

"""
    sector_kinds(sky::DiscreteSky)

Kind of each sector of `sky`: `:sky` for diffuse sectors and `:sun` for direct radiation.
"""
sector_kinds(s::DiscreteSky) = s.kinds

"""
    dome_name(sky::DiscreteSky)

Name of the method used to discretise the diffuse sky: `:turtle`, `:equal_solid_angles`,
`:equal_angle_intervals`, or the name of a user-defined discretisation function.
"""
dome_name(s::DiscreteSky) = s.dome

"""
    x_azimuth(sky::DiscreteSky)

Azimuth (degrees) of the X axis of the scene used to orient `sky` (the `alpha` argument
of [`discrete_sky`](@ref)).
"""
x_azimuth(s::DiscreteSky) = s.alpha

"""
    soil_slope(sky::DiscreteSky)

Inclination and azimuth (degrees) of the soil slope used to create `sky`, as a named
tuple `(alpha_soil, beta_soil)`.
"""
soil_slope(s::DiscreteSky) = (alpha_soil = s.alpha_soil, beta_soil = s.beta_soil)

# Sky model instance from a type or an instance
_sky_model(m::RadianceDistribution) = m
_sky_model(::Type{T}) where {T <: RadianceDistribution} = T()

# Name of the dome discretisation method
_dome_name(::TurtleDome) = :turtle
_dome_name(f::Function) = nameof(f)

# Weight of a zenith/azimuth sector as a fraction of the hemisphere
_sector_weight(s) = (s.Φᵤ - s.Φₗ) / 360.0 * (cosd(s.θₗ) - cosd(s.θᵤ))

# Irradiance of diffuse sectors for any sky model (zenith/azimuth or turtle domes)
_diffuse_irradiance(m, dome::SkySectors, Idif, α) = radiosity(m, dome, Idif).I
_diffuse_irradiance(m, dome::TurtleDome, Idif, α) = _turtle_irradiance(m, dome, Idif, α)

# ArchimedSky given as a type: one sky model per waveband, from its diffuse fraction
function _diffuse_irradiance(::Type{ArchimedSky}, dome, Idif::SVector{nw, Float64}, α,
    Idir, theta_dir, phi_dir) where {nw}
    bands = map(1:nw) do i
        Idir_i = length(Idir) == nw ? Idir[i] : 0.0
        total = Idir_i + Idif[i]
        f = total > 0.0 ? clamp(Idif[i] / total, 0.0, 1.0) : 1.0
        m = ArchimedSky(theta_sun = theta_dir, phi_sun = phi_dir, diffuse_fraction = f)
        return _diffuse_irradiance(m, dome, SVector{1, Float64}(Idif[i]), α)
    end
    return SVector{nw, Float64}[SVector{nw, Float64}(bands[i][k][1] for i in 1:nw)
                                for k in eachindex(bands[1])]
end
function _diffuse_irradiance(model, dome, Idif, α, Idir, theta_dir, phi_dir)
    return _diffuse_irradiance(_sky_model(model), dome, Idif, α)
end

# Use a single order for both components, then run the ordinary tuple calculation.
function _wavebands(Idir, Idif)
    if !(Idir isa NamedTuple || Idif isa NamedTuple)
        return Idir, Idif, nothing
    end
    names = Idir isa NamedTuple ? keys(Idir) : keys(Idif)
    isempty(names) && throw(ArgumentError("Supply at least one waveband."))
    function unpack(x)
        x isa Number && iszero(x) && return x
        x isa NamedTuple && length(x) == length(names) &&
            all(name -> haskey(x, name), names) ||
            throw(ArgumentError("Expected the same waveband names in Idir and Idif."))
        return map(name -> x[name], names)
    end
    return unpack(Idir), unpack(Idif), names
end

"""
    discrete_sky(; Idir = 0.77, theta_dir = 0.0, phi_dir = 0.0, Idif = 0.23,
                   sky_model = StandardSky, dome_method = equal_solid_angles,
                   ntheta = 9, nphi = 12, alpha = 180.0, alpha_soil = 0.0,
                   beta_soil = 180.0)

Discretise the sky into sectors of diffuse radiation plus one sector for direct solar
radiation, without reference to any scene or light model. The result is a
[`DiscreteSky`](@ref) that can be converted into light sources for PlantRayTracer
(`DirectionalSource(sky, acc_mesh)`) or into the sky of another light model.

# Arguments
- `Idir`: Direct solar radiation on the horizontal plane (a scalar, tuple or named tuple
  with one value per waveband).
- `theta_dir`: Zenith angle of the sun (degrees).
- `phi_dir`: Azimuth angle of the sun (degrees).
- `Idif`: Diffuse solar radiation on the horizontal plane (a scalar, tuple or named tuple).
- `sky_model`: Angular distribution of diffuse radiance: `StandardSky`, `UniformSky`,
  `CIE`, `ArchimedSky`, or an instance such as `CIE(type = 12, θₛ = 30.0)`.
- `dome_method`: Discretisation of the hemisphere: `equal_solid_angles`,
  `equal_angle_intervals` (both use `ntheta` and `nphi`) or `turtle(n)`.
- `ntheta`, `nphi`: Number of zenith rings and of sectors per ring (ignored by `turtle`).
- `alpha`: Azimuth of the scene X axis (degrees).
- `alpha_soil`: Inclination of the soil slope (degrees; 0 = horizontal). Turtle domes
  require 0.
- `beta_soil`: Azimuth of the slope normal (degrees).

Sectors are kept even when they fall below the horizon of a sloped soil; PlantRayTracer
drops them when creating light sources. The sun sector is created when any value of
`Idir` is positive and the diffuse sectors when any value of `Idif` is positive.

Use named tuples for `Idir` and `Idif` to preserve waveband names. Both inputs
must have the same names. The order follows `Idir`, or `Idif` if `Idir` is a scalar zero.
Either input may be a scalar zero when that component is absent. Use the same
unit for the direct and diffuse components of each band. Sector irradiances
retain the input unit for that band.

## Examples
```jldoctest
julia> named = discrete_sky(Idir = (PAR = 200.0, NIR = 250.0),
           Idif = (PAR = 50.0, NIR = 60.0), dome_method = turtle(46));

julia> waveband_names(named)
(:PAR, :NIR)

julia> sky = discrete_sky(Idir = 0.6, Idif = 0.4, theta_dir = 30.0,
                          dome_method = turtle(46));

julia> length(sky)
47
```
"""
function discrete_sky(; Idir = 0.77, theta_dir = 0.0, phi_dir = 0.0, Idif = 0.23,
    sky_model = StandardSky, dome_method = equal_solid_angles, ntheta = 9, nphi = 12,
    alpha = 180.0, alpha_soil = 0.0, beta_soil = 180.0)
    Idir, Idif, names = _wavebands(Idir, Idif)
    # Ensure valid inputs
    any(Idir .< 0.0) && @warn "Idir should be non-negative. Proceed at your own risk."
    any(Idif .< 0.0) && @warn "Idif should be non-negative. Proceed at your own risk."
    has_diffuse = any(Idif .> 0.0)
    has_direct = any(Idir .> 0.0)
    !has_diffuse && !has_direct &&
        throw(ArgumentError("Attempt to create a sky with Idir = Idif = 0"))
    Idif_v = convert_svector(Idif)
    Idir_v = convert_svector(Idir)
    has_diffuse && has_direct && length(Idif_v) != length(Idir_v) &&
        throw(ArgumentError("Idir and Idif must have the same number of wavebands."))
    nw = has_diffuse ? length(Idif_v) : length(Idir_v)
    dome = _dome_name(dome_method)
    dome_method isa TurtleDome && alpha_soil != 0 &&
        throw(ArgumentError("Turtle domes require a horizontal soil (alpha_soil = 0)."))
    # Diffuse sectors
    directions = SVector{3, Float64}[]
    zeniths = Float64[]
    azimuths = Float64[]
    weights = Float64[]
    irradiance = SVector{nw, Float64}[]
    kinds = Symbol[]
    if has_diffuse
        if dome_method isa TurtleDome
            sectors = dome_method
            for u in dome_method.directions
                θ, Φ = _sky_angles(u, alpha)
                push!(directions, u)
                push!(zeniths, θ)
                push!(azimuths, Φ)
                push!(weights, 1.0 / length(dome_method))
            end
        else
            (ntheta > 0 && nphi > 0) ||
                throw(ArgumentError("ntheta and nphi must be positive."))
            sectors = dome_method(ntheta, nphi)
            for s in sectors
                θ = (convert(Float64, s.θₗ) + convert(Float64, s.θᵤ)) / 2
                Φ = (convert(Float64, s.Φₗ) + convert(Float64, s.Φᵤ)) / 2
                push!(directions, _sky_direction(θ, Φ, alpha, alpha_soil, beta_soil))
                push!(zeniths, θ)
                push!(azimuths, Φ)
                push!(weights, _sector_weight(s))
            end
        end
        append!(irradiance, _diffuse_irradiance(sky_model, sectors, Idif_v, alpha,
            Idir_v, theta_dir, phi_dir))
        append!(kinds, fill(:sky, length(directions)))
    end
    # Sun sector (last)
    if has_direct
        push!(directions, _sky_direction(theta_dir, phi_dir, alpha, alpha_soil, beta_soil))
        push!(zeniths, theta_dir)
        push!(azimuths, phi_dir)
        push!(weights, 0.0)
        push!(irradiance, Idir_v)
        push!(kinds, :sun)
    end
    return DiscreteSky{nw}(directions, zeniths, azimuths, weights, irradiance, kinds, dome,
        alpha, alpha_soil, beta_soil, names)
end
