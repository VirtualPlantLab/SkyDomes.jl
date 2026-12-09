module SkyDomesPlantRayTracerExt

import SkyDomes
import SkyDomes: DiscreteSky, CIE, StandardSky, equal_solid_angles, discrete_sky,
    sector_directions, sector_zeniths, sector_azimuths, sector_irradiance, sector_kinds,
    dome_name, x_azimuth, soil_slope
import PlantRayTracer: DirectionalSource, Source, FixedSource, AccMesh, AABB, center
import PlantGeomPrimitives: Mesh, Vec

function SkyDomes.sky(mesh::Mesh; kwargs...)
    @error "Sky dome can only be used with a grid cloner. Please run the `accelerate` " *
           "function on the mesh and make sure a grid cloner is created."
end

function SkyDomes.sky(mesh::AccMesh;
    # Inputs for direct solar radiation
    Idir = 0.77,
    nrays_dir = 100_000,
    theta_dir = 0.0,
    phi_dir = 0.0,
    # Inputs for diffuse solar radiation
    Idif = 0.23,
    nrays_dif = 1_000_000,
    sky_model = StandardSky,
    dome_method = equal_solid_angles,
    ntheta = 9,
    nphi = 12,
    # Orientation of the local coordinate system and (possibly sloped) soil
    α = 180.0,
    alpha_soil = 0.0,
    beta_soil = 180.0,
    warn_slope = true,
    kwargs...)
    model = sky_model === CIE && !isempty(kwargs) ? CIE(; kwargs...) : sky_model
    dsky = discrete_sky(Idir = Idir, theta_dir = theta_dir, phi_dir = phi_dir, Idif = Idif,
        sky_model = model, dome_method = dome_method, ntheta = ntheta, nphi = nphi,
        alpha = α, alpha_soil = alpha_soil, beta_soil = beta_soil)
    return DirectionalSource(dsky, mesh; nrays_dir = nrays_dir, nrays_dif = nrays_dif,
        warn_slope = warn_slope)
end

"""
    DirectionalSource(sky::DiscreteSky, mesh::AccMesh; nrays_dir = 100_000,
                      nrays_dif = 1_000_000, warn_slope = true)

Convert a [`DiscreteSky`](@ref) into a vector of directional light sources for ray
tracing `mesh` (which must be accelerated with a grid cloner). The sun sector gets
`nrays_dir` rays and the `nrays_dif` rays are shared equally among the diffuse sectors.
Sectors whose rays fall below the horizon of a sloped soil are removed, with a warning
unless `warn_slope = false`.
"""
function DirectionalSource(sky::DiscreteSky, mesh::AccMesh; nrays_dir = 100_000,
    nrays_dif = 1_000_000, warn_slope = true)
    mesh.grid.nleaves <= 1 &&
        @warn "The scene should include clones in the x and y directions when using " *
              "Sky domes. Proceed at your own risk."
    # Use the correct box to account for overlap in the grid cloner
    box_orig = mesh.acc.gbox
    c = center(box_orig)
    boxmin = Vec(c[1] - mesh.grid.dx / 2, c[2] - mesh.grid.dy / 2, box_orig.min[3])
    boxmax = Vec(c[1] + mesh.grid.dx / 2, c[2] + mesh.grid.dy / 2, box_orig.max[3])
    box = AABB(boxmin, boxmax)
    # Distribute the rays for diffuse radiation across the diffuse sectors
    kinds = sector_kinds(sky)
    ndif = count(==(:sky), kinds)
    nrays_sector = ndif > 0 ? Int(round(nrays_dif / ndif)) : 0
    result = [_directional_source(sky, i, box, kinds[i] == :sun ? nrays_dir : nrays_sector)
              for i in eachindex(kinds)]
    # Remove sources that fall below the soil horizon and cannot reach the surface.
    # The soil is the XY plane (normal = (0,0,1)); the slope angles tilt the incoming
    # directions. A source reaches the soil only when its ray travels downward.
    reaches(s) = s.angle.dir[3] < 0
    kept = filter(reaches, result)
    n_removed = length(result) - length(kept)
    slope = soil_slope(sky)
    warn_slope && n_removed > 0 &&
        @warn "$(n_removed) light source(s) removed because they fall below the horizon " *
              "of the sloped soil (alpha_soil = $(slope.alpha_soil), beta_soil = " *
              "$(slope.beta_soil)) and cannot reach the surface. Pass warn_slope = false " *
              "to silence."
    isempty(kept) && error("All light sources fall below the soil horizon; no radiation " *
          "reaches the surface.")
    return kept
end

# Directional source for one sector of a DiscreteSky. Sectors defined by angles use the
# angles (so that the sources equal those of earlier SkyDomes versions bit for bit);
# turtle sectors use their direction.
function _directional_source(sky::DiscreteSky, i, box, nrays)
    I = sector_irradiance(sky)[i]
    slope = soil_slope(sky)
    source = DirectionalSource(box, θ = sector_zeniths(sky)[i],
        Φ = sector_azimuths(sky)[i], α = x_azimuth(sky), alpha_soil = slope.alpha_soil,
        beta_soil = slope.beta_soil, radiosity = I, nrays = nrays)
    if dome_name(sky) === :turtle && sector_kinds(sky)[i] == :sky
        u = sector_directions(sky)[i]
        source = Source(source.geom, FixedSource(Vec(-u[1], -u[2], -u[3])), source.power,
            source.nrays)
    end
    return source
end

end
