#=
    Frozen copy of `sky` and its helpers from SkyDomes 1.0.2 (master, 8266bc1), used to
check that the refactored `sky` returns exactly the same light sources.
=#
module LegacySky

import SkyDomes: SkyDome, StandardSky, CIE, equal_solid_angles, radiosity,
    convert_svector
import PlantRayTracer: DirectionalSource, AccMesh, AABB, center
import PlantGeomPrimitives: Vec

function legacy_sources(sky::SkyDome, box, nrays; α = 180.0, alpha_soil = 0.0, beta_soil = 180.0)
    # Determine the zenith and azimuth angle of each sector
    θₗ = convert(Vector{Float64}, getproperty.(sky.sectors, :θₗ))
    θᵤ = convert(Vector{Float64}, getproperty.(sky.sectors, :θᵤ))
    Φₗ = convert(Vector{Float64}, getproperty.(sky.sectors, :Φₗ))
    Φᵤ = convert(Vector{Float64}, getproperty.(sky.sectors, :Φᵤ))
    θ = (θₗ .+ θᵤ) ./ 2
    Φ = (Φₗ .+ Φᵤ) ./ 2
    # Distribute the total number of rays across the sources
    nraysi = Int.(round.(nrays / length(θₗ)))
    # Create an array of directional sources
    [DirectionalSource(box, θ = θ[i], Φ = Φ[i], α = α, alpha_soil = alpha_soil,
        beta_soil = beta_soil, radiosity = sky.I[i], nrays = nraysi) for i in eachindex(θ)]
end

#This function creates a sky dome of diffuse irradiance for a given mesh, using
# different models of angular distribution (sky_model) and methods of
# discretization (dome_method). It returns a vector of directional sources as
# required by the ray tracer in VPL.
function sky_dome(box; Idif = 1.0, nrays_dif = 1_000,
    sky_model = StandardSky, dome_method = equal_solid_angles, ntheta = 9,
    nphi = 12, α = 180.0, alpha_soil = 0.0, beta_soil = 180.0, kwargs...)
    # Generate the angular distribution of irradiance according to different methods
    if sky_model == CIE
        sky_distro = CIE(kwargs...)
    else
        sky_distro = sky_model()
    end
    # Discretization method
    dome_mesh = dome_method(ntheta, nphi)
    # Generate the sky sectors and their radiosity
    skydome = radiosity(sky_distro, dome_mesh, Idif)
    # Convert the sky dome into a vector of DirectionalSources
    sources = legacy_sources(skydome, box, nrays_dif; α = α,
        alpha_soil = alpha_soil, beta_soil = beta_soil)
    return sources
end

function legacy_sky(mesh::AccMesh;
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
    # Ensure valid inputs
    any(Idir .< 0.0) && @warn "Idir should be non-negative. Proceed at your own risk."
    any(Idif .< 0.0) && @warn "Idif should be non-negative. Proceed at your own risk."
    mesh.grid.nleaves <= 1 && @warn "The scene should include clones in the x and y directions when using Sky domes. Proceed at your own risk."
    # To avoid multiple repetitions
    has_diffuse = false
    has_direct = false
    # Use the correct box to account for overlap in the grid cloner
    box_orig = mesh.acc.gbox
    c        = center(box_orig)
    boxmin   = Vec(c[1] - mesh.grid.dx/2, c[2] - mesh.grid.dy/2, box_orig.min[3])
    boxmax   = Vec(c[1] + mesh.grid.dx/2, c[2] + mesh.grid.dy/2, box_orig.max[3])
    box      = AABB(boxmin, boxmax)
    # Generation dome with diffuse solar radiation
    if any(Idif .> 0.0)
        @assert ntheta > 0
        @assert nphi > 0
        sources = sky_dome(box, Idif = convert_svector(Idif), nrays_dif = nrays_dif,
            sky_model = sky_model, dome_method = dome_method,
            ntheta = ntheta, nphi = nphi, α = α, alpha_soil = alpha_soil,
            beta_soil = beta_soil, kwargs...)
        has_diffuse = true
    end
    # Generate directional source for direct solar radiation
    if any(Idir .> 0.0)
        source = DirectionalSource(box, θ = theta_dir, Φ = phi_dir, α = α,
                                   alpha_soil = alpha_soil, beta_soil = beta_soil,
                                   radiosity = convert_svector(Idir), nrays = nrays_dir)
        has_direct = true
        has_diffuse && push!(sources, source)
    end
    # Assemble the full set of sources
    if has_diffuse
        result = sources
    elseif has_direct
        result = [source]
    else
        error("Attempt to create a sky with Idir = Idif = 0")
    end
    # Remove sources that fall below the soil horizon and cannot reach the surface.
    # The soil is the XY plane (normal = (0,0,1)); the slope angles tilt the incoming
    # directions. A source reaches the soil only when its ray travels downward.
    reaches(s) = s.angle.dir[3] < 0
    kept = filter(reaches, result)
    n_removed = length(result) - length(kept)
    warn_slope && n_removed > 0 && @warn "$(n_removed) light source(s) removed because they fall below the horizon of the sloped soil (alpha_soil = $alpha_soil, beta_soil = $beta_soil) and cannot reach the surface. Pass warn_slope = false to silence."
    isempty(kept) && error("All light sources fall below the soil horizon; no radiation reaches the surface.")
    return kept
end

end
