# SkyDomes release notes

We started keeping track of changes in the `NEWS.md` file after version 0.1.10.

# Unreleased

* `discrete_sky` accepts named tuples for direct and diffuse irradiance.
  `waveband_names(sky)` gives the order used by `sector_irradiance(sky)`.
  Existing scalar and tuple inputs keep their original behaviour.

# SkyDomes 1.1.0 (2026-12-09)

* New `discrete_sky` and `DiscreteSky`: an engine-neutral sky with one row per sector
  (direction, zenith and azimuth angles, weight, irradiance per waveband, kind), with
  accessors `sector_directions`, `sector_zeniths`, `sector_azimuths`, `sector_weights`,
  `sector_irradiance`, `sector_kinds`, `dome_name`, `x_azimuth` and `soil_slope`.
* New dome method `turtle(n)` (n = 1, 6, 16, 46, 136, 406): the turtle of ArchimedLight
  and ARCHIMED (ported from ArchimedLight.jl, MIT licence), with directions fixed in
  scene coordinates. Requires a horizontal soil.
* New sky model `ArchimedSky`: the mix of standard overcast and clear skies used by
  ArchimedLight, driven by the diffuse fraction and the sun position. On zenith/azimuth
  domes it is integrated numerically over each sector.
* `sky_model` also accepts model instances, such as `CIE(type = 12, θₛ = 30.0)`.
* PlantRayTracer is now a weak dependency: `sky(acc_mesh; ...)` and the new
  `DirectionalSource(sky::DiscreteSky, acc_mesh; nrays_dir, nrays_dif, warn_slope)` live
  in the extension `SkyDomesPlantRayTracerExt`, which loads with PlantRayTracer and
  PlantGeomPrimitives. `sky` returns exactly the same sources as before.
* Fixed: keyword arguments of `sky` were passed to `CIE` positionally, so
  `sky(...; sky_model = CIE, type = 3)` threw a `MethodError`.
* `sky` and `discrete_sky` throw an `ArgumentError` (instead of an `ErrorException`) when
  `Idir = Idif = 0`, and when `ntheta` or `nphi` is not positive (instead of an
  `AssertionError`).

# SkyDomes 1.0.2 (2026-07-02)

Avoids negative irradiance values at sunset and sunrise by clamping angles in internal calculations.

The bug was introduced by a shift in numerical errors caused by trigonometric calculations (which are now in degrees)

# SkyDomes 1.0.1 (2026-06-11)

All internal calculations now use degrees throughout, completing the migration
started in 1.0.0 (which only changed the public API). The note in 1.0.0 that
"internal calculations remain in radians" no longer applies.

* All trigonometric calls replaced with degree variants (`cosd`, `sind`, `tand`,
  `acosd`).
* Radian constants (`π/2`, `2π`) replaced with their degree equivalents (`90.0`,
  `360.0`) in discretisation routines and radiosity formulas.
* Normalisation denominators in `radiosity` updated from `/ π` to `/ 180` to
  match the degree-valued sector widths.
* All internal degree↔radian conversions removed from `solar_angles`,
  `air_mass`, `day_length`, `clear_sky`, `daily_radiation`, and `cloudy_sky`.
* **Exception**: inside the CIE radiance formula (`fCIE`) the angular distance
  `γₛ` is kept as a radian-valued local variable because the CIE model
  parameters (`b`, `d`) were calibrated for radian angles and appear in
  non-trigonometric terms (`exp(d·γₛ)`). All externally stored and passed
  angles remain in degrees.

# SkyDomes 1.0.0 (2026-06-10)

**Breaking changes**: All public API functions now express angles in degrees instead of
radians (both inputs and outputs). The internal calculations remain in radians.

The affected functions and their angle arguments/outputs are:

* `sky`: inputs `theta_dir`, `phi_dir`, `α`, `alpha_soil`, and `beta_soil` now in degrees.
  Default values updated accordingly (`α = 180.0`, `beta_soil = 180.0`).
* `clear_sky`: input `lat` and outputs `theta` and `phi` now in degrees.
* `daily_radiation`: input `lat` now in degrees.
* `cloudy_sky`: input `lat` and outputs `theta` and `phi` now in degrees.
* `CIE`: inputs `θₛ` and `Φₛ` now in degrees.
* `declination`: return value now in degrees (was radians).
* `day_length`: inputs `lat` and `dec` now in degrees.

# SkyDomes 0.2.0 (2026-06-10)

* Update creation of the sky dome to account to support crop rows not aligned North-South,
  and tilted, oriented slopes. All the calculations are done in PlantRayTracer.jl

# SkyDomes 0.1.10 (2026-01-14)

* Update dependencies and make sure it works on Julia 1.12
