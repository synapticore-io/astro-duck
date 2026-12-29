# Changelog

## 2.1.0 (unreleased)

### Added
- FLRW cosmology: `astro_flrw_comoving_distance`, `astro_flrw_transverse_distance`,
  `astro_flrw_luminosity_distance`, `astro_flrw_angular_diameter_distance`,
  `astro_flrw_angular_diameter_distance_between`, `astro_flrw_hubble_parameter`,
  `astro_distance_sum_rule`, `astro_time_delay_distance`, `astro_curvature_from_distances`.
- `astro_uvw`: interferometer baseline projection.
- `scripts/validate_flrw.py`, `scripts/curvature_real_data.py`.

### Changed
- Cookbook recipe 4 uses the FLRW functions. The Hubble-law functions are unchanged.

## 2.0.0

- Port to DuckDB v2.0.1 and fix NULL handling.
