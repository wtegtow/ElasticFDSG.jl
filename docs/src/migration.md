# Migration from v1.0

Version 1.1 introduces off-grid sources and receivers, DAS fibers of arbitrary shape, new source mechanisms and a revised configuration schema.
Configurations and post-processing scripts written for v1.0 need to be updated. Velocity models remain valid.

| Topic | v1.0 | v1.1 |
|:------|:-----|:-----|
| dimension | detected from the velocity model | `settings.dimension` (required) |
| no output file | `output_file` = `nothing` or `"null"` | `output_file = "none"` |
| precision | string only | string or type, e.g. `Float32` |
| source | `seismic_moment` and `moment_tensor` directly in `source` | `source.mechanism` with `moment_tensor`, `explosion`, `double_couple` or `force` |
| reflecting boundary | `"none"` | `"reflecting"` |
| geophones | `geophones`: one `Dict` per geophone, velocities only | `point_sensors`: groups with coordinate lists and selectable fields |
| DAS | `das.x_aligned`, …: straight, axis-aligned fibers | `das`: list of fibers with arbitrary channel positions and `gauge_length` |
| snapshots | one `Dict`, 3D planes through center points | list of snapshot groups with `region` |
| receiver positions | nearest grid node | arbitrary, interpolated |
| velocity model | 7 (2D) or 13 (3D) fields | additionally 5, 6 and 9 fields |