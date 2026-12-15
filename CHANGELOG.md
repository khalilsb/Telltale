# Changelog

Versions follow [semantic versioning](https://semver.org). While the version is below 1.0,
a minor version may change case files or results.

## Unreleased

### Added

- Wall speed option `focal_nose`, which removes most of the false pressure drag at the
  leading edge. At 1° on a 320 × 320 grid it falls from about 0.005 to 0.0002 or less.
- Drag balance: surface pressure plus friction now agrees with the wake drag to about 3%
  in coupled runs at 1°.
- User guide, nine-chapter theory manual and a documentation site.
- `aero docs`, which writes the case-file reference from the schema.
- Example case `examples/airfoil.json` with a plotting script.
- Automatic tests on Linux and Windows, documentation builds and draft releases.

### Unchanged

- The default wall speed fit is still `original`, so existing cases give the same results.

### Known limits

- Flow around a body is incompressible, for one airfoil family on a uniform grid.
- No comparison with experiments yet.
