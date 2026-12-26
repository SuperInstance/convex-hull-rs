## 0.2.1

- Licence: MIT, everywhere and only MIT.
- Visitor-facing README: install, latest release, version history.

# Changelog

## 0.2.0

Most of this release changes results, because the old ones were wrong.

### Fixed

- Jarvis march, Quickhull and Chan returned the hull clockwise. All four now
  return it counter-clockwise, as documented. Code that relied on the clockwise
  order must be changed.
- Jarvis march and Quickhull returned the input unchanged when it had fewer than
  three points, duplicates included.
- Jarvis march never returned, and grew without limit, on some inputs with a
  repeated point.
- The orientation test used a fixed tolerance of `1e-10`. Small shapes, such as
  a triangle with sides of `1e-6`, were treated as a line. The test is now exact.
- Quickhull could keep points in the middle of an edge.
- NaN coordinates caused panics. Non-finite points are now ignored.
- Chan's algorithm was not O(n log h): it searched every group hull from end to
  end. It now uses binary search and squares the group size.

### Changed

- `Point::orientation` is exact and returns `Collinear` for non-finite input.
- The minimum Rust version is 1.82.
