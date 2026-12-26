# convex-hull-rs

Convex hull algorithms in pure Rust: Graham scan, Jarvis march, Quickhull, Chan's algorithm.

## Features

- **Graham Scan** — O(n log n) classic sort-and-scan
- **Jarvis March** — O(nh) output-sensitive gift wrapping
- **Quickhull** — O(n log n) expected divide-and-conquer, O(n²) worst case
- **Chan's Algorithm** — O(n log h) optimal output-sensitive

No external dependencies. Pure `std` Rust.

## What you get back

All four give the same vertices, counter-clockwise.

- Duplicate points and points in the middle of an edge are left out.
- Points on one line give the two ends. Equal points give one point.
- Points with a NaN or infinite coordinate are ignored.
- Graham scan starts at the lowest point (then left-most). The other three start at the left-most (then lowest).

The orientation test is exact for the `f64` values you pass in, with no
tolerance. Remember that `0.1` is not one tenth: points that lie on a line on
paper may miss it by one rounding step, and then they count as a corner.

On a million random points (two-core Linux machine, release build) Quickhull
took 0.23 s, Graham 0.84 s, Jarvis 0.94 s and Chan 2.0 s. The hull had 36
vertices. Chan has the best bound, not the best speed.

## Usage

```rust
use convex_hull_rs::{graham::graham_scan, point::Point};

let points = vec![
    Point::new(0.0, 0.0),
    Point::new(1.0, 0.0),
    Point::new(0.0, 1.0),
    Point::new(0.5, 0.5),
];
let hull = graham_scan(&points);
assert_eq!(hull.len(), 3);
```

## License

MIT OR Apache-2.0

## Install

```bash
cargo add convex-hull-rs@0.2.1
```

## Install

```bash
cargo add convex-hull-rs@0.2.1
```

## Version history

| Version | Released | What changed |
|---|---|---|
| 0.2.1 | 2026-12-25 | Licence: MIT, everywhere and only MIT. Visitor-facing README. |
| 0.2.0 | 2026-12-26 | See the changelog. |
| 0.1.0 | 2026-06-07 | See the changelog. |
## Version history

| Version | Released | What changed |
|---|---|---|
| 0.2.1 | 2026-12-25 | Licence: MIT, everywhere and only MIT. Visitor-facing README. |
| 0.2.0 | 2026-12-26 | See the changelog. |
| 0.1.0 | 2026-06-07 | See the changelog. |
