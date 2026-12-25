//! Chan's Algorithm — optimal O(n log h) output-sensitive convex hull.
//!
//! Combines Jarvis March with Graham Scan: hull small groups of points, then
//! wrap around the group hulls, finding each tangent by binary search. The
//! group size is squared until the whole hull fits.

use crate::graham::graham_scan;
use crate::point::{Orientation, Point};

/// Compute the convex hull using Chan's algorithm.
///
/// Runs in O(n log h) time where h is the number of hull vertices.
/// Returns hull vertices in CCW order, starting from the left-most (then
/// bottom-most) point. Points are left out as in [`graham_scan`].
pub fn chans_algorithm(points: &[Point]) -> Vec<Point> {
    let points: Vec<Point> = points.iter().copied().filter(Point::is_finite).collect();
    let n = points.len();

    let mut m: usize = 4;
    loop {
        if let Some(hull) = chans_with_h(&points, m.min(n)) {
            return hull;
        }
        // h <= n, so this cannot happen once m has reached n.
        m = m.saturating_mul(m);
    }
}

/// The hull of one group.
struct SubHull {
    /// As [`graham_scan`] gives it: CCW from the lowest (y, x).
    vertices: Vec<Point>,
    /// Index of the highest (y, x). Up to here (y, x) rises, after it falls.
    top: usize,
}

impl SubHull {
    fn new(group: &[Point]) -> Self {
        let vertices = graham_scan(group);
        let top = (0..vertices.len())
            .max_by(|&i, &j| vertices[i].cmp_yx(&vertices[j]))
            .unwrap_or(0);
        Self { vertices, top }
    }

    fn position(&self, p: &Point) -> Option<usize> {
        let (rising, falling) = self.vertices.split_at(self.top + 1);
        rising.binary_search_by(|v| v.cmp_yx(p)).ok().or_else(|| {
            let found = falling.binary_search_by(|v| p.cmp_yx(v)).ok()?;
            Some(self.top + 1 + found)
        })
    }

    /// The vertex that a wrap from `p` would go to, if this were the only
    /// group. `p` must be a vertex of the hull of all the points.
    fn wrap_from(&self, p: Point) -> Option<Point> {
        let v = &self.vertices;
        match self.position(&p) {
            Some(_) if v.len() == 1 => None,
            Some(i) => Some(v[(i + 1) % v.len()]),
            None => Some(tangent(v, p)),
        }
    }
}

/// For `p` outside the convex CCW polygon `v`: the vertex with all of `v` on
/// the left of p→vertex, and the farther one if two are on that line.
fn tangent(v: &[Point], p: Point) -> Point {
    let n = v.len();
    // Is `a` clockwise of `b`, seen from p? All of v is within a half turn of p,
    // so this is an order, and around the polygon it falls once and rises once.
    let less = |a: usize, b: usize| p.orientation(&v[a], &v[b]) == Orientation::CounterClockwise;
    let falls = |i: usize| less((i + 1) % n, i);
    let is_min = |i: usize| !less((i + n - 1) % n, i) && !less((i + 1) % n, i);

    let found = if n <= 4 {
        (1..n).fold(0, |best, i| if less(i, best) { i } else { best })
    } else if is_min(0) {
        0
    } else {
        // Binary search for the minimum, which lies strictly between lo and hi.
        let (mut lo, mut hi) = (0, n);
        loop {
            let mid = lo + (hi - lo) / 2;
            if is_min(mid) || mid == lo {
                break mid;
            }
            let after_mid = match (falls(lo), falls(mid)) {
                (false, true) => true,
                (false, false) => !less(mid, lo),
                (true, false) => false,
                (true, true) => less(mid, lo),
            };
            if after_mid {
                lo = mid;
            } else {
                hi = mid;
            }
        }
    };

    [(found + n - 1) % n, (found + 1) % n]
        .into_iter()
        .fold(v[found], |best, i| {
            if p.orientation(&best, &v[i]) == Orientation::Collinear && v[i].farther_than(&best, &p)
            {
                v[i]
            } else {
                best
            }
        })
}

/// Run one iteration of Chan's algorithm with a candidate hull size m.
/// Returns None if the actual hull has more than m vertices.
fn chans_with_h(points: &[Point], m: usize) -> Option<Vec<Point>> {
    // Start from the leftmost point overall
    let Some(start) = points.iter().copied().min_by(Point::cmp_xy) else {
        return Some(Vec::new());
    };

    // Partition into ceil(n/m) groups of at most m points each
    let sub_hulls: Vec<SubHull> = points.chunks(m).map(SubHull::new).collect();

    // Gift wrap using the sub-hulls
    let mut hull = vec![start];
    let mut current = start;

    for _ in 0..m {
        let mut best: Option<Point> = None;

        for candidate in sub_hulls.iter().filter_map(|s| s.wrap_from(current)) {
            let better = best.is_none_or(|b| match current.orientation(&b, &candidate) {
                Orientation::Clockwise => true,
                // Take the farther one
                Orientation::Collinear => candidate.farther_than(&b, &current),
                Orientation::CounterClockwise => false,
            });
            if better {
                best = Some(candidate);
            }
        }

        match best {
            Some(p) if p != start => {
                hull.push(p);
                current = p;
            }
            // Wrapped around — done
            _ => return Some(hull),
        }
    }

    // Didn't wrap around in m steps → hull is larger than m
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_square() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(4.0, 0.0),
            Point::new(4.0, 4.0),
            Point::new(0.0, 4.0),
            Point::new(2.0, 2.0),
        ];
        let hull = chans_algorithm(&pts);
        assert_eq!(hull.len(), 4);
    }

    #[test]
    fn test_triangle() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(4.0, 0.0),
            Point::new(2.0, 3.0),
            Point::new(2.0, 1.0),
        ];
        let hull = chans_algorithm(&pts);
        assert_eq!(hull.len(), 3);
    }

    #[test]
    fn test_collinear() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(2.0, 0.0),
        ];
        let hull = chans_algorithm(&pts);
        assert!(hull.len() <= 2);
    }

    #[test]
    fn test_single_point() {
        let pts = vec![Point::new(1.0, 1.0)];
        assert_eq!(chans_algorithm(&pts).len(), 1);
    }

    #[test]
    fn test_two_points() {
        let pts = vec![Point::new(0.0, 0.0), Point::new(1.0, 1.0)];
        assert_eq!(chans_algorithm(&pts).len(), 2);
    }

    #[test]
    fn test_large_random() {
        let mut pts = Vec::new();
        for i in 0..200 {
            let x = ((i * 13 + 7) % 400) as f64 - 200.0;
            let y = ((i * 17 + 11) % 400) as f64 - 200.0;
            pts.push(Point::new(x, y));
        }
        let hull_chans = chans_algorithm(&pts);
        let hull_graham = graham_scan(&pts);
        assert_eq!(hull_chans.len(), hull_graham.len());
    }

    #[test]
    fn test_pentagon() {
        let pts: Vec<Point> = (0..5)
            .map(|i| {
                let angle = 2.0 * std::f64::consts::PI * i as f64 / 5.0;
                Point::new(angle.cos(), angle.sin())
            })
            .collect();
        let hull = chans_algorithm(&pts);
        assert_eq!(hull.len(), 5);
    }

    #[test]
    fn test_all_algorithms_agree() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(5.0, 0.0),
            Point::new(5.0, 5.0),
            Point::new(0.0, 5.0),
            Point::new(1.0, 1.0),
            Point::new(4.0, 1.0),
            Point::new(2.0, 3.0),
        ];
        let h1 = graham_scan(&pts);
        let h2 = crate::jarvis::jarvis_march(&pts);
        let h3 = crate::quickhull::quickhull(&pts);
        let h4 = chans_algorithm(&pts);
        assert_eq!(h1.len(), h2.len());
        assert_eq!(h2.len(), h3.len());
        assert_eq!(h3.len(), h4.len());
    }

    /// The binary search against the obvious linear one.
    #[test]
    fn test_wrap_from_matches_linear_scan() {
        let mut s = 99u64;
        let mut next = move |n: u64| {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s % n
        };
        for case in 0..20_000 {
            let side = 2 + next(60);
            let mut random = |n: u64| -> Vec<Point> {
                (0..n)
                    .map(|_| Point::new(next(side) as f64, next(side) as f64))
                    .collect()
            };
            let group = random(1 + case % 80);
            let mut all = group.clone();
            all.extend(random(case % 7));
            let sub = SubHull::new(&group);
            for p in graham_scan(&all) {
                let mut want: Option<Point> = None;
                for &q in group.iter().filter(|&&q| q != p) {
                    let better = want.is_none_or(|b| match p.orientation(&b, &q) {
                        Orientation::Clockwise => true,
                        Orientation::Collinear => q.farther_than(&b, &p),
                        Orientation::CounterClockwise => false,
                    });
                    if better {
                        want = Some(q);
                    }
                }
                assert_eq!(sub.wrap_from(p), want, "p {p:?} group {group:?}");
            }
        }
    }
}
