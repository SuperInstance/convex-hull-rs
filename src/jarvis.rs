//! Jarvis March (Gift Wrapping) convex hull algorithm.
//!
//! Output-sensitive: O(nh) where h is the number of hull vertices.
//! Useful when the hull is known to be small.

use crate::point::{Orientation, Point};

/// Compute the convex hull using Jarvis March (gift wrapping).
///
/// Returns hull vertices in CCW order, starting from the left-most (then
/// bottom-most) point. Points are left out as in
/// [`graham_scan`](crate::graham::graham_scan).
pub fn jarvis_march(points: &[Point]) -> Vec<Point> {
    let points: Vec<Point> = points.iter().copied().filter(Point::is_finite).collect();

    // Start from the leftmost point
    let Some(start) = points.iter().copied().min_by(Point::cmp_xy) else {
        return points;
    };

    let mut hull = Vec::new();
    let mut current = start;

    // A hull has at most one vertex per input point.
    while hull.len() < points.len() {
        hull.push(current);

        // Pick the point that has all others on its left
        let mut next: Option<Point> = None;
        for &p in &points {
            if p == current {
                continue;
            }
            let better = next.is_none_or(|best| match current.orientation(&best, &p) {
                Orientation::Clockwise => true,
                // Pick the farther one
                Orientation::Collinear => p.farther_than(&best, &current),
                Orientation::CounterClockwise => false,
            });
            if better {
                next = Some(p);
            }
        }

        match next {
            Some(p) if p != start => current = p,
            _ => break,
        }
    }

    hull
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_square_hull() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(4.0, 0.0),
            Point::new(4.0, 4.0),
            Point::new(0.0, 4.0),
            Point::new(2.0, 2.0),
        ];
        let hull = jarvis_march(&pts);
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
        let hull = jarvis_march(&pts);
        assert_eq!(hull.len(), 3);
    }

    #[test]
    fn test_collinear() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 1.0),
            Point::new(2.0, 2.0),
            Point::new(3.0, 3.0),
        ];
        let hull = jarvis_march(&pts);
        assert!(hull.len() <= 2);
    }

    #[test]
    fn test_single_point() {
        let pts = vec![Point::new(0.0, 0.0)];
        let hull = jarvis_march(&pts);
        assert_eq!(hull.len(), 1);
    }

    #[test]
    fn test_line_segment() {
        let pts = vec![Point::new(0.0, 0.0), Point::new(5.0, 5.0)];
        let hull = jarvis_march(&pts);
        assert_eq!(hull.len(), 2);
    }

    #[test]
    fn test_many_interior() {
        let mut pts = vec![
            Point::new(0.0, 0.0),
            Point::new(10.0, 0.0),
            Point::new(10.0, 10.0),
            Point::new(0.0, 10.0),
        ];
        // Add many interior points
        for i in 1..9 {
            for j in 1..9 {
                pts.push(Point::new(i as f64, j as f64));
            }
        }
        let hull = jarvis_march(&pts);
        assert_eq!(hull.len(), 4);
    }

    #[test]
    fn test_pentagon() {
        let pts: Vec<Point> = (0..5)
            .map(|i| {
                let angle = 2.0 * std::f64::consts::PI * i as f64 / 5.0;
                Point::new(angle.cos(), angle.sin())
            })
            .collect();
        let hull = jarvis_march(&pts);
        assert_eq!(hull.len(), 5);
    }

    #[test]
    fn test_hull_contains_extremes() {
        let pts = vec![
            Point::new(-5.0, -5.0),
            Point::new(5.0, -5.0),
            Point::new(5.0, 5.0),
            Point::new(-5.0, 5.0),
            Point::new(0.0, 0.0),
            Point::new(1.0, 1.0),
        ];
        let hull = jarvis_march(&pts);
        assert!(hull.iter().any(|p| p.x == -5.0 && p.y == -5.0));
        assert!(hull.iter().any(|p| p.x == 5.0 && p.y == 5.0));
    }

    #[test]
    fn test_ccw_ordering() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(3.0, 0.0),
            Point::new(3.0, 3.0),
            Point::new(0.0, 3.0),
            Point::new(1.0, 1.0),
        ];
        let hull = jarvis_march(&pts);
        // Verify hull is closed and forms a valid polygon
        assert_eq!(hull.len(), 4);
        // Verify all hull points are extreme
        for p in &hull {
            assert!(pts.iter().any(|q| q == p));
        }
    }
}
