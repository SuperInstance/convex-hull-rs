//! Quickhull convex hull algorithm.
//!
//! Divide-and-conquer approach. Expected O(n log n), worst case O(n²).
//! Works by recursively partitioning points relative to the farthest
//! point from an edge.

use crate::exact::det_sign;
use crate::point::{Orientation, Point};

/// Compute the convex hull using the Quickhull algorithm.
///
/// Returns hull vertices in CCW order, starting from the left-most (then
/// bottom-most) point. Points are left out as in
/// [`graham_scan`](crate::graham::graham_scan).
pub fn quickhull(points: &[Point]) -> Vec<Point> {
    let points: Vec<Point> = points.iter().copied().filter(Point::is_finite).collect();

    // The lexicographically first and last points are always hull vertices
    let (Some(a), Some(b)) = (
        points.iter().copied().min_by(Point::cmp_xy),
        points.iter().copied().max_by(Point::cmp_xy),
    ) else {
        return points;
    };
    if a == b {
        return vec![a];
    }

    // CCW: a, the chain below a→b, b, the chain above
    let mut result = vec![a];
    chain(right_of(&points, a, b), a, b, &mut result);
    result.push(b);
    chain(right_of(&points, b, a), b, a, &mut result);
    result
}

/// The points strictly to the right of the line a→b.
fn right_of(points: &[Point], a: Point, b: Point) -> Vec<Point> {
    points
        .iter()
        .copied()
        .filter(|p| a.orientation(&b, p) == Orientation::Clockwise)
        .collect()
}

/// Work left to do, held on the heap so that a long hull cannot overflow the
/// call stack.
enum Step {
    Split(Vec<Point>, Point, Point),
    Emit(Point),
}

/// Append, in order from a to b, the hull vertices to the right of a→b.
fn chain(points: Vec<Point>, a: Point, b: Point, result: &mut Vec<Point>) {
    let mut stack = vec![Step::Split(points, a, b)];
    while let Some(step) = stack.pop() {
        match step {
            Step::Emit(p) => result.push(p),
            Step::Split(points, a, b) => {
                // Farthest from the line a→b. Among equally far points take the
                // first by (x, y): the end of their segment, so a true vertex.
                let farthest = points.iter().copied().min_by(|p, q| {
                    det_sign([b.x, a.x, p.y, q.y, b.y, a.y, p.x, q.x]).then_with(|| p.cmp_xy(q))
                });
                let Some(c) = farthest else { continue };
                stack.push(Step::Split(right_of(&points, c, b), c, b));
                stack.push(Step::Emit(c));
                stack.push(Step::Split(right_of(&points, a, c), a, c));
            }
        }
    }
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
        let hull = quickhull(&pts);
        assert_eq!(hull.len(), 4);
    }

    #[test]
    fn test_triangle() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(4.0, 0.0),
            Point::new(2.0, 3.0),
            Point::new(2.0, 1.0),
            Point::new(1.0, 0.5),
        ];
        let hull = quickhull(&pts);
        assert_eq!(hull.len(), 3);
    }

    #[test]
    fn test_collinear_horizontal() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(2.0, 0.0),
        ];
        let hull = quickhull(&pts);
        assert!(hull.len() <= 2);
    }

    #[test]
    fn test_collinear_vertical() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(0.0, 1.0),
            Point::new(0.0, 2.0),
        ];
        let hull = quickhull(&pts);
        assert!(hull.len() <= 2);
    }

    #[test]
    fn test_single_point() {
        let pts = vec![Point::new(1.0, 1.0)];
        assert_eq!(quickhull(&pts).len(), 1);
    }

    #[test]
    fn test_two_points() {
        let pts = vec![Point::new(0.0, 0.0), Point::new(1.0, 1.0)];
        assert_eq!(quickhull(&pts).len(), 2);
    }

    #[test]
    fn test_pentagon() {
        let pts: Vec<Point> = (0..5)
            .map(|i| {
                let angle = 2.0 * std::f64::consts::PI * i as f64 / 5.0;
                Point::new(angle.cos(), angle.sin())
            })
            .collect();
        let hull = quickhull(&pts);
        assert_eq!(hull.len(), 5);
    }

    #[test]
    fn test_many_interior_points() {
        let mut pts = vec![
            Point::new(-10.0, -10.0),
            Point::new(10.0, -10.0),
            Point::new(10.0, 10.0),
            Point::new(-10.0, 10.0),
        ];
        for i in -9..10 {
            for j in -9..10 {
                pts.push(Point::new(i as f64, j as f64));
            }
        }
        let hull = quickhull(&pts);
        assert_eq!(hull.len(), 4);
    }

    #[test]
    fn test_l_shape() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(0.0, 5.0),
            Point::new(3.0, 5.0),
            Point::new(3.0, 3.0),
            Point::new(5.0, 3.0),
            Point::new(5.0, 0.0),
        ];
        let hull = quickhull(&pts);
        // L-shape exterior should be a convex hull with all 6 extreme points
        assert!(hull.len() >= 4);
    }

    #[test]
    fn test_hull_area_positive() {
        let pts = vec![
            Point::new(0.0, 0.0),
            Point::new(10.0, 0.0),
            Point::new(10.0, 10.0),
            Point::new(0.0, 10.0),
            Point::new(5.0, 5.0),
        ];
        let hull = quickhull(&pts);
        // Compute polygon area via shoelace
        let mut area = 0.0;
        for i in 0..hull.len() {
            let j = (i + 1) % hull.len();
            area += hull[i].x * hull[j].y;
            area -= hull[j].x * hull[i].y;
        }
        area = area.abs() / 2.0;
        assert!((area - 100.0).abs() < 1e-6);
    }
}
