// Compile-verified copy of the CONTRACT.md example.
fn main() {
    use convex_hull_rs::{graham::graham_scan, point::Point};
    let pts = vec![Point::new(0.0,0.0), Point::new(1.0,0.0), Point::new(0.0,1.0), Point::new(0.5,0.5)];
    assert_eq!(graham_scan(&pts).len(), 3);
}
