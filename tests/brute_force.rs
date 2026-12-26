//! Every algorithm against an obvious O(n^4) hull done in integer arithmetic.
//!
//! Inputs are small integer grids, mapped to `f64` by maps that are exact, so
//! the integer answer is the true answer for the `f64` points too.

use convex_hull_rs::{
    chan::chans_algorithm, graham::graham_scan, jarvis::jarvis_march, quickhull::quickhull, Point,
};
use std::sync::mpsc;
use std::time::Duration;

type P = (i64, i64);
type Algo = fn(&[Point]) -> Vec<Point>;

const ALGOS: [(&str, Algo); 4] = [
    ("graham", graham_scan),
    ("jarvis", jarvis_march),
    ("quickhull", quickhull),
    ("chan", chans_algorithm),
];

fn cross(a: P, b: P, c: P) -> i64 {
    (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
}

/// Is `p` on the closed segment `ab`?
fn on_segment(a: P, b: P, p: P) -> bool {
    cross(a, b, p) == 0
        && p.0 >= a.0.min(b.0)
        && p.0 <= a.0.max(b.0)
        && p.1 >= a.1.min(b.1)
        && p.1 <= a.1.max(b.1)
}

fn in_triangle(a: P, b: P, c: P, p: P) -> bool {
    if cross(a, b, c) == 0 {
        return false;
    }
    let s = [cross(a, b, p), cross(b, c, p), cross(c, a, p)];
    s.iter().all(|&v| v >= 0) || s.iter().all(|&v| v <= 0)
}

/// Vertices: distinct points inside no segment or triangle of other points.
fn brute_vertices(points: &[P]) -> Vec<P> {
    let mut d = points.to_vec();
    d.sort_unstable();
    d.dedup();
    let n = d.len();
    let mut out = Vec::new();
    'next: for i in 0..n {
        for a in (0..n).filter(|&a| a != i) {
            for b in (a + 1..n).filter(|&b| b != i) {
                if on_segment(d[a], d[b], d[i]) {
                    continue 'next;
                }
                for c in (b + 1..n).filter(|&c| c != i) {
                    if in_triangle(d[a], d[b], d[c], d[i]) {
                        continue 'next;
                    }
                }
            }
        }
        out.push(d[i]);
    }
    out
}

/// Run with a time limit, so that a loop that never ends is a failure.
fn run(f: Algo, pts: &[Point]) -> Result<Vec<Point>, &'static str> {
    let (tx, rx) = mpsc::channel();
    let pts = pts.to_vec();
    std::thread::spawn(move || tx.send(f(&pts)));
    rx.recv_timeout(Duration::from_millis(300))
        .map_err(|e| match e {
            mpsc::RecvTimeoutError::Timeout => "did not finish",
            mpsc::RecvTimeoutError::Disconnected => "panicked",
        })
}

fn check(name: &str, f: Algo, input: &[P], map: fn(P) -> Point) -> Result<(), String> {
    let pts: Vec<Point> = input.iter().map(|&p| map(p)).collect();
    let hull = run(f, &pts).map_err(|e| format!("{name}: {e} on {input:?}"))?;
    let want = brute_vertices(input);
    let mut got = Vec::new();
    for h in &hull {
        match input.iter().find(|&&p| map(p) == *h) {
            Some(&p) => got.push(p),
            None => return Err(format!("{name}: {h:?} is not an input point")),
        }
    }
    let mut set = got.clone();
    set.sort_unstable();
    if set != want {
        return Err(format!("{name}: {input:?}\n  got {got:?}\n  want {want:?}"));
    }
    let n = got.len();
    if n >= 3 && (0..n).any(|i| cross(got[i], got[(i + 1) % n], got[(i + 2) % n]) <= 0) {
        return Err(format!("{name}: not counter-clockwise: {got:?}"));
    }
    Ok(())
}

fn rng(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

fn random_sets(map: fn(P) -> Point, cases: usize) {
    let mut bad = Vec::new();
    for (name, f) in ALGOS {
        let mut s = 0x9E37_79B9_7F4A_7C15u64;
        for _ in 0..cases {
            let n = (rng(&mut s) % 13) as usize;
            let side = 1 + rng(&mut s) % 9;
            let pts: Vec<P> = (0..n)
                .map(|_| ((rng(&mut s) % side) as i64, (rng(&mut s) % side) as i64))
                .collect();
            if let Err(e) = check(name, f, &pts, map) {
                bad.push(e);
                break;
            }
        }
    }
    assert!(bad.is_empty(), "\n{}", bad.join("\n"));
}

fn plain(p: P) -> Point {
    Point::new(p.0 as f64, p.1 as f64)
}

fn pow2(k: i32) -> f64 {
    2.0f64.powi(k)
}

#[test]
fn small_integer_grids() {
    random_sets(plain, 4000);
}

#[test]
fn tiny_coordinates() {
    random_sets(
        |p| Point::new(p.0 as f64 * pow2(-30), p.1 as f64 * pow2(-30)),
        500,
    );
}

#[test]
fn huge_coordinates() {
    random_sets(
        |p| Point::new((p.0 - 4) as f64 * pow2(1020), (p.1 - 4) as f64 * pow2(1020)),
        500,
    );
}

#[test]
fn points_one_ulp_apart() {
    random_sets(
        |p| Point::new(0.5 + p.0 as f64 * pow2(-53), 0.5 + p.1 as f64 * pow2(-53)),
        500,
    );
}

/// Larger sets, so that Chan's algorithm uses several groups.
#[test]
fn larger_sets_match_graham() {
    let mut s = 12345u64;
    for case in 0..600 {
        let n = 20 + (rng(&mut s) % 300) as usize;
        let side = [4u64, 30, 1000, 1_000_000][case % 4];
        let pts: Vec<Point> = (0..n)
            .map(|i| {
                if case % 8 >= 4 {
                    // Lattice points on a parabola: every one is a vertex.
                    let t = (i % 97) as f64;
                    Point::new(t, t * t)
                } else {
                    plain(((rng(&mut s) % side) as i64, (rng(&mut s) % side) as i64))
                }
            })
            .collect();
        let want = graham_scan(&pts);
        for (name, f) in ALGOS {
            let got = run(f, &pts).unwrap_or_else(|e| panic!("{name}: {e}, case {case}"));
            assert_eq!(got.len(), want.len(), "{name}, case {case}, n {n}");
            for p in &got {
                assert!(want.contains(p), "{name}, case {case}: extra {p:?}");
            }
        }
    }
}

#[test]
fn duplicate_of_the_first_point_ends() {
    let p = [(0, 0), (0, 0), (1, 0), (0, 1)];
    for (name, f) in ALGOS {
        check(name, f, &p, plain).unwrap();
    }
}

#[test]
fn non_finite_points_are_ignored() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let pts = [
            Point::new(0.0, 0.0),
            Point::new(bad, 1.0),
            Point::new(1.0, 0.0),
            Point::new(1.0, bad),
            Point::new(0.0, 1.0),
        ];
        for (name, f) in ALGOS {
            let hull = run(f, &pts).unwrap_or_else(|e| panic!("{name}: {e} with {bad}"));
            assert_eq!(hull.len(), 3, "{name} with {bad}: {hull:?}");
        }
    }
}
