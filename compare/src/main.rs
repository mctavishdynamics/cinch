//! Solves problems with the original ezpz and writes them out again with its answers.
//! Reads the format described in generate.py from standard input.
use std::io::{BufRead, Write};

use ezpz::datatypes::{Angle, AngleKind, inputs::*};
use ezpz::{CircleSide, Config, Constraint, ConstraintRequest, LineSide};

fn constraint(kind: &str, side: &str, value: f64, v: &[u32]) -> Constraint {
    let p = |i: usize| DatumPoint::new_xy(v[i], v[i + 1]);
    let l = |i: usize| DatumLineSegment::new(p(i), p(i + 2));
    // Only one coordinate is given for these; the other is not used by the solver.
    let x = |i: usize| DatumPoint::new_xy(v[i], v[i]);
    let circle = |i: usize| DatumCircle { center: p(i), radius: DatumDistance::new(v[i + 2]) };
    let arc = || DatumCircularArc { center: p(0), start: p(2), end: p(4) };
    let angle = Angle::from_radians(value);
    let angle_kind = if value == 0.0 {
        AngleKind::Parallel
    } else if value == std::f64::consts::FRAC_PI_2 {
        AngleKind::Perpendicular
    } else {
        AngleKind::Other(angle)
    };
    let line_side = match side {
        "left" => LineSide::Left,
        "right" => LineSide::Right,
        _ => LineSide::Undefined,
    };
    let circle_side = match side {
        "exterior" => CircleSide::Exterior,
        "interior" => CircleSide::Interior,
        _ => CircleSide::Undefined,
    };
    match kind {
        "line_tangent_to_circle" => Constraint::LineTangentToCircle(l(0), circle(4), line_side),
        "circle_tangent_to_circle" => {
            Constraint::CircleTangentToCircle(circle(0), circle(3), circle_side)
        }
        "distance" => Constraint::Distance(p(0), p(2), value),
        "distance_var" => Constraint::DistanceVar(p(0), p(2), DatumDistance::new(v[4])),
        "vertical_distance" => Constraint::VerticalDistance(x(0), x(1), value),
        "horizontal_distance" => Constraint::HorizontalDistance(x(0), x(1), value),
        "vertical" => Constraint::Vertical(DatumLineSegment::new(x(0), x(1))),
        "horizontal" => Constraint::Horizontal(DatumLineSegment::new(x(0), x(1))),
        "lines_at_angle" => Constraint::LinesAtAngle(l(0), l(4), angle_kind),
        "fixed" => Constraint::Fixed(v[0], value),
        "scalar_equal" => Constraint::ScalarEqual(v[0], v[1]),
        "points_coincident" => Constraint::PointsCoincident(p(0), p(2)),
        "circle_radius" => Constraint::CircleRadius(
            DatumCircle { center: x(0), radius: DatumDistance::new(v[0]) },
            value,
        ),
        "lines_equal_length" => Constraint::LinesEqualLength(l(0), l(4)),
        "arc_radius" => Constraint::ArcRadius(arc(), value),
        "arc" => Constraint::Arc(arc()),
        "midpoint" => Constraint::Midpoint(l(0), p(4)),
        "point_line_distance" => Constraint::PointLineDistance(p(0), l(2), value),
        "vertical_point_line_distance" => Constraint::VerticalPointLineDistance(p(0), l(2), value),
        "horizontal_point_line_distance" => {
            Constraint::HorizontalPointLineDistance(p(0), l(2), value)
        }
        "symmetric" => Constraint::Symmetric(l(0), p(4), p(6)),
        "point_arc_coincident" => Constraint::PointArcCoincident(arc(), p(6)),
        "arc_length" => Constraint::ArcLength(arc(), value),
        "arc_angle" => Constraint::ArcAngle(arc(), angle),
        "points_at_angle" => Constraint::PointsAtAngle(p(0), p(2), p(4), angle_kind),
        other => panic!("unknown kind {other}"),
    }
}

fn join<T: std::fmt::Debug>(items: &[T]) -> String {
    items.iter().map(|i| format!(" {i:?}")).collect()
}

fn main() {
    let analyze = std::env::args().nth(1).as_deref() != Some("--time");
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    let mut values: Vec<(u32, f64)> = Vec::new();
    let mut requests: Vec<ConstraintRequest> = Vec::new();
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        if analyze {
            writeln!(out, "{line}").unwrap();
        }
        let mut words = line.split_whitespace();
        match words.next() {
            Some("problem") => {
                if !analyze {
                    write!(out, "{line}").unwrap();
                }
                values.clear();
                requests.clear();
            }
            Some("values") => {
                values.extend(words.map(|w| w.parse().unwrap()).enumerate().map(|(i, v)| (i as u32, v)));
            }
            Some("solve") => {
                if !analyze {
                    let mut best = f64::INFINITY;
                    let mut iterations = 0;
                    for _ in 0..5 {
                        let copy = values.clone();
                        let begin = std::time::Instant::now();
                        iterations = ezpz::solve(&requests, copy, Config::default()).unwrap().iterations();
                        best = best.min(begin.elapsed().as_secs_f64());
                    }
                    writeln!(out, ": {} iterations, {:.3} ms", iterations, best * 1e3).unwrap();
                    continue;
                }
                match ezpz::solve_analysis(&requests, values.clone(), Config::default()) {
                    Ok(o) => {
                        let s = &o.outcome;
                        writeln!(
                            out,
                            "expect {} {} {}\nsolution{}\nunsatisfied{}\nfree{}\ndone",
                            s.converged() as u8,
                            s.iterations(),
                            s.priority_solved(),
                            join(s.final_values()),
                            join(s.unsatisfied()),
                            join(o.analysis.underconstrained()),
                        )
                        .unwrap();
                    }
                    Err(e) => writeln!(out, "error {:?}\ndone", e.error()).unwrap(),
                }
            }
            Some(kind) => {
                let mut next = || words.next().unwrap();
                let priority = next().parse().unwrap();
                let weight = next().parse().unwrap();
                let side = next().to_owned();
                let value: f64 = next().parse().unwrap();
                let vars: Vec<u32> = words.map(|w| w.parse().unwrap()).collect();
                requests.push(
                    ConstraintRequest::new(constraint(kind, &side, value, &vars), priority)
                        .with_weight(weight),
                );
            }
            None => {}
        }
    }
}
