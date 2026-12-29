# Cinch

A 2D geometric constraint solver in C17: one `.c` file, one `.h` file, no
dependencies beyond the standard library.

It is a port of [ezpz](https://github.com/KittyCAD/ezpz) 0.2.29, KittyCAD's solver
for Zoo Design Studio, which is written in Rust. The constraints, the method and
most of the judgement in here are theirs. This is an independent port, not made or
endorsed by KittyCAD.

## Use

Copy `cinch.c` and `cinch.h` into your project, or build it with CMake. Link with
`-lm` where that is needed.

A sketch is an array of numbers and a list of constraints that refer to them by
index:

```c
#include "cinch.h"

double v[] = {0.3, -0.2, 38, 1};            /* a rough drawing: a.x a.y b.x b.y */
cinch_point a = {0, 1}, b = {2, 3};
cinch_constraint sketch[] = {
    cinch_fixed(a.x, 0),
    cinch_fixed(a.y, 0),
    cinch_horizontal((cinch_line){a, b}),
    cinch_distance(a, b, 40),
};

cinch_result r;
if (cinch_solve(sketch, 4, v, 4, NULL, &r) == CINCH_OK && r.satisfied) {
    /* v is now 0 0 40 0 */
}
cinch_result_free(&r);
```

The result also says:

- which constraints are **not satisfied**, if any
- how many **degrees of freedom** are left, and which variables can still move
- which constraints are **redundant** or **in conflict**, and with which others

Look at `satisfied`, not only at `converged`: a contradictory sketch settles on a
compromise, and that counts as converging.

`example.c` is a complete program. `cinch.h` documents every constraint: there are 26
kinds, for points, lines, circles and arcs. Constraints can have priorities, so that
less important ones give way, and weights.

## Test

```sh
cmake -B build && cmake --build build && ctest --test-dir build
```

The tests include the original's own test problems and 400 random sketches, together
with the answers the original gave. `compare/` has what is needed to make more; that
part needs Rust and Python:

```sh
python3 compare/generate.py random 20000 1 > problems.txt
cargo run --release --manifest-path compare/Cargo.toml < problems.txt > answers.txt
build/compare answers.txt
```

## How close it is to the original

All 29 of the original's test problems give the same solution, the same unsatisfied
constraints and the same free variables.

Of 20,000 random sketches, many of them badly over- or under-constrained:

| | |
|---|---|
| same outcome | 19,574 |
| of these, drifted by up to 0.01 along something that is free to move | 1,439 |
| another solution, or another compromise between contradictions | 282 |
| other variables reported as free | 121 |
| solved by only one of the two, or another priority level reached | 23 |

The drift is rounding, and both programs have it: compared with a run in higher
precision, they are equally far off. In the disagreements about free variables that
were checked with a singular value decomposition, nearly all were variables that move
by less than a thousandth of the whole motion, which this port reports as free and the
original does not.

On one connected outline of 1,000 segments (2,100 variables), solving took 3.6 ms and
the original took 5.0 ms on the same machine. Finding out what is free or redundant
came to 0.5 ms more when nothing was free, and to 6-7 ms with 333 degrees of
freedom left.

## Differences from the original

Added:

- Reports of redundant and conflicting constraints, and the degrees of freedom.
- `cinch_line_tangent_to_arc`, and `cinch_line_arc_joint` and `cinch_arc_arc_joint` for
  smooth joints.
- If a priority level is left out, the result says what was unmet when it was tried.

Changed:

- Symmetry works about a line shorter than 0.1. The original treats that as a line of
  length 0, although it uses 0.0001 everywhere else.
- `cinch_circle_matches_arc` gives the circle the radius of the arc. The original's
  `circle_arc_coincident` never refers to the circle's radius.
- Each warning is given once, with the caller's number for the constraint. The original
  repeats it at each step, and numbers it within the priority level being solved.
- Wrong input is an error at once, also in a constraint of low priority.
- Derivatives are computed with dual numbers instead of written out by hand.

Left out: the text format for sketches, and the plots of residuals.

## Limits

- It finds the solution near the drawing you start from, not all solutions. A bad
  starting point can end in the wrong one, or in none.
- "Redundant", "conflicting" and "free" are judged at the solved shape, to first order.
  In a special position, such as a triangle that has been flattened into a line, that
  can differ from what holds in general.
- Where several problems overlap, a report can name more constraints than necessary, and
  removing one may not be enough. Fix one and solve again.
- Tolerances are absolute: a constraint counts as met when it is off by less than
  0.0001, whatever the unit.
- For large, loose sketches the analysis costs more than solving: 0.2 s for 10,500
  variables with 1,666 degrees of freedom. Set `analyze` to false while dragging.
- Built and tested on Linux, x86-64, with GCC 16 and Clang 23.

## Licence

MIT, like the original. See `LICENSE`. The original's licence file has blanks where
the year and the holder should be; they are filled in here as "2025 KittyCAD and the
ezpz contributors".
