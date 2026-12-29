/* ezpz-c: a 2D geometric constraint solver in C17.
 *
 * A port of KittyCAD's ezpz 0.2.29 (https://github.com/KittyCAD/ezpz), which is
 * written in Rust. MIT licence, see LICENSE.
 *
 * A sketch is an array of doubles (the variables) and an array of constraints that
 * refer to those variables by index. ezpz_solve() moves the variables as little
 * as it can until the constraints hold.
 */
#ifndef EZPZ_H
#define EZPZ_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* A constraint is satisfied when it is off by less than this. Two points closer
 * together than this count as one point ("degenerate"). It is an absolute
 * length, so choose units in which your sketch is neither tiny nor huge. */
#define EZPZ_EPSILON 1e-4

/* ---- Geometry: everything is made of indexes into the array of variables ---- */

typedef uint32_t ezpz_id;

typedef struct { ezpz_id x, y; } ezpz_point;
typedef struct { ezpz_point p0, p1; } ezpz_line;
typedef struct { ezpz_point center; ezpz_id radius; } ezpz_circle;
/* Runs counter-clockwise from start to end. Nothing ties the two ends to one
 * radius until you add ezpz_is_arc(). */
typedef struct { ezpz_point center, start, end; } ezpz_arc;

/* ---- Constraints ---- */

typedef enum {
    EZPZ_LINE_TANGENT_TO_CIRCLE,
    EZPZ_CIRCLE_TANGENT_TO_CIRCLE,
    EZPZ_DISTANCE,
    EZPZ_DISTANCE_VAR,
    EZPZ_VERTICAL_DISTANCE,
    EZPZ_HORIZONTAL_DISTANCE,
    EZPZ_VERTICAL,
    EZPZ_HORIZONTAL,
    EZPZ_LINES_AT_ANGLE,
    EZPZ_FIXED,
    EZPZ_SCALAR_EQUAL,
    EZPZ_POINTS_COINCIDENT,
    EZPZ_CIRCLE_RADIUS,
    EZPZ_LINES_EQUAL_LENGTH,
    EZPZ_ARC_RADIUS,
    EZPZ_ARC,
    EZPZ_MIDPOINT,
    EZPZ_POINT_LINE_DISTANCE,
    EZPZ_VERTICAL_POINT_LINE_DISTANCE,
    EZPZ_HORIZONTAL_POINT_LINE_DISTANCE,
    EZPZ_SYMMETRIC,
    EZPZ_POINT_ARC_COINCIDENT,
    EZPZ_ARC_LENGTH,
    EZPZ_ARC_ANGLE,
    EZPZ_POINTS_AT_ANGLE,
    EZPZ_LINE_TANGENT_TO_ARC, /* not in the original */
    EZPZ_KIND_COUNT
} ezpz_kind;

typedef enum {
    EZPZ_SIDE_AUTO, /* whichever the starting values are nearer to */
    EZPZ_LEFT,      /* the centre is left of the line, looking from p0 to p1 */
    EZPZ_RIGHT,
    EZPZ_EXTERIOR,  /* the circles touch from outside */
    EZPZ_INTERIOR   /* one circle is inside the other */
} ezpz_side;

/* Make these with the functions below, then change priority or weight if you
 * need to. */
typedef struct {
    ezpz_kind kind;
    ezpz_side side;
    ezpz_id vars[8];
    double value;      /* a length, or an angle in radians */
    uint32_t priority; /* 0 is the most important; larger numbers give way first */
    double weight;     /* how hard to pull when not everything can be met; > 0 */
} ezpz_constraint;

#define EZPZ_PI 3.14159265358979323846
#define EZPZ_DEGREES(d) ((d) * (EZPZ_PI / 180.0))

ezpz_constraint ezpz_fixed(ezpz_id v, double value);
ezpz_constraint ezpz_equal(ezpz_id a, ezpz_id b);
ezpz_constraint ezpz_coincident(ezpz_point a, ezpz_point b);
ezpz_constraint ezpz_horizontal(ezpz_line l);
ezpz_constraint ezpz_vertical(ezpz_line l);
ezpz_constraint ezpz_distance(ezpz_point a, ezpz_point b, double d);
ezpz_constraint ezpz_distance_var(ezpz_point a, ezpz_point b, ezpz_id d);
ezpz_constraint ezpz_horizontal_distance(ezpz_point a, ezpz_point b, double d); /* a.x - b.x = d */
ezpz_constraint ezpz_vertical_distance(ezpz_point a, ezpz_point b, double d);   /* a.y - b.y = d */
ezpz_constraint ezpz_equal_length(ezpz_line a, ezpz_line b);
ezpz_constraint ezpz_parallel(ezpz_line a, ezpz_line b);
ezpz_constraint ezpz_perpendicular(ezpz_line a, ezpz_line b);
/* Lines have no direction here: an angle and that angle + 180 degrees are the
 * same constraint. Use ezpz_points_at_angle() where direction matters. */
ezpz_constraint ezpz_lines_at_angle(ezpz_line a, ezpz_line b, double radians);
/* The counter-clockwise turn from corner->a to corner->b. */
ezpz_constraint ezpz_points_at_angle(ezpz_point corner, ezpz_point a, ezpz_point b, double radians);
ezpz_constraint ezpz_midpoint(ezpz_line l, ezpz_point mid);
/* Signed: positive when p is left of the line, looking from p0 to p1. */
ezpz_constraint ezpz_point_line_distance(ezpz_point p, ezpz_line l, double d);
/* The same, measured straight up or straight right from the line to p. */
ezpz_constraint ezpz_vertical_point_line_distance(ezpz_point p, ezpz_line l, double d);
ezpz_constraint ezpz_horizontal_point_line_distance(ezpz_point p, ezpz_line l, double d);
ezpz_constraint ezpz_symmetric(ezpz_line mirror, ezpz_point a, ezpz_point b);
ezpz_constraint ezpz_circle_radius(ezpz_circle c, double r);
ezpz_constraint ezpz_line_tangent_to_circle(ezpz_line l, ezpz_circle c, ezpz_side side);
ezpz_constraint ezpz_circle_tangent_to_circle(ezpz_circle a, ezpz_circle b, ezpz_side side);
/* Both ends are equally far from the centre. */
ezpz_constraint ezpz_is_arc(ezpz_arc a);
ezpz_constraint ezpz_arc_radius(ezpz_arc a, double r);
ezpz_constraint ezpz_arc_length(ezpz_arc a, double length);
ezpz_constraint ezpz_arc_angle(ezpz_arc a, double radians);
/* On the arc itself, not only on its circle. */
ezpz_constraint ezpz_point_on_arc(ezpz_point p, ezpz_arc a);
/* The line touches the circle that the arc is part of. */
ezpz_constraint ezpz_line_tangent_to_arc(ezpz_line l, ezpz_arc a, ezpz_side side);

/* Tangency where two things meet at `joint`, an end of both. The first takes
 * the arc's centre, the second both centres. Prefer these for a fillet:
 * ezpz_line_tangent_to_arc() is singular when the joint is already shared. */
ezpz_constraint ezpz_line_arc_joint(ezpz_line l, ezpz_point center, ezpz_point joint);
ezpz_constraint ezpz_arc_arc_joint(ezpz_point center_a, ezpz_point center_b, ezpz_point joint);

/* These need two constraints each. */
void ezpz_point_bisects_arc(ezpz_arc a, ezpz_point p, ezpz_constraint out[2]);
void ezpz_parallel_at_distance(ezpz_line a, ezpz_line b, double d, ezpz_constraint out[2]);
/* The same centre and radius. The arc still needs its own ezpz_is_arc(). */
void ezpz_circle_matches_arc(ezpz_circle c, ezpz_arc a, ezpz_constraint out[2]);

/* How many entries of vars[] a kind uses, its name, and how many equations it
 * stands for (1 or 2). */
unsigned ezpz_var_count(ezpz_kind kind);
unsigned ezpz_equation_count(ezpz_kind kind);
const char *ezpz_kind_name(ezpz_kind kind);

/* How far off a constraint is, 0 when met. Writes ezpz_equation_count() numbers.
 * If derivatives is not NULL, derivatives[i][k] is how out[i] changes with
 * vars[k]. The side must not be EZPZ_SIDE_AUTO for the tangent kinds.
 * Returns false if the shape is degenerate, e.g. an angle to a line of length 0. */
bool ezpz_residual(const ezpz_constraint *c, const double *values, double out[2],
                   double derivatives[2][8]);

/* ---- Solving ---- */

typedef struct {
    uint32_t max_iterations;
    double residual_tolerance; /* done when no equation is off by more than this */
    double step_tolerance;     /* or when no variable moves by more than this */
    double initial_lambda;     /* damping at the start */
    bool analyze;              /* fill in degrees_of_freedom, free and problems */
} ezpz_config;

ezpz_config ezpz_default_config(void); /* 35, 1e-8, 1e-12, 1e-9, true */

typedef enum {
    EZPZ_OK,
    EZPZ_OUT_OF_MEMORY,
    EZPZ_BAD_VARIABLE, /* a constraint refers to a variable that does not exist */
    EZPZ_BAD_NUMBER,   /* a value, weight or setting is not finite or not in range */
    EZPZ_BAD_KIND      /* an unknown kind, or a side that does not suit it */
} ezpz_status;

const char *ezpz_status_name(ezpz_status s);

typedef enum {
    EZPZ_WARN_DEGENERATE,         /* two points (nearly) overlapped along the way */
    EZPZ_WARN_USE_PARALLEL,       /* ezpz_lines_at_angle with 0, 180 or 360 degrees */
    EZPZ_WARN_USE_PERPENDICULAR   /* ezpz_lines_at_angle with 90 or -90 degrees */
} ezpz_warning_kind;

typedef struct {
    ezpz_warning_kind kind;
    uint32_t constraint;
} ezpz_warning;

typedef enum {
    EZPZ_REDUNDANT,        /* the others already imply it: harmless, removable */
    EZPZ_PARTLY_REDUNDANT, /* the others imply one of its two equations */
    EZPZ_CONFLICTING       /* it cannot be met together with the others */
} ezpz_problem_kind;

/* `constraint` is the later one (the lowest priority, then the highest index);
 * `others` are what it repeats or contradicts. If this is the only problem, removing
 * any one of them usually solves it. Where problems overlap, the lists can name more
 * than is needed: fix one and solve again. */
typedef struct {
    ezpz_problem_kind kind;
    uint32_t constraint;
    const uint32_t *others;
    size_t other_count;
} ezpz_problem;

typedef struct {
    /* No constraint that was used is off by EZPZ_EPSILON or more. This is the one
     * to look at first. */
    bool satisfied;
    /* It stopped by itself rather than at max_iterations. A contradiction that
     * settled on a compromise has converged, but is not satisfied. */
    bool converged;
    uint32_t iterations;

    /* Constraints up to and including this priority were used. If a less
     * important level could not be met it is left out as a whole. */
    uint32_t priority_solved;
    bool all_priorities_used;

    const uint32_t *unsatisfied; /* indexes of constraints */
    size_t unsatisfied_count;

    /* If a level was left out: what was unmet when it was tried. */
    const uint32_t *rejected;
    size_t rejected_count;

    const ezpz_warning *warnings;
    size_t warning_count;

    /* With config.analyze. All of it holds for the solved shape: a sketch in a
     * special position can have more freedom or more redundancy than usual. */
    uint32_t degrees_of_freedom;
    const ezpz_id *free;     /* variables that can still move */
    size_t free_count;
    /* About all the constraints that were used, or, if a level was left out, about
     * the attempt that included it. */
    const ezpz_problem *problems;
    size_t problem_count;

    void *memory;
} ezpz_result;

/* Solves in place. `values` holds the starting values and gets the solution; it is
 * untouched unless the result is EZPZ_OK. `config` may be NULL. Call
 * ezpz_result_free() on the result afterwards, whatever was returned.
 * There is no global state: threads may solve different sketches at once. */
ezpz_status ezpz_solve(const ezpz_constraint *constraints, size_t constraint_count,
                       double *values, size_t value_count,
                       const ezpz_config *config, ezpz_result *result);

void ezpz_result_free(ezpz_result *result);

#ifdef __cplusplus
}
#endif
#endif
