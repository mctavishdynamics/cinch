/* cinch: a 2D geometric constraint solver in C17.
 *
 * A port of KittyCAD's ezpz 0.2.29 (https://github.com/KittyCAD/ezpz), which is
 * written in Rust. MIT licence, see LICENSE.
 *
 * A sketch is an array of doubles (the variables) and an array of constraints that
 * refer to those variables by index. cinch_solve() moves the variables as little
 * as it can until the constraints hold.
 */
#ifndef CINCH_H
#define CINCH_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* A constraint is satisfied when it is off by less than this. Two points closer
 * together than this count as one point ("degenerate"). It is an absolute
 * length, so choose units in which your sketch is neither tiny nor huge. */
#define CINCH_EPSILON 1e-4

/* ---- Geometry: everything is made of indexes into the array of variables ---- */

typedef uint32_t cinch_id;

typedef struct { cinch_id x, y; } cinch_point;
typedef struct { cinch_point p0, p1; } cinch_line;
typedef struct { cinch_point center; cinch_id radius; } cinch_circle;
/* Runs counter-clockwise from start to end. Nothing ties the two ends to one
 * radius until you add cinch_is_arc(). */
typedef struct { cinch_point center, start, end; } cinch_arc;

/* ---- Constraints ---- */

typedef enum {
    CINCH_LINE_TANGENT_TO_CIRCLE,
    CINCH_CIRCLE_TANGENT_TO_CIRCLE,
    CINCH_DISTANCE,
    CINCH_DISTANCE_VAR,
    CINCH_VERTICAL_DISTANCE,
    CINCH_HORIZONTAL_DISTANCE,
    CINCH_VERTICAL,
    CINCH_HORIZONTAL,
    CINCH_LINES_AT_ANGLE,
    CINCH_FIXED,
    CINCH_SCALAR_EQUAL,
    CINCH_POINTS_COINCIDENT,
    CINCH_CIRCLE_RADIUS,
    CINCH_LINES_EQUAL_LENGTH,
    CINCH_ARC_RADIUS,
    CINCH_ARC,
    CINCH_MIDPOINT,
    CINCH_POINT_LINE_DISTANCE,
    CINCH_VERTICAL_POINT_LINE_DISTANCE,
    CINCH_HORIZONTAL_POINT_LINE_DISTANCE,
    CINCH_SYMMETRIC,
    CINCH_POINT_ARC_COINCIDENT,
    CINCH_ARC_LENGTH,
    CINCH_ARC_ANGLE,
    CINCH_POINTS_AT_ANGLE,
    CINCH_LINE_TANGENT_TO_ARC, /* not in the original */
    CINCH_KIND_COUNT
} cinch_kind;

typedef enum {
    CINCH_SIDE_AUTO, /* whichever the starting values are nearer to */
    CINCH_LEFT,      /* the centre is left of the line, looking from p0 to p1 */
    CINCH_RIGHT,
    CINCH_EXTERIOR,  /* the circles touch from outside */
    CINCH_INTERIOR   /* one circle is inside the other */
} cinch_side;

/* Make these with the functions below, then change priority or weight if you
 * need to. */
typedef struct {
    cinch_kind kind;
    cinch_side side;
    cinch_id vars[8];
    double value;      /* a length, or an angle in radians */
    uint32_t priority; /* 0 is the most important; larger numbers give way first */
    double weight;     /* how hard to pull when not everything can be met; > 0 */
} cinch_constraint;

#define CINCH_PI 3.14159265358979323846
#define CINCH_DEGREES(d) ((d) * (CINCH_PI / 180.0))

cinch_constraint cinch_fixed(cinch_id v, double value);
cinch_constraint cinch_equal(cinch_id a, cinch_id b);
cinch_constraint cinch_coincident(cinch_point a, cinch_point b);
cinch_constraint cinch_horizontal(cinch_line l);
cinch_constraint cinch_vertical(cinch_line l);
cinch_constraint cinch_distance(cinch_point a, cinch_point b, double d);
cinch_constraint cinch_distance_var(cinch_point a, cinch_point b, cinch_id d);
cinch_constraint cinch_horizontal_distance(cinch_point a, cinch_point b, double d); /* a.x - b.x = d */
cinch_constraint cinch_vertical_distance(cinch_point a, cinch_point b, double d);   /* a.y - b.y = d */
cinch_constraint cinch_equal_length(cinch_line a, cinch_line b);
cinch_constraint cinch_parallel(cinch_line a, cinch_line b);
cinch_constraint cinch_perpendicular(cinch_line a, cinch_line b);
/* Lines have no direction here: an angle and that angle + 180 degrees are the
 * same constraint. Use cinch_points_at_angle() where direction matters. */
cinch_constraint cinch_lines_at_angle(cinch_line a, cinch_line b, double radians);
/* The counter-clockwise turn from corner->a to corner->b. */
cinch_constraint cinch_points_at_angle(cinch_point corner, cinch_point a, cinch_point b, double radians);
cinch_constraint cinch_midpoint(cinch_line l, cinch_point mid);
/* Signed: positive when p is left of the line, looking from p0 to p1. */
cinch_constraint cinch_point_line_distance(cinch_point p, cinch_line l, double d);
/* The same, measured straight up or straight right from the line to p. */
cinch_constraint cinch_vertical_point_line_distance(cinch_point p, cinch_line l, double d);
cinch_constraint cinch_horizontal_point_line_distance(cinch_point p, cinch_line l, double d);
cinch_constraint cinch_symmetric(cinch_line mirror, cinch_point a, cinch_point b);
cinch_constraint cinch_circle_radius(cinch_circle c, double r);
cinch_constraint cinch_line_tangent_to_circle(cinch_line l, cinch_circle c, cinch_side side);
cinch_constraint cinch_circle_tangent_to_circle(cinch_circle a, cinch_circle b, cinch_side side);
/* Both ends are equally far from the centre. */
cinch_constraint cinch_is_arc(cinch_arc a);
cinch_constraint cinch_arc_radius(cinch_arc a, double r);
cinch_constraint cinch_arc_length(cinch_arc a, double length);
cinch_constraint cinch_arc_angle(cinch_arc a, double radians);
/* On the arc itself, not only on its circle. */
cinch_constraint cinch_point_on_arc(cinch_point p, cinch_arc a);
/* The line touches the circle that the arc is part of. */
cinch_constraint cinch_line_tangent_to_arc(cinch_line l, cinch_arc a, cinch_side side);

/* Tangency where two things meet at `joint`, an end of both. The first takes
 * the arc's centre, the second both centres. Prefer these for a fillet:
 * cinch_line_tangent_to_arc() is singular when the joint is already shared. */
cinch_constraint cinch_line_arc_joint(cinch_line l, cinch_point center, cinch_point joint);
cinch_constraint cinch_arc_arc_joint(cinch_point center_a, cinch_point center_b, cinch_point joint);

/* These need two constraints each. */
void cinch_point_bisects_arc(cinch_arc a, cinch_point p, cinch_constraint out[2]);
void cinch_parallel_at_distance(cinch_line a, cinch_line b, double d, cinch_constraint out[2]);
/* The same centre and radius. The arc still needs its own cinch_is_arc(). */
void cinch_circle_matches_arc(cinch_circle c, cinch_arc a, cinch_constraint out[2]);

/* How many entries of vars[] a kind uses, its name, and how many equations it
 * stands for (1 or 2). */
unsigned cinch_var_count(cinch_kind kind);
unsigned cinch_equation_count(cinch_kind kind);
const char *cinch_kind_name(cinch_kind kind);

/* How far off a constraint is, 0 when met. Writes cinch_equation_count() numbers.
 * If derivatives is not NULL, derivatives[i][k] is how out[i] changes with
 * vars[k]. The side must not be CINCH_SIDE_AUTO for the tangent kinds.
 * Returns false if the shape is degenerate, e.g. an angle to a line of length 0. */
bool cinch_residual(const cinch_constraint *c, const double *values, double out[2],
                    double derivatives[2][8]);

/* ---- Solving ---- */

typedef struct {
    uint32_t max_iterations;
    double residual_tolerance; /* done when no equation is off by more than this */
    double step_tolerance;     /* or when no variable moves by more than this */
    double initial_lambda;     /* damping at the start */
    bool analyze;              /* fill in degrees_of_freedom, free and problems */
} cinch_config;

cinch_config cinch_default_config(void); /* 35, 1e-8, 1e-12, 1e-9, true */

typedef enum {
    CINCH_OK,
    CINCH_OUT_OF_MEMORY,
    CINCH_BAD_VARIABLE, /* a constraint refers to a variable that does not exist */
    CINCH_BAD_NUMBER,   /* a value, weight or setting is not finite or not in range */
    CINCH_BAD_KIND      /* an unknown kind, or a side that does not suit it */
} cinch_status;

const char *cinch_status_name(cinch_status s);

typedef enum {
    CINCH_WARN_DEGENERATE,         /* two points (nearly) overlapped along the way */
    CINCH_WARN_USE_PARALLEL,       /* cinch_lines_at_angle with 0, 180 or 360 degrees */
    CINCH_WARN_USE_PERPENDICULAR   /* cinch_lines_at_angle with 90 or -90 degrees */
} cinch_warning_kind;

typedef struct {
    cinch_warning_kind kind;
    uint32_t constraint;
} cinch_warning;

typedef enum {
    CINCH_REDUNDANT,        /* the others already imply it: harmless, removable */
    CINCH_PARTLY_REDUNDANT, /* the others imply one of its two equations */
    CINCH_CONFLICTING       /* it cannot be met together with the others */
} cinch_problem_kind;

/* `constraint` is the later one (the lowest priority, then the highest index);
 * `others` are what it repeats or contradicts. If this is the only problem, removing
 * any one of them usually solves it. Where problems overlap, the lists can name more
 * than is needed: fix one and solve again. */
typedef struct {
    cinch_problem_kind kind;
    uint32_t constraint;
    const uint32_t *others;
    size_t other_count;
} cinch_problem;

typedef struct {
    /* No constraint that was used is off by CINCH_EPSILON or more. This is the one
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

    const cinch_warning *warnings;
    size_t warning_count;

    /* With config.analyze. All of it holds for the solved shape: a sketch in a
     * special position can have more freedom or more redundancy than usual. */
    uint32_t degrees_of_freedom;
    const cinch_id *free;     /* variables that can still move */
    size_t free_count;
    /* About all the constraints that were used, or, if a level was left out, about
     * the attempt that included it. */
    const cinch_problem *problems;
    size_t problem_count;

    void *memory;
} cinch_result;

/* Solves in place. `values` holds the starting values and gets the solution; it is
 * untouched unless the result is CINCH_OK. `config` may be NULL. Call
 * cinch_result_free() on the result afterwards, whatever was returned.
 * There is no global state: threads may solve different sketches at once. */
cinch_status cinch_solve(const cinch_constraint *constraints, size_t constraint_count,
                         double *values, size_t value_count,
                         const cinch_config *config, cinch_result *result);

void cinch_result_free(cinch_result *result);

#ifdef __cplusplus
}
#endif
#endif
