/* ezpz-c: a 2D geometric constraint solver in C17. See ezpz.h.
 * A port of KittyCAD's ezpz 0.2.29. MIT licence, see LICENSE. */
#include "ezpz.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NONE UINT32_MAX

/* ==== Numbers that carry their derivatives ================================
 *
 * No constraint involves more than 8 variables, so a number together with how
 * it changes with each of them has a fixed size. Writing the residuals in these
 * gives exact derivatives without a second set of formulas. */

typedef struct { double v, d[8]; } dual;
typedef struct { dual x, y; } vec;

/* The result has value v and changes by a per unit of p and b per unit of q. */
static inline dual chain(double v, double a, dual p, double b, dual q)
{
    dual r;
    r.v = v;
    for (int i = 0; i < 8; i++) r.d[i] = a * p.d[i] + b * q.d[i];
    return r;
}

static inline dual add(dual a, dual b) { return chain(a.v + b.v, 1, a, 1, b); }
static inline dual sub(dual a, dual b) { return chain(a.v - b.v, 1, a, -1, b); }
static inline dual mul(dual a, dual b) { return chain(a.v * b.v, b.v, a, a.v, b); }
static inline dual quo(dual a, dual b)
{
    return chain(a.v / b.v, 1 / b.v, a, -a.v / (b.v * b.v), b);
}
static inline dual scale(dual a, double k)
{
    a.v *= k;
    for (int i = 0; i < 8; i++) a.d[i] *= k;
    return a;
}
static inline dual plus(dual a, double k) { a.v += k; return a; }
static inline dual absolute(dual a) { return a.v < 0 ? scale(a, -1) : a; }

static inline vec vsub(vec a, vec b) { return (vec){sub(a.x, b.x), sub(a.y, b.y)}; }
static inline vec vmul(vec a, dual k) { return (vec){mul(a.x, k), mul(a.y, k)}; }
static inline dual dot(vec a, vec b) { return add(mul(a.x, b.x), mul(a.y, b.y)); }
static inline dual cross(vec a, vec b) { return sub(mul(a.x, b.y), mul(a.y, b.x)); }

/* At length 0 the derivative does not exist; it is taken as 0 there. */
static inline dual length(vec a)
{
    double h = hypot(a.x.v, a.y.v);
    return h > 0 ? chain(h, a.x.v / h, a.x, a.y.v / h, a.y) : chain(0, 0, a.x, 0, a.y);
}

static double positive_mod(double x, double m)
{
    double r = fmod(x, m);
    return r < 0 ? r + m : r;
}

/* ==== Kinds of constraint ================================================= */

static const struct { const char *name; unsigned char vars, equations; } KINDS[] = {
    [EZPZ_LINE_TANGENT_TO_CIRCLE] = {"line_tangent_to_circle", 7, 1},
    [EZPZ_CIRCLE_TANGENT_TO_CIRCLE] = {"circle_tangent_to_circle", 6, 1},
    [EZPZ_DISTANCE] = {"distance", 4, 1},
    [EZPZ_DISTANCE_VAR] = {"distance_var", 5, 1},
    [EZPZ_VERTICAL_DISTANCE] = {"vertical_distance", 2, 1},
    [EZPZ_HORIZONTAL_DISTANCE] = {"horizontal_distance", 2, 1},
    [EZPZ_VERTICAL] = {"vertical", 2, 1},
    [EZPZ_HORIZONTAL] = {"horizontal", 2, 1},
    [EZPZ_LINES_AT_ANGLE] = {"lines_at_angle", 8, 1},
    [EZPZ_FIXED] = {"fixed", 1, 1},
    [EZPZ_SCALAR_EQUAL] = {"scalar_equal", 2, 1},
    [EZPZ_POINTS_COINCIDENT] = {"points_coincident", 4, 2},
    [EZPZ_CIRCLE_RADIUS] = {"circle_radius", 1, 1},
    [EZPZ_LINES_EQUAL_LENGTH] = {"lines_equal_length", 8, 1},
    [EZPZ_ARC_RADIUS] = {"arc_radius", 6, 2},
    [EZPZ_ARC] = {"arc", 6, 1},
    [EZPZ_MIDPOINT] = {"midpoint", 6, 2},
    [EZPZ_POINT_LINE_DISTANCE] = {"point_line_distance", 6, 1},
    [EZPZ_VERTICAL_POINT_LINE_DISTANCE] = {"vertical_point_line_distance", 6, 1},
    [EZPZ_HORIZONTAL_POINT_LINE_DISTANCE] = {"horizontal_point_line_distance", 6, 1},
    [EZPZ_SYMMETRIC] = {"symmetric", 8, 2},
    [EZPZ_POINT_ARC_COINCIDENT] = {"point_arc_coincident", 8, 2},
    [EZPZ_ARC_LENGTH] = {"arc_length", 6, 2},
    [EZPZ_ARC_ANGLE] = {"arc_angle", 6, 1},
    [EZPZ_POINTS_AT_ANGLE] = {"points_at_angle", 6, 1},
    [EZPZ_LINE_TANGENT_TO_ARC] = {"line_tangent_to_arc", 8, 1},
};

static bool known(ezpz_kind k) { return (unsigned)k < EZPZ_KIND_COUNT; }
unsigned ezpz_var_count(ezpz_kind k) { return known(k) ? KINDS[k].vars : 0; }
unsigned ezpz_equation_count(ezpz_kind k) { return known(k) ? KINDS[k].equations : 0; }
const char *ezpz_kind_name(ezpz_kind k) { return known(k) ? KINDS[k].name : "unknown"; }

/* Which of a constraint's variables appear in an equation, as bits. Kinds that
 * treat x and y separately would otherwise tie them together for no reason. */
static unsigned used_vars(ezpz_kind k, unsigned equation)
{
    switch (k) {
    case EZPZ_POINTS_COINCIDENT: return equation ? 0x0a : 0x05;
    case EZPZ_MIDPOINT: return equation ? 0x2a : 0x15;
    case EZPZ_ARC_RADIUS: return equation ? 0x33 : 0x0f;
    default: return (1u << KINDS[k].vars) - 1;
    }
}

/* ---- Making them ---- */

static ezpz_constraint make(ezpz_kind kind, double value, unsigned count, const ezpz_id *vars)
{
    ezpz_constraint c = {.kind = kind, .value = value, .weight = 1};
    memcpy(c.vars, vars, count * sizeof *vars);
    return c;
}
#define COUNT(...) (sizeof((ezpz_id[]){__VA_ARGS__}) / sizeof(ezpz_id))
#define MAKE(kind, value, ...) make(kind, value, COUNT(__VA_ARGS__), (ezpz_id[]){__VA_ARGS__})
#define P(p) (p).x, (p).y
#define L(l) P((l).p0), P((l).p1)
#define A(a) P((a).center), P((a).start), P((a).end)

ezpz_constraint ezpz_fixed(ezpz_id v, double value) { return MAKE(EZPZ_FIXED, value, v); }
ezpz_constraint ezpz_equal(ezpz_id a, ezpz_id b) { return MAKE(EZPZ_SCALAR_EQUAL, 0, a, b); }
ezpz_constraint ezpz_coincident(ezpz_point a, ezpz_point b)
{
    return MAKE(EZPZ_POINTS_COINCIDENT, 0, P(a), P(b));
}
ezpz_constraint ezpz_horizontal(ezpz_line l) { return MAKE(EZPZ_HORIZONTAL, 0, l.p0.y, l.p1.y); }
ezpz_constraint ezpz_vertical(ezpz_line l) { return MAKE(EZPZ_VERTICAL, 0, l.p0.x, l.p1.x); }
ezpz_constraint ezpz_distance(ezpz_point a, ezpz_point b, double d)
{
    return MAKE(EZPZ_DISTANCE, d, P(a), P(b));
}
ezpz_constraint ezpz_distance_var(ezpz_point a, ezpz_point b, ezpz_id d)
{
    return MAKE(EZPZ_DISTANCE_VAR, 0, P(a), P(b), d);
}
ezpz_constraint ezpz_horizontal_distance(ezpz_point a, ezpz_point b, double d)
{
    return MAKE(EZPZ_HORIZONTAL_DISTANCE, d, a.x, b.x);
}
ezpz_constraint ezpz_vertical_distance(ezpz_point a, ezpz_point b, double d)
{
    return MAKE(EZPZ_VERTICAL_DISTANCE, d, a.y, b.y);
}
ezpz_constraint ezpz_equal_length(ezpz_line a, ezpz_line b)
{
    return MAKE(EZPZ_LINES_EQUAL_LENGTH, 0, L(a), L(b));
}
ezpz_constraint ezpz_lines_at_angle(ezpz_line a, ezpz_line b, double radians)
{
    return MAKE(EZPZ_LINES_AT_ANGLE, radians, L(a), L(b));
}
ezpz_constraint ezpz_parallel(ezpz_line a, ezpz_line b)
{
    return ezpz_lines_at_angle(a, b, 0);
}
ezpz_constraint ezpz_perpendicular(ezpz_line a, ezpz_line b)
{
    return ezpz_lines_at_angle(a, b, EZPZ_PI / 2);
}
ezpz_constraint ezpz_points_at_angle(ezpz_point corner, ezpz_point a, ezpz_point b, double radians)
{
    return MAKE(EZPZ_POINTS_AT_ANGLE, radians, P(corner), P(a), P(b));
}
ezpz_constraint ezpz_midpoint(ezpz_line l, ezpz_point mid)
{
    return MAKE(EZPZ_MIDPOINT, 0, L(l), P(mid));
}
ezpz_constraint ezpz_point_line_distance(ezpz_point p, ezpz_line l, double d)
{
    return MAKE(EZPZ_POINT_LINE_DISTANCE, d, P(p), L(l));
}
ezpz_constraint ezpz_vertical_point_line_distance(ezpz_point p, ezpz_line l, double d)
{
    return MAKE(EZPZ_VERTICAL_POINT_LINE_DISTANCE, d, P(p), L(l));
}
ezpz_constraint ezpz_horizontal_point_line_distance(ezpz_point p, ezpz_line l, double d)
{
    return MAKE(EZPZ_HORIZONTAL_POINT_LINE_DISTANCE, d, P(p), L(l));
}
ezpz_constraint ezpz_symmetric(ezpz_line mirror, ezpz_point a, ezpz_point b)
{
    return MAKE(EZPZ_SYMMETRIC, 0, L(mirror), P(a), P(b));
}
ezpz_constraint ezpz_circle_radius(ezpz_circle c, double r)
{
    return MAKE(EZPZ_CIRCLE_RADIUS, r, c.radius);
}
ezpz_constraint ezpz_line_tangent_to_circle(ezpz_line l, ezpz_circle c, ezpz_side side)
{
    ezpz_constraint r = MAKE(EZPZ_LINE_TANGENT_TO_CIRCLE, 0, L(l), P(c.center), c.radius);
    r.side = side;
    return r;
}
ezpz_constraint ezpz_circle_tangent_to_circle(ezpz_circle a, ezpz_circle b, ezpz_side side)
{
    ezpz_constraint r = MAKE(EZPZ_CIRCLE_TANGENT_TO_CIRCLE, 0, P(a.center), a.radius,
                             P(b.center), b.radius);
    r.side = side;
    return r;
}
ezpz_constraint ezpz_is_arc(ezpz_arc a) { return MAKE(EZPZ_ARC, 0, A(a)); }
ezpz_constraint ezpz_arc_radius(ezpz_arc a, double r) { return MAKE(EZPZ_ARC_RADIUS, r, A(a)); }
ezpz_constraint ezpz_arc_length(ezpz_arc a, double d) { return MAKE(EZPZ_ARC_LENGTH, d, A(a)); }
ezpz_constraint ezpz_arc_angle(ezpz_arc a, double radians)
{
    return MAKE(EZPZ_ARC_ANGLE, radians, A(a));
}
ezpz_constraint ezpz_point_on_arc(ezpz_point p, ezpz_arc a)
{
    return MAKE(EZPZ_POINT_ARC_COINCIDENT, 0, A(a), P(p));
}
ezpz_constraint ezpz_line_tangent_to_arc(ezpz_line l, ezpz_arc a, ezpz_side side)
{
    ezpz_constraint r = MAKE(EZPZ_LINE_TANGENT_TO_ARC, 0, L(l), P(a.center), P(a.start));
    r.side = side;
    return r;
}
ezpz_constraint ezpz_line_arc_joint(ezpz_line l, ezpz_point center, ezpz_point joint)
{
    return ezpz_perpendicular(l, (ezpz_line){center, joint});
}
ezpz_constraint ezpz_arc_arc_joint(ezpz_point center_a, ezpz_point center_b, ezpz_point joint)
{
    return ezpz_parallel((ezpz_line){center_a, joint}, (ezpz_line){center_b, joint});
}
void ezpz_point_bisects_arc(ezpz_arc a, ezpz_point p, ezpz_constraint out[2])
{
    out[0] = ezpz_point_on_arc(p, a);
    out[1] = ezpz_symmetric((ezpz_line){a.center, p}, a.start, a.end);
}
void ezpz_parallel_at_distance(ezpz_line a, ezpz_line b, double d, ezpz_constraint out[2])
{
    out[0] = ezpz_parallel(a, b);
    out[1] = ezpz_point_line_distance(a.p0, b, d);
}
void ezpz_circle_matches_arc(ezpz_circle c, ezpz_arc a, ezpz_constraint out[2])
{
    out[0] = ezpz_coincident(c.center, a.center);
    out[1] = ezpz_distance_var(a.center, a.start, c.radius);
}
#undef P
#undef L
#undef A

/* ---- How far off they are ---- */

/* cross(u, v turned back by the angle), divided by the mean length: 0 when the
 * angle from u to v is right, and in units of length. */
static bool angle_between(vec u, vec v, double angle, dual *out)
{
    dual lu = length(u), lv = length(v);
    if (lu.v <= EZPZ_EPSILON || lv.v <= EZPZ_EPSILON) return false;
    /* Exact for the two common angles, where cos(pi/2) would not quite be 0. */
    double s = angle == EZPZ_PI / 2 ? 1 : sin(angle), c = angle == EZPZ_PI / 2 ? 0 : cos(angle);
    vec back = {add(scale(v.x, c), scale(v.y, s)), sub(scale(v.y, c), scale(v.x, s))};
    *out = quo(cross(u, back), scale(add(lu, lv), 0.5));
    return true;
}

/* Returns false if the shape is degenerate. Then whatever cannot be computed is 0:
 * the derivatives, and for some kinds the residual too. */
static bool evaluate(const ezpz_constraint *c, const double *x, dual out[2])
{
    dual q[8];
    memset(q, 0, sizeof q);
    unsigned count = KINDS[c->kind].vars;
    for (unsigned i = 0; i < count; i++) {
        q[i].v = x[c->vars[i]];
        q[i].d[i] = 1;
    }
    const vec *pt = (const vec *)q; /* variables 0,1 / 2,3 / 4,5 / 6,7 as points */
    memset(out, 0, 2 * sizeof *out);

    switch (c->kind) {
    case EZPZ_FIXED:
    case EZPZ_CIRCLE_RADIUS:
        out[0] = plus(q[0], -c->value);
        return true;

    case EZPZ_SCALAR_EQUAL:
    case EZPZ_VERTICAL:
    case EZPZ_HORIZONTAL:
    case EZPZ_VERTICAL_DISTANCE:
    case EZPZ_HORIZONTAL_DISTANCE:
        out[0] = plus(sub(q[0], q[1]), -c->value);
        return true;

    case EZPZ_POINTS_COINCIDENT:
        out[0] = sub(q[0], q[2]);
        out[1] = sub(q[1], q[3]);
        return true;

    case EZPZ_MIDPOINT:
        out[0] = sub(q[4], scale(add(q[0], q[2]), 0.5));
        out[1] = sub(q[5], scale(add(q[1], q[3]), 0.5));
        return true;

    case EZPZ_DISTANCE:
    case EZPZ_DISTANCE_VAR: {
        dual d = length(vsub(pt[0], pt[1]));
        double target = c->kind == EZPZ_DISTANCE ? c->value : q[4].v;
        if (d.v < EZPZ_EPSILON) {
            out[0].v = d.v - target;
            return false;
        }
        out[0] = c->kind == EZPZ_DISTANCE ? plus(d, -target) : sub(d, q[4]);
        return true;
    }

    case EZPZ_LINES_EQUAL_LENGTH:
    case EZPZ_ARC: {
        bool arc = c->kind == EZPZ_ARC;
        dual a = length(arc ? vsub(pt[1], pt[0]) : vsub(pt[1], pt[0]));
        dual b = length(arc ? vsub(pt[2], pt[0]) : vsub(pt[3], pt[2]));
        if (a.v < EZPZ_EPSILON || b.v < EZPZ_EPSILON) {
            out[0].v = a.v - b.v;
            return false;
        }
        out[0] = sub(a, b);
        return true;
    }

    case EZPZ_ARC_RADIUS: {
        bool good = true;
        for (int i = 0; i < 2; i++) {
            dual d = length(vsub(pt[1 + i], pt[0]));
            if (d.v < EZPZ_EPSILON) {
                out[i].v = d.v - c->value;
                good = false;
            } else {
                out[i] = plus(d, -c->value);
            }
        }
        return good;
    }

    case EZPZ_LINE_TANGENT_TO_CIRCLE:
    case EZPZ_LINE_TANGENT_TO_ARC: {
        vec u = vsub(pt[1], pt[0]);
        dual len = length(u), r;
        if (len.v <= EZPZ_EPSILON) return false;
        if (c->kind == EZPZ_LINE_TANGENT_TO_CIRCLE) {
            r = absolute(q[6]);
        } else {
            r = length(vsub(pt[3], pt[2]));
            if (r.v <= EZPZ_EPSILON) return false;
        }
        dual d = quo(cross(u, vsub(pt[2], pt[0])), len);
        out[0] = sub(c->side == EZPZ_RIGHT ? scale(d, -1) : d, r);
        return true;
    }

    case EZPZ_CIRCLE_TANGENT_TO_CIRCLE: {
        dual d = length(vsub((vec){q[0], q[1]}, (vec){q[3], q[4]}));
        dual ra = absolute(q[2]), rb = absolute(q[5]);
        dual want = c->side == EZPZ_INTERIOR ? absolute(sub(ra, rb)) : add(ra, rb);
        if (d.v <= EZPZ_EPSILON) {
            out[0].v = want.v - d.v;
            return false;
        }
        out[0] = sub(want, d);
        return true;
    }

    case EZPZ_LINES_AT_ANGLE:
        return angle_between(vsub(pt[1], pt[0]), vsub(pt[3], pt[2]), c->value, &out[0]);

    case EZPZ_ARC_ANGLE:
        return angle_between(vsub(pt[1], pt[0]), vsub(pt[2], pt[0]), c->value, &out[0]);

    case EZPZ_POINTS_AT_ANGLE: {
        vec u = vsub(pt[1], pt[0]), v = vsub(pt[2], pt[0]);
        dual lu = length(u), lv = length(v);
        if (lu.v <= EZPZ_EPSILON || lv.v <= EZPZ_EPSILON) return false;
        dual y = cross(u, v), z = dot(u, v);
        double n = y.v * y.v + z.v * z.v;
        double turn = atan2(y.v, z.v) - c->value;
        turn = positive_mod(turn + EZPZ_PI, 2 * EZPZ_PI) - EZPZ_PI;
        dual off = chain(turn, z.v / n, y, -y.v / n, z);
        out[0] = mul(off, scale(add(lu, lv), 0.5));
        return true;
    }

    case EZPZ_POINT_LINE_DISTANCE: {
        vec u = vsub(pt[2], pt[1]);
        dual len = length(u);
        if (len.v < EZPZ_EPSILON) return false;
        out[0] = plus(quo(cross(u, vsub(pt[0], pt[1])), len), -c->value);
        return true;
    }

    case EZPZ_VERTICAL_POINT_LINE_DISTANCE:
    case EZPZ_HORIZONTAL_POINT_LINE_DISTANCE: {
        vec u = vsub(pt[2], pt[1]), a = vsub(pt[0], pt[1]);
        bool up = c->kind == EZPZ_VERTICAL_POINT_LINE_DISTANCE;
        dual run = up ? u.x : u.y, rise = up ? u.y : u.x;
        if (fabs(run.v) <= EZPZ_EPSILON) return false;
        dual along = up ? a.x : a.y, across = up ? a.y : a.x;
        out[0] = plus(sub(across, mul(quo(rise, run), along)), -c->value);
        return true;
    }

    case EZPZ_SYMMETRIC: {
        /* Mirror a in the line through pt[0] and pt[1]; that should be b. */
        vec u = vsub(pt[1], pt[0]), a = vsub(pt[2], pt[0]), b = vsub(pt[3], pt[0]);
        if (length(u).v <= EZPZ_EPSILON) return false;
        vec along = vmul(u, quo(dot(a, u), dot(u, u)));
        out[0] = sub(sub(scale(along.x, 2), a.x), b.x);
        out[1] = sub(sub(scale(along.y, 2), a.y), b.y);
        return true;
    }

    case EZPZ_POINT_ARC_COINCIDENT: {
        vec s = vsub(pt[1], pt[0]), e = vsub(pt[2], pt[0]), p = vsub(pt[3], pt[0]);
        dual r = length(s), re = length(e), rp = length(p);
        if (r.v < EZPZ_EPSILON || re.v < EZPZ_EPSILON || rp.v < EZPZ_EPSILON) return false;
        e = vmul(e, quo(r, re)); /* the end, as if it were on the start's circle */
        double to_p = positive_mod(atan2(cross(s, p).v, dot(s, p).v), 2 * EZPZ_PI);
        double to_e = positive_mod(atan2(cross(s, e).v, dot(s, e).v), 2 * EZPZ_PI);
        vec off;
        if (to_p < to_e) {
            off = vmul(p, plus(quo(r, rp), -1));
        } else {
            vec from_e = vsub(e, p), from_s = vsub(s, p);
            off = dot(from_e, from_e).v < dot(from_s, from_s).v ? from_e : from_s;
        }
        out[0] = off.x;
        out[1] = off.y;
        return true;
    }

    case EZPZ_ARC_LENGTH: {
        /* The end should be the start turned by length / radius. */
        vec s = vsub(pt[1], pt[0]), e = vsub(pt[2], pt[0]);
        dual r = length(s);
        if (r.v <= EZPZ_EPSILON) return false;
        double turn = c->value / r.v, by_r = -turn / r.v;
        dual co = chain(cos(turn), -sin(turn) * by_r, r, 0, r);
        dual si = chain(sin(turn), cos(turn) * by_r, r, 0, r);
        out[0] = sub(e.x, sub(mul(co, s.x), mul(si, s.y)));
        out[1] = sub(e.y, add(mul(si, s.x), mul(co, s.y)));
        return true;
    }

    case EZPZ_KIND_COUNT:
        break;
    }
    return true;
}

bool ezpz_residual(const ezpz_constraint *c, const double *values, double out[2],
                   double derivatives[2][8])
{
    dual r[2];
    bool good = evaluate(c, values, r);
    for (unsigned i = 0; i < KINDS[c->kind].equations; i++) {
        out[i] = r[i].v;
        if (derivatives) memcpy(derivatives[i], r[i].d, sizeof r[i].d);
    }
    return good;
}

/* Settle which side a tangency is on, from the starting values. */
static void choose_side(ezpz_constraint *c, const double *x)
{
    if (c->side != EZPZ_SIDE_AUTO) return;
    const ezpz_id *v = c->vars;
    if (c->kind == EZPZ_LINE_TANGENT_TO_CIRCLE || c->kind == EZPZ_LINE_TANGENT_TO_ARC) {
        double turn = (x[v[2]] - x[v[0]]) * (x[v[5]] - x[v[1]]) -
                      (x[v[3]] - x[v[1]]) * (x[v[4]] - x[v[0]]);
        c->side = turn >= 0 ? EZPZ_LEFT : EZPZ_RIGHT;
    } else if (c->kind == EZPZ_CIRCLE_TANGENT_TO_CIRCLE) {
        double d = hypot(x[v[0]] - x[v[3]], x[v[1]] - x[v[4]]);
        double ra = fabs(x[v[2]]), rb = fabs(x[v[5]]);
        c->side = fabs(fabs(ra - rb) - d) < fabs(ra + rb - d) ? EZPZ_INTERIOR : EZPZ_EXTERIOR;
    }
}

/* ==== Memory ==============================================================
 *
 * Everything belonging to one attempt is freed together. */

typedef struct block { struct block *next; max_align_t data[]; } block;
typedef struct { block *blocks; bool failed; } arena;

static void *take(arena *a, size_t count, size_t size)
{
    if (a->failed) return NULL;
    if (count > (SIZE_MAX - sizeof(block)) / size) {
        a->failed = true;
        return NULL;
    }
    block *b = calloc(1, sizeof(block) + count * size);
    if (!b) {
        a->failed = true;
        return NULL;
    }
    b->next = a->blocks;
    a->blocks = b;
    return b->data;
}
#define TAKE(a, count, type) ((type *)take(a, count, sizeof(type)))

static void release(arena *a)
{
    while (a->blocks) {
        block *next = a->blocks->next;
        free(a->blocks);
        a->blocks = next;
    }
}

/* ==== One attempt =========================================================
 *
 * Variables are columns, equations are rows. `at` renumbers the columns so that
 * factoring keeps the matrix sparse. L is the pattern of the Cholesky factor of
 * J'J + lambda I, by column, diagonal first, rows ascending; row_* gives the same
 * entries by row. The QR factor of J fits in the same pattern. */

typedef struct {
    arena *mem;
    uint32_t n, m, count;
    const ezpz_constraint *c; /* by priority, then in the caller's order */
    const uint32_t *id;       /* their indexes in the caller's array */

    uint32_t *first_row;                /* count + 1: the rows of a constraint */
    uint32_t *owner;                    /* m: the constraint of a row */
    unsigned char *mask;                /* m: which of the 8 variables a row uses */
    bool *degenerate, *was_degenerate;  /* count: at the current values, or ever */

    double *r, (*j)[8];       /* m: residuals and derivatives, without weights */
    double *r_try, (*j_try)[8];
    bool *degenerate_try;

    uint32_t *at, *var;       /* n: column of a variable, variable of a column */
    uint32_t *parent;         /* n: elimination tree */
    uint32_t *start;          /* m: the first column of a row, or NONE */

    size_t *lp;               /* n + 1 */
    uint32_t *li;
    size_t *row_p, *row_at;   /* where row k's entries are listed; their place in li */
    uint32_t *row_col;

    size_t *pair_p, *pair;    /* m + 1; where each product of two derivatives goes */
    double *a, *l;            /* the matrix and its factor */
    double *b, *step, *work;  /* n */
} attempt;

/* Neighbours of each variable: those it shares an equation with. */
static void find_neighbours(attempt *t, arena *mem, size_t **out_p, uint32_t **out)
{
    uint32_t n = t->n;
    size_t *rows_p = TAKE(mem, (size_t)n + 2, size_t);
    size_t *p = TAKE(mem, (size_t)n + 1, size_t);
    uint32_t *rows = TAKE(mem, (size_t)t->m * 8, uint32_t);
    uint32_t *seen = TAKE(mem, n, uint32_t);
    if (mem->failed) return;

    for (uint32_t i = 0; i < t->m; i++)
        for (unsigned k = 0; k < 8; k++)
            if (t->mask[i] >> k & 1) rows_p[t->c[t->owner[i]].vars[k] + 2]++;
    for (uint32_t v = 0; v < n; v++) rows_p[v + 2] += rows_p[v + 1];
    for (uint32_t i = 0; i < t->m; i++)
        for (unsigned k = 0; k < 8; k++)
            if (t->mask[i] >> k & 1) rows[rows_p[t->c[t->owner[i]].vars[k] + 1]++] = i;

    uint32_t *list = NULL;
    for (int pass = 0; pass < 2; pass++) {
        size_t used = 0;
        memset(seen, 0xff, n * sizeof *seen);
        for (uint32_t v = 0; v < n; v++) {
            p[v] = used;
            seen[v] = v;
            for (size_t q = rows_p[v]; q < rows_p[v + 1]; q++) {
                uint32_t i = rows[q];
                for (unsigned k = 0; k < 8; k++) {
                    if (!(t->mask[i] >> k & 1)) continue;
                    uint32_t u = t->c[t->owner[i]].vars[k];
                    if (seen[u] == v) continue;
                    seen[u] = v;
                    if (list) list[used] = u;
                    used++;
                }
            }
        }
        p[n] = used;
        if (pass == 0 && !(list = TAKE(mem, used + 1, uint32_t))) return;
    }
    *out_p = p;
    *out = list;
}

/* Choose the order of the columns: always the variable with the fewest neighbours
 * next. Eliminating a variable makes its neighbours neighbours of each other; that
 * group is kept as one "element" instead of as separate pairs. */
static void choose_order(attempt *t, arena *mem, const size_t *p, const uint32_t *neighbours)
{
    uint32_t n = t->n;
    uint32_t *vars = TAKE(mem, p[n] + 1, uint32_t), *elements = TAKE(mem, p[n] + 1, uint32_t);
    uint32_t *var_count = TAKE(mem, n, uint32_t), *element_count = TAKE(mem, n, uint32_t);
    uint32_t *degree = TAKE(mem, n, uint32_t), *head = TAKE(mem, n, uint32_t);
    uint32_t *next = TAKE(mem, n, uint32_t), *previous = TAKE(mem, n, uint32_t);
    uint32_t *mark = TAKE(mem, n, uint32_t), *left = TAKE(mem, n, uint32_t);
    uint32_t *left_mark = TAKE(mem, n, uint32_t), *size = TAKE(mem, n, uint32_t);
    uint32_t *found = TAKE(mem, n, uint32_t);
    uint32_t **member = TAKE(mem, n, uint32_t *);
    bool *gone = TAKE(mem, n, bool);
    if (mem->failed) return;
    memcpy(vars, neighbours, p[n] * sizeof *vars);
    memset(head, 0xff, n * sizeof *head);

#define LINK(v)                                   \
    do {                                          \
        uint32_t h_ = head[degree[v]];            \
        next[v] = h_;                             \
        previous[v] = NONE;                       \
        if (h_ != NONE) previous[h_] = v;         \
        head[degree[v]] = v;                      \
    } while (0)

    for (uint32_t v = n; v-- > 0;) {
        var_count[v] = degree[v] = (uint32_t)(p[v + 1] - p[v]);
        LINK(v);
    }
    uint32_t low = 0;
    for (uint32_t k = 0; k < n; k++) {
        while (head[low] == NONE) low++;
        uint32_t v = head[low], stamp = k + 1, total = 0;
        head[low] = next[v];
        if (next[v] != NONE) previous[next[v]] = NONE;
        t->at[v] = k;
        t->var[k] = v;

        /* What v is still connected to, directly or through elements. */
        mark[v] = stamp;
        for (uint32_t i = 0; i < var_count[v]; i++) {
            uint32_t u = vars[p[v] + i];
            if (mark[u] != stamp) mark[u] = stamp, found[total++] = u;
        }
        for (uint32_t i = 0; i < element_count[v]; i++) {
            uint32_t e = elements[p[v] + i];
            if (gone[e]) continue;
            for (uint32_t q = 0; q < size[e]; q++) {
                uint32_t u = member[e][q];
                if (mark[u] != stamp) mark[u] = stamp, found[total++] = u;
            }
            gone[e] = true;
        }
        size[v] = total;
        member[v] = TAKE(mem, (size_t)total + 1, uint32_t);
        if (mem->failed) return;
        memcpy(member[v], found, total * sizeof *found);

        /* How much of each neighbouring element lies outside the new one. */
        for (uint32_t i = 0; i < total; i++) {
            uint32_t u = found[i];
            for (uint32_t q = 0; q < element_count[u]; q++) {
                uint32_t e = elements[p[u] + q];
                if (gone[e]) continue;
                if (left_mark[e] != stamp) left_mark[e] = stamp, left[e] = size[e];
                left[e]--;
            }
        }
        for (uint32_t i = 0; i < total; i++) {
            uint32_t u = found[i], kept = 0;
            size_t d = total - 1;
            for (uint32_t q = 0; q < element_count[u]; q++) {
                uint32_t e = elements[p[u] + q];
                if (gone[e] || left[e] == 0) continue;
                elements[p[u] + kept++] = e;
                d += left[e];
            }
            /* There is room: u has just lost v, or an element that v was in. */
            elements[p[u] + kept++] = v;
            element_count[u] = kept;
            kept = 0;
            for (uint32_t q = 0; q < var_count[u]; q++) {
                uint32_t w = vars[p[u] + q];
                if (mark[w] != stamp) vars[p[u] + kept++] = w;
            }
            var_count[u] = kept;
            d += kept;
            if (d > n - 1) d = n - 1;

            if (previous[u] != NONE) next[previous[u]] = next[u];
            else head[degree[u]] = next[u];
            if (next[u] != NONE) previous[next[u]] = previous[u];
            degree[u] = (uint32_t)d;
            LINK(u);
            if (d < low) low = (uint32_t)d;
        }
    }
#undef LINK
}

/* Find where the factor has entries, before computing any of them. */
static void find_pattern(attempt *t, arena *mem, const size_t *p, const uint32_t *neighbours)
{
    uint32_t n = t->n;
    uint32_t *ancestor = TAKE(mem, n, uint32_t), *seen = TAKE(mem, n, uint32_t);
    size_t *next = TAKE(mem, n, size_t);
    t->lp = TAKE(t->mem, (size_t)n + 1, size_t);
    t->row_p = TAKE(t->mem, (size_t)n + 1, size_t);
    if (mem->failed || t->mem->failed) return;

    for (uint32_t k = 0; k < n; k++) {
        t->parent[k] = ancestor[k] = NONE;
        for (size_t q = p[t->var[k]]; q < p[t->var[k] + 1]; q++) {
            uint32_t i = t->at[neighbours[q]];
            while (i != NONE && i < k) {
                uint32_t up = ancestor[i];
                ancestor[i] = k;
                if (up == NONE) t->parent[i] = k;
                i = up;
            }
        }
    }
    /* Row k has an entry in each column on the way from its neighbours up to k. */
    for (int pass = 0; pass < 2; pass++) {
        memset(seen, 0xff, n * sizeof *seen);
        for (uint32_t k = 0; k < n; k++) {
            seen[k] = k;
            if (pass) t->li[next[k]++] = k;
            else next[k]++;
            for (size_t q = p[t->var[k]]; q < p[t->var[k] + 1]; q++)
                for (uint32_t i = t->at[neighbours[q]]; i < k && seen[i] != k; i = t->parent[i]) {
                    seen[i] = k;
                    if (pass) t->li[next[i]] = k;
                    next[i]++;
                    if (!pass) t->row_p[k + 1]++;
                }
        }
        if (pass) break;
        for (uint32_t k = 0; k < n; k++) {
            t->lp[k + 1] = t->lp[k] + next[k];
            next[k] = t->lp[k];
            t->row_p[k + 1] += t->row_p[k];
        }
        if (!(t->li = TAKE(t->mem, t->lp[n], uint32_t))) return;
    }
    t->row_at = TAKE(t->mem, t->row_p[n] + 1, size_t);
    t->row_col = TAKE(t->mem, t->row_p[n] + 1, uint32_t);
    if (t->mem->failed) return;
    for (uint32_t k = 0; k < n; k++) next[k] = t->row_p[k];
    for (uint32_t k = 0; k < n; k++)
        for (size_t q = t->lp[k] + 1; q < t->lp[k + 1]; q++) {
            uint32_t i = t->li[q];
            t->row_col[next[i]] = k;
            t->row_at[next[i]++] = q;
        }
}

static size_t place(const attempt *t, uint32_t row, uint32_t col)
{
    size_t low = t->lp[col], high = t->lp[col + 1] - 1;
    while (low < high) {
        size_t mid = low + (high - low) / 2;
        if (t->li[mid] < row) low = mid + 1;
        else high = mid;
    }
    return low;
}

/* Columns of a row's variables; returns the bits in use. */
static unsigned columns(const attempt *t, uint32_t row, uint32_t col[8])
{
    const ezpz_constraint *c = &t->c[t->owner[row]];
    for (unsigned k = 0; k < 8; k++)
        col[k] = t->mask[row] >> k & 1 ? t->at[c->vars[k]] : NONE;
    return t->mask[row];
}

static bool prepare(attempt *t)
{
    arena *mem = t->mem;
    t->first_row = TAKE(mem, (size_t)t->count + 1, uint32_t);
    if (mem->failed) return false;
    for (uint32_t i = 0; i < t->count; i++)
        t->first_row[i + 1] = t->first_row[i] + KINDS[t->c[i].kind].equations;
    uint32_t n = t->n, m = t->m = t->first_row[t->count];

    t->owner = TAKE(mem, m, uint32_t);
    t->mask = TAKE(mem, m, unsigned char);
    t->start = TAKE(mem, m, uint32_t);
    t->degenerate = TAKE(mem, t->count, bool);
    t->degenerate_try = TAKE(mem, t->count, bool);
    t->was_degenerate = TAKE(mem, t->count, bool);
    t->r = TAKE(mem, m, double);
    t->r_try = TAKE(mem, m, double);
    t->j = take(mem, m, sizeof *t->j);
    t->j_try = take(mem, m, sizeof *t->j_try);
    t->at = TAKE(mem, n, uint32_t);
    t->var = TAKE(mem, n, uint32_t);
    t->parent = TAKE(mem, n, uint32_t);
    t->b = TAKE(mem, n, double);
    t->step = TAKE(mem, n, double);
    t->work = TAKE(mem, n, double);
    t->pair_p = TAKE(mem, (size_t)m + 1, size_t);
    if (mem->failed) return false;
    for (uint32_t i = 0; i < t->count; i++)
        for (uint32_t row = t->first_row[i]; row < t->first_row[i + 1]; row++) {
            t->owner[row] = i;
            t->mask[row] = (unsigned char)used_vars(t->c[i].kind, row - t->first_row[i]);
        }

    arena scratch = {0};
    size_t *p = NULL;
    uint32_t *neighbours = NULL;
    find_neighbours(t, &scratch, &p, &neighbours);
    if (!scratch.failed) choose_order(t, &scratch, p, neighbours);
    if (!scratch.failed) find_pattern(t, &scratch, p, neighbours);
    if (scratch.failed) mem->failed = true;
    release(&scratch);
    if (mem->failed) return false;

    /* Only one of (i, k) and (k, i) is stored, but if a constraint names a variable
     * twice, both orders of that pair count towards the diagonal. */
    for (int pass = 0; pass < 2; pass++) {
        size_t used = 0;
        for (uint32_t row = 0; row < m; row++) {
            uint32_t col[8];
            unsigned bits = columns(t, row, col);
            t->pair_p[row] = used;
            t->start[row] = NONE;
            for (unsigned i = 0; i < 8; i++) {
                if (!(bits >> i & 1)) continue;
                if (col[i] < t->start[row]) t->start[row] = col[i];
                for (unsigned k = 0; k < 8; k++) {
                    if (!(bits >> k & 1) || col[i] < col[k]) continue;
                    if (pass) t->pair[used] = place(t, col[i], col[k]);
                    used++;
                }
            }
        }
        t->pair_p[m] = used;
        if (pass == 0 && !(t->pair = TAKE(mem, used + 1, size_t))) return false;
    }
    t->a = TAKE(mem, t->lp[n] + 1, double);
    t->l = TAKE(mem, t->lp[n] + 1, double);
    return !mem->failed;
}

/* Evaluate every constraint. Returns the sum of squares, weights included. */
static double measure(attempt *t, const double *x, double *r, double (*j)[8], bool *degenerate)
{
    double sum = 0;
    for (uint32_t i = 0; i < t->count; i++) {
        dual out[2];
        degenerate[i] = !evaluate(&t->c[i], x, out);
        if (degenerate[i]) t->was_degenerate[i] = true;
        for (uint32_t row = t->first_row[i], e = 0; row < t->first_row[i + 1]; row++, e++) {
            double w = t->c[i].weight * out[e].v;
            r[row] = out[e].v;
            memcpy(j[row], out[e].d, sizeof out[e].d);
            sum += w * w;
        }
    }
    return sum;
}

/* a = J'J and b = -J'r, weights included. */
static void assemble(attempt *t)
{
    memset(t->a, 0, t->lp[t->n] * sizeof *t->a);
    memset(t->b, 0, t->n * sizeof *t->b);
    for (uint32_t row = 0; row < t->m; row++) {
        uint32_t col[8];
        unsigned bits = columns(t, row, col);
        double w = t->c[t->owner[row]].weight, w2 = w * w;
        const double *j = t->j[row];
        size_t q = t->pair_p[row];
        for (unsigned i = 0; i < 8; i++) {
            if (!(bits >> i & 1)) continue;
            t->b[col[i]] -= w2 * j[i] * t->r[row];
            for (unsigned k = 0; k < 8; k++)
                if (bits >> k & 1 && col[i] >= col[k]) t->a[t->pair[q++]] += w2 * j[i] * j[k];
        }
    }
}

/* LL' = a + lambda I, row by row. False if that is not positive definite. */
static bool factor(attempt *t, double lambda)
{
    double *x = t->work, *l = t->l;
    for (uint32_t k = 0; k < t->n; k++) {
        double d = t->a[t->lp[k]] + lambda;
        for (size_t q = t->row_p[k]; q < t->row_p[k + 1]; q++)
            x[t->row_col[q]] = t->a[t->row_at[q]];
        for (size_t q = t->row_p[k]; q < t->row_p[k + 1]; q++) {
            uint32_t j = t->row_col[q];
            size_t end = t->row_at[q];
            double v = x[j] / l[t->lp[j]];
            for (size_t s = t->lp[j] + 1; s < end; s++) x[t->li[s]] -= l[s] * v;
            l[end] = v;
            d -= v * v;
        }
        if (!(d > 0) || !isfinite(d)) return false;
        l[t->lp[k]] = sqrt(d);
    }
    return true;
}

static void solve_step(attempt *t)
{
    double *x = t->work;
    memcpy(x, t->b, t->n * sizeof *x);
    for (uint32_t k = 0; k < t->n; k++) {
        x[k] /= t->l[t->lp[k]];
        for (size_t q = t->lp[k] + 1; q < t->lp[k + 1]; q++) x[t->li[q]] -= t->l[q] * x[k];
    }
    for (uint32_t k = t->n; k-- > 0;) {
        for (size_t q = t->lp[k] + 1; q < t->lp[k + 1]; q++) x[k] -= t->l[q] * x[t->li[q]];
        x[k] /= t->l[t->lp[k]];
    }
    for (uint32_t k = 0; k < t->n; k++) t->step[t->var[k]] = x[k];
}

/* Levenberg-Marquardt: Gauss-Newton steps, damped more after a step that did not
 * help and less after one that did. */
static bool iterate(attempt *t, double *x, double *x_try, const ezpz_config *config,
                    uint32_t *iterations)
{
    double lambda = config->initial_lambda;
    double sum = measure(t, x, t->r, t->j, t->degenerate);
    bool stale = true;
    for (uint32_t round = 0; round < config->max_iterations; round++) {
        *iterations = round;
        double worst = 0;
        for (uint32_t i = 0; i < t->m; i++)
            worst = fmax(worst, fabs(t->c[t->owner[i]].weight * t->r[i]));
        if (worst <= config->residual_tolerance) return true;

        if (stale) assemble(t);
        stale = false;
        if (!factor(t, lambda)) {
            lambda *= 10;
            continue;
        }
        solve_step(t);
        double longest = 0;
        for (uint32_t i = 0; i < t->n; i++) {
            longest = fmax(longest, fabs(t->step[i]));
            x_try[i] = x[i] + t->step[i];
        }
        double sum_try = measure(t, x_try, t->r_try, t->j_try, t->degenerate_try);
        if (sum_try < sum) {
            memcpy(x, x_try, t->n * sizeof *x);
            double *r = t->r, (*j)[8] = t->j;
            bool *d = t->degenerate;
            t->r = t->r_try, t->r_try = r;
            t->j = t->j_try, t->j_try = j;
            t->degenerate = t->degenerate_try, t->degenerate_try = d;
            sum = sum_try;
            lambda *= 0.1;
            stale = true;
        } else {
            lambda *= 10;
        }
        if (longest <= config->step_tolerance) return true;
    }
    *iterations = config->max_iterations;
    return false;
}

/* ==== What is free, redundant or contradictory ============================
 *
 * R of the QR factorization of J, built one equation at a time with Givens
 * rotations. An equation that nothing is left of was implied by the earlier ones.
 * A column without a pivot is a direction in which the sketch can move. */

/* What is left of an equation of length 1 counts as nothing below this. */
#define RANK_TOLERANCE 1e-7
/* A variable is free if some motion moves it by at least this part of the whole. */
#define FREE_TOLERANCE 1e-6
/* A pivot below this makes the sparse method unreliable, so that part of the sketch
 * is done again by the slower careful one, unless it has more variables than this. */
#define SMALL_PIVOT 3e-3
#define CAREFUL_LIMIT 300
/* How much an equation must contribute to be named as part of a problem. */
#define SHARE_TOLERANCE 1e-5

static void load_row(const attempt *t, uint32_t row, double *w)
{
    uint32_t col[8];
    unsigned bits = columns(t, row, col);
    for (unsigned k = 0; k < 8; k++)
        if (bits >> k & 1) w[col[k]] += t->j[row][k];
}

/* Add w to R and clear it. False if it was implied by what is already there. */
static bool rotate_in(attempt *t, double *w, uint32_t start)
{
    double *rr = t->l;
    for (uint32_t k = start; k != NONE; k = t->parent[k]) {
        double lead = w[k];
        w[k] = 0;
        if (lead == 0) continue;
        size_t p = t->lp[k], end = t->lp[k + 1];
        if (rr[p] == 0) {
            /* Only here: where there is a pivot, even a tiny entry must be
             * eliminated, because the pivot can be tiny too. */
            if (fabs(lead) <= RANK_TOLERANCE) continue;
            rr[p] = lead;
            for (size_t q = p + 1; q < end; q++) {
                rr[q] = w[t->li[q]];
                w[t->li[q]] = 0;
            }
            return true;
        }
        double h = hypot(rr[p], lead), c = rr[p] / h, s = lead / h;
        rr[p] = h;
        for (size_t q = p + 1; q < end; q++) {
            double a = rr[q], b = w[t->li[q]];
            rr[q] = c * a + s * b;
            w[t->li[q]] = c * b - s * a;
        }
    }
    return false;
}

/* Lists sorted into groups: group g is item[p[g]] up to item[p[g + 1]]. */
typedef struct { uint32_t *p, *item; } groups;

static groups group(arena *mem, uint32_t count, uint32_t group_count, const uint32_t *of)
{
    groups g = {TAKE(mem, (size_t)group_count + 2, uint32_t), TAKE(mem, (size_t)count + 1, uint32_t)};
    if (mem->failed) return g;
    for (uint32_t i = 0; i < count; i++)
        if (of[i] != NONE) g.p[of[i] + 2]++;
    for (uint32_t i = 0; i < group_count; i++) g.p[i + 2] += g.p[i + 1];
    for (uint32_t i = 0; i < count; i++)
        if (of[i] != NONE) g.item[g.p[of[i] + 1]++] = i;
    return g;
}

/* One motion for each column without a pivot: move that one by 1, hold the other
 * such columns still, and see where the rest must go. */
static void find_motions(const attempt *t, uint32_t part, const groups *cols, double *x, bool *moving)
{
    const uint32_t *col = cols->item + cols->p[part];
    uint32_t n = cols->p[part + 1] - cols->p[part];
    for (uint32_t f = 0; f < n; f++) {
        if (t->l[t->lp[col[f]]] != 0) continue;
        double size = 1;
        x[col[f]] = 1;
        for (uint32_t i = f; i-- > 0;) {
            uint32_t k = col[i];
            size_t p = t->lp[k];
            if (t->l[p] == 0) continue;
            double sum = 0;
            for (size_t q = p + 1; q < t->lp[k + 1]; q++) sum += t->l[q] * x[t->li[q]];
            x[k] = -sum / t->l[p];
            size += x[k] * x[k];
        }
        for (uint32_t i = 0; i <= f; i++) {
            if (x[col[i]] * x[col[i]] > FREE_TOLERANCE * FREE_TOLERANCE * size)
                moving[t->var[col[i]]] = true;
            x[col[i]] = 0;
        }
    }
}

/* Four sums side by side, which compilers can turn into vector instructions. */
static double dot_product(const double *a, const double *b, uint32_t n)
{
    double s[4] = {0};
    uint32_t i = 0;
    for (; n - i >= 4; i += 4)
        for (uint32_t k = 0; k < 4; k++) s[k] += a[i + k] * b[i + k];
    for (; i < n; i++) s[0] += a[i] * b[i];
    return s[0] + s[1] + s[2] + s[3];
}

/* Decide the same for one part of the sketch without relying on pivots: take from
 * each equation what lies along the earlier ones. The rest is what it adds, and
 * what no equation reaches is free. */
static void look_carefully(const attempt *t, uint32_t part, const groups *cols,
                           const groups *rows, arena *mem, double *w, bool *implied, bool *moving)
{
    const uint32_t *col = cols->item + cols->p[part], *row = rows->item + rows->p[part];
    uint32_t n = cols->p[part + 1] - cols->p[part], m = rows->p[part + 1] - rows->p[part];
    uint32_t rank = 0;
    double *basis = TAKE(mem, (size_t)n * (m < n ? m : n) + 1, double);
    if (!basis) return;
    for (uint32_t i = 0; i < m; i++) {
        implied[row[i]] = true;
        if (rank == n) continue;
        double *e = basis + (size_t)rank * n;
        load_row(t, row[i], w);
        for (uint32_t k = 0; k < n; k++) e[k] = w[col[k]], w[col[k]] = 0;
        for (int round = 0; round < 2; round++) /* the second only removes rounding */
            for (uint32_t b = 0; b < rank; b++) {
                const double *q = basis + (size_t)b * n;
                double along = dot_product(q, e, n);
                for (uint32_t k = 0; k < n; k++) e[k] -= along * q[k];
            }
        double left = sqrt(dot_product(e, e, n));
        if (left <= RANK_TOLERANCE) continue;
        for (uint32_t k = 0; k < n; k++) e[k] /= left;
        implied[row[i]] = false;
        rank++;
    }
    for (uint32_t k = 0; k < n; k++) {
        double left = 1;
        for (uint32_t b = 0; b < rank; b++) left -= basis[(size_t)b * n + k] * basis[(size_t)b * n + k];
        moving[t->var[col[k]]] = left > FREE_TOLERANCE * FREE_TOLERANCE;
    }
}

/* Write an implied equation as a combination of the independent ones in its part
 * of the sketch: share[i] is how much of row i it takes. */
static void explain(const attempt *t, uint32_t row, uint32_t part, const groups *cols,
                    const groups *rows, const bool *implied, double *w, double *y, double *share)
{
    const uint32_t *col = cols->item, c0 = cols->p[part], c1 = cols->p[part + 1];
    const uint32_t r0 = rows->p[part], r1 = rows->p[part + 1];
    for (uint32_t i = r0; i < r1; i++) share[rows->item[i]] = 0;

    for (int round = 0; round < 2; round++) { /* the second only removes rounding */
        for (uint32_t i = c0; i < c1; i++) w[col[i]] = 0;
        load_row(t, row, w);
        for (uint32_t i = r0; round && i < r1; i++) {
            uint32_t e = rows->item[i], at[8];
            if (implied[e]) continue;
            unsigned bits = columns(t, e, at);
            for (unsigned k = 0; k < 8; k++)
                if (bits >> k & 1) w[at[k]] -= share[e] * t->j[e][k];
        }
        for (uint32_t i = c0; i < c1; i++) {
            uint32_t k = col[i];
            size_t p = t->lp[k];
            y[k] = 0;
            if (t->l[p] == 0) continue;
            y[k] = w[k] / t->l[p];
            for (size_t q = p + 1; q < t->lp[k + 1]; q++) w[t->li[q]] -= y[k] * t->l[q];
        }
        for (uint32_t i = c1; i-- > c0;) {
            uint32_t k = col[i];
            size_t p = t->lp[k];
            if (t->l[p] == 0) continue;
            for (size_t q = p + 1; q < t->lp[k + 1]; q++) y[k] -= t->l[q] * y[t->li[q]];
            y[k] /= t->l[p];
        }
        for (uint32_t i = r0; i < r1; i++) {
            uint32_t e = rows->item[i], at[8];
            if (implied[e]) continue;
            unsigned bits = columns(t, e, at);
            for (unsigned k = 0; k < 8; k++)
                if (bits >> k & 1) share[e] += t->j[e][k] * y[at[k]];
        }
    }
    for (uint32_t i = c0; i < c1; i++) w[col[i]] = 0;
}

static int compare_ids(const void *a, const void *b)
{
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return (x > y) - (x < y);
}

static bool off(const attempt *t, uint32_t constraint)
{
    for (uint32_t row = t->first_row[constraint]; row < t->first_row[constraint + 1]; row++)
        if (!(fabs(t->r[row]) < EZPZ_EPSILON)) return true;
    return false;
}

static void add_problem(attempt *t, ezpz_result *out, ezpz_problem *list, ezpz_problem_kind kind,
                        uint32_t constraint, const uint32_t *members, uint32_t count)
{
    uint32_t *ids = TAKE(t->mem, (size_t)count + 1, uint32_t);
    if (!ids) return;
    for (uint32_t i = 0; i < count; i++) ids[i] = t->id[members[i]];
    qsort(ids, count, sizeof *ids, compare_ids);
    list[out->problem_count++] = (ezpz_problem){kind, t->id[constraint], ids, count};
}

static void analyze(attempt *t, ezpz_result *out)
{
    arena scratch = {0};
    uint32_t n = t->n, m = t->m;
    bool *implied = TAKE(&scratch, m, bool), *settled = TAKE(&scratch, n, bool);
    bool *moving = TAKE(&scratch, n, bool), *doubtful = TAKE(&scratch, n, bool);
    double *w = TAKE(&scratch, n, double), *y = TAKE(&scratch, n, double);
    double *share = TAKE(&scratch, m, double);
    double *r = TAKE(&scratch, m, double);
    uint32_t *part = TAKE(&scratch, n, uint32_t), *row_part = TAKE(&scratch, m, uint32_t);
    uint32_t *members = TAKE(&scratch, t->count, uint32_t), *mark = TAKE(&scratch, t->count, uint32_t);
    ezpz_id *is_free = TAKE(t->mem, n, ezpz_id);
    /* At most one per constraint, and one more for each separate part. */
    ezpz_problem *list = TAKE(t->mem, (size_t)t->count * 2, ezpz_problem);
    if (scratch.failed || t->mem->failed) goto done;

    /* A steep equation must not set the scale for all others. Short ones stay as
     * they are: near a singular shape there is really little to them. */
    for (uint32_t row = 0; row < m; row++) {
        double sum = 0;
        for (unsigned k = 0; k < 8; k++) sum += t->j[row][k] * t->j[row][k];
        double by = 1 / fmax(1, sqrt(sum));
        for (unsigned k = 0; k < 8; k++) t->j[row][k] *= by;
        r[row] = t->r[row] * by;
    }
    memset(t->l, 0, t->lp[n] * sizeof *t->l);


    for (uint32_t k = n; k-- > 0;) part[k] = t->parent[k] == NONE ? k : part[t->parent[k]];
    for (uint32_t row = 0; row < m; row++) row_part[row] = part[t->start[row]];
    groups cols = group(&scratch, n, n, part), rows = group(&scratch, m, n, row_part);
    if (scratch.failed) goto done;

    /* Constraints come in order of importance, so the later one is blamed. */
    for (uint32_t row = 0; row < m; row++) {
        load_row(t, row, w);
        implied[row] = !rotate_in(t, w, t->start[row]);
    }
    for (uint32_t k = 0; k < n; k++) {
        double pivot = fabs(t->l[t->lp[k]]);
        if (pivot > 0 && pivot < SMALL_PIVOT) doubtful[part[k]] = true;
    }
    for (uint32_t g = 0; g < n; g++) {
        if (!doubtful[g] || cols.p[g + 1] - cols.p[g] > CAREFUL_LIMIT) {
            find_motions(t, g, &cols, w, moving);
            continue;
        }
        arena basis = {0};
        look_carefully(t, g, &cols, &rows, &basis, w, implied, moving);
        if (basis.failed) scratch.failed = true;
        release(&basis);
        if (scratch.failed) goto done;
    }
    /* explain() needs the factor of the independent equations alone. */
    memset(t->l, 0, t->lp[n] * sizeof *t->l);
    out->degrees_of_freedom = n;
    for (uint32_t row = 0; row < m; row++) {
        if (implied[row]) continue;
        out->degrees_of_freedom--;
        load_row(t, row, w);
        rotate_in(t, w, t->start[row]);
    }
    out->free = is_free;
    for (uint32_t v = 0; v < n; v++)
        if (moving[v]) is_free[out->free_count++] = v;

    out->problems = list;
    for (uint32_t i = 0; i < t->count; i++) {
        uint32_t count = 0, stamp = i + 1, needed = 0;
        bool contradicts = false, unmet = off(t, i), empty = true;
        mark[i] = stamp;
        for (uint32_t row = t->first_row[i]; row < t->first_row[i + 1]; row++) {
            for (unsigned k = 0; k < 8; k++) empty = empty && t->j[row][k] == 0;
            if (!implied[row]) {
                needed++;
                continue;
            }
            uint32_t g = row_part[row];
            explain(t, row, g, &cols, &rows, implied, w, y, share);
            double gap = r[row];
            for (uint32_t q = rows.p[g]; q < rows.p[g + 1]; q++) {
                uint32_t e = rows.item[q], c = t->owner[e];
                if (implied[e]) continue;
                gap -= share[e] * r[e];
                if (fabs(share[e]) <= SHARE_TOLERANCE || mark[c] == stamp) continue;
                mark[c] = stamp;
                members[count++] = c;
                unmet = unmet || off(t, c);
            }
            if (!(fabs(gap) < EZPZ_EPSILON / 100)) contradicts = true;
        }
        if (t->degenerate[i]) continue; /* it says nothing at this shape */
        /* An equation can also repeat the constraint's own other one, as it does
         * for a point on an arc. That is how the constraint is built. */
        if (count == 0 && !(empty && !unmet)) continue;
        ezpz_problem_kind kind = contradicts && unmet ? EZPZ_CONFLICTING
                                 : needed             ? EZPZ_PARTLY_REDUNDANT
                                                      : EZPZ_REDUNDANT;
        add_problem(t, out, list, kind, i, members, count);
        if (kind == EZPZ_CONFLICTING) settled[row_part[t->first_row[i]]] = true;
        if (t->mem->failed) goto done;
    }

    /* Not every contradiction shows up as an implied equation: the solver may have
     * stopped just short of the best compromise. But at a compromise the constraints
     * that are off are exactly those that pull against each other. */
    for (uint32_t i = t->count; i-- > 0;) {
        uint32_t g = row_part[t->first_row[i]], count = 0;
        if (settled[g] || !off(t, i)) continue;
        settled[g] = true;
        for (uint32_t c = 0; c < i; c++)
            if (row_part[t->first_row[c]] == g && off(t, c)) members[count++] = c;
        add_problem(t, out, list, EZPZ_CONFLICTING, i, members, count);
        if (t->mem->failed) goto done;
    }
done:
    if (scratch.failed) t->mem->failed = true;
    release(&scratch);
}

/* ==== Putting it together ================================================= */

ezpz_config ezpz_default_config(void)
{
    return (ezpz_config){.max_iterations = 35, .residual_tolerance = 1e-8,
                         .step_tolerance = 1e-12, .initial_lambda = 1e-9, .analyze = true};
}

const char *ezpz_status_name(ezpz_status s)
{
    switch (s) {
    case EZPZ_OK: return "ok";
    case EZPZ_OUT_OF_MEMORY: return "out of memory";
    case EZPZ_BAD_VARIABLE: return "a constraint refers to a variable that does not exist";
    case EZPZ_BAD_NUMBER: return "a number is not finite or not in range";
    case EZPZ_BAD_KIND: return "a constraint has an unknown kind or an unsuitable side";
    }
    return "unknown";
}

static ezpz_status check(const ezpz_constraint *c, size_t value_count)
{
    if (!known(c->kind)) return EZPZ_BAD_KIND;
    bool line = c->kind == EZPZ_LINE_TANGENT_TO_CIRCLE || c->kind == EZPZ_LINE_TANGENT_TO_ARC;
    bool circle = c->kind == EZPZ_CIRCLE_TANGENT_TO_CIRCLE;
    if (c->side != EZPZ_SIDE_AUTO &&
        !(line && (c->side == EZPZ_LEFT || c->side == EZPZ_RIGHT)) &&
        !(circle && (c->side == EZPZ_EXTERIOR || c->side == EZPZ_INTERIOR)))
        return EZPZ_BAD_KIND;
    for (unsigned k = 0; k < KINDS[c->kind].vars; k++)
        if (c->vars[k] >= value_count) return EZPZ_BAD_VARIABLE;
    if (!isfinite(c->value) || !isfinite(c->weight) || c->weight <= 0) return EZPZ_BAD_NUMBER;
    return EZPZ_OK;
}

static void add_warnings(attempt *t, ezpz_result *out)
{
    ezpz_warning *list = TAKE(t->mem, (size_t)t->count * 2, ezpz_warning);
    if (!list) return;
    for (uint32_t i = 0; i < t->count; i++) {
        const ezpz_constraint *c = &t->c[i];
        double d = c->value * (180 / EZPZ_PI);
        /* Exactly 0 and pi/2 are what ezpz_parallel and ezpz_perpendicular use. */
        if (c->kind == EZPZ_LINES_AT_ANGLE && c->value != 0 && c->value != EZPZ_PI / 2) {
            if (fabs(d) < 1e-4 || fabs(d - 180) < 1e-4 || fabs(d - 360) < 1e-4)
                list[out->warning_count++] = (ezpz_warning){EZPZ_WARN_USE_PARALLEL, t->id[i]};
            if (fabs(fabs(d) - 90) < 1e-4)
                list[out->warning_count++] = (ezpz_warning){EZPZ_WARN_USE_PERPENDICULAR, t->id[i]};
        }
        if (t->was_degenerate[i])
            list[out->warning_count++] = (ezpz_warning){EZPZ_WARN_DEGENERATE, t->id[i]};
    }
    out->warnings = list;
}

/* Solve with the first `count` constraints. On success x holds the solution. */
static void run(const ezpz_constraint *c, const uint32_t *id, uint32_t count, double *x,
                double *x_try, uint32_t n, const ezpz_config *config, arena *mem, ezpz_result *out)
{
    attempt t = {.mem = mem, .n = n, .count = count, .c = c, .id = id};
    if (!prepare(&t)) return;
    out->converged = iterate(&t, x, x_try, config, &out->iterations);
    out->priority_solved = c[count - 1].priority;

    uint32_t *unsatisfied = TAKE(mem, count, uint32_t);
    if (!unsatisfied) return;
    for (uint32_t i = 0; i < count; i++)
        if (off(&t, i)) unsatisfied[out->unsatisfied_count++] = id[i];
    qsort(unsatisfied, out->unsatisfied_count, sizeof *unsatisfied, compare_ids);
    out->unsatisfied = unsatisfied;
    out->satisfied = out->unsatisfied_count == 0;
    add_warnings(&t, out);
    if (config->analyze) analyze(&t, out);
}

ezpz_status ezpz_solve(const ezpz_constraint *constraints, size_t constraint_count,
                       double *values, size_t value_count,
                       const ezpz_config *config, ezpz_result *result)
{
    *result = (ezpz_result){0};
    ezpz_config defaults = ezpz_default_config();
    if (!config) config = &defaults;
    if (!isfinite(config->residual_tolerance) || config->residual_tolerance < 0 ||
        !isfinite(config->step_tolerance) || config->step_tolerance < 0 ||
        !isfinite(config->initial_lambda) || config->initial_lambda <= 0)
        return EZPZ_BAD_NUMBER;
    /* Indexes are 32 bits, with room for two equations per constraint. */
    if (constraint_count >= NONE / 2 || value_count >= NONE) return EZPZ_OUT_OF_MEMORY;
    for (size_t i = 0; i < value_count; i++)
        if (!isfinite(values[i])) return EZPZ_BAD_NUMBER;
    for (size_t i = 0; i < constraint_count; i++) {
        ezpz_status s = check(&constraints[i], value_count);
        if (s != EZPZ_OK) return s;
    }

    /* One arena for what is shared, one for the best attempt, one for the newest.
     * The result keeps the last two; `kept` is their common owner. */
    arena shared = {0}, best_mem = {0};
    uint32_t n = (uint32_t)value_count, count = (uint32_t)constraint_count;
    ezpz_result best = {.satisfied = true, .converged = true, .all_priorities_used = true};

    if (count == 0) {
        if (config->analyze) {
            ezpz_id *all = TAKE(&best_mem, value_count, ezpz_id);
            if (!all) return EZPZ_OUT_OF_MEMORY;
            for (uint32_t i = 0; i < n; i++) all[i] = i;
            best.free = all;
            best.free_count = best.degrees_of_freedom = n;
        }
        best.memory = best_mem.blocks;
        *result = best;
        return EZPZ_OK;
    }

    /* Sort by priority, keeping the caller's order within one. */
    uint32_t *id = TAKE(&shared, count, uint32_t), *other = TAKE(&shared, count, uint32_t);
    ezpz_constraint *c = TAKE(&shared, count, ezpz_constraint);
    double *x = TAKE(&shared, value_count, double), *x_try = TAKE(&shared, value_count, double);
    double *x_best = TAKE(&shared, value_count, double);
    if (shared.failed) {
        release(&shared);
        return EZPZ_OUT_OF_MEMORY;
    }
    for (uint32_t i = 0; i < count; i++) id[i] = i;
    for (uint32_t width = 1; width < count; width = width > count / 2 ? count : width * 2) {
        for (uint32_t low = 0; low < count;) {
            uint32_t mid = count - low > width ? low + width : count;
            uint32_t high = count - mid > width ? mid + width : count;
            for (uint32_t a = low, b = mid, k = low; k < high; k++)
                other[k] = b >= high || (a < mid && constraints[id[a]].priority <=
                                                        constraints[id[b]].priority)
                               ? id[a++] : id[b++];
            low = high;
        }
        uint32_t *swap = id;
        id = other, other = swap;
    }
    for (uint32_t i = 0; i < count; i++) {
        c[i] = constraints[id[i]];
        choose_side(&c[i], values);
    }

    /* The most important constraints first, then with the next level too, and so on
     * until a level cannot be met. Each time from the starting values. */
    bool have = false;
    ezpz_status status = EZPZ_OK;
    for (uint32_t end = 0; end < count;) {
        while (++end < count && c[end].priority == c[end - 1].priority) {}
        arena mem = {0};
        ezpz_result out = {0};
        memcpy(x, values, value_count * sizeof *x);
        run(c, id, end, x, x_try, n, config, &mem, &out);
        if (mem.failed) {
            release(&mem);
            status = EZPZ_OUT_OF_MEMORY;
            break;
        }
        if (!out.satisfied && have) {
            best.rejected = out.unsatisfied;
            best.rejected_count = out.unsatisfied_count;
            best.problems = out.problems;
            best.problem_count = out.problem_count;
            best.all_priorities_used = false;
            block **last = &best_mem.blocks;
            while (*last) last = &(*last)->next;
            *last = mem.blocks;
            break;
        }
        release(&best_mem);
        best_mem = mem;
        best = out;
        best.all_priorities_used = end == count;
        memcpy(x_best, x, value_count * sizeof *x);
        have = true;
        if (!out.satisfied) break;
    }
    if (status == EZPZ_OK) {
        memcpy(values, x_best, value_count * sizeof *values);
        best.memory = best_mem.blocks;
        *result = best;
    } else {
        release(&best_mem);
    }
    release(&shared);
    return status;
}

void ezpz_result_free(ezpz_result *result)
{
    arena a = {.blocks = result->memory};
    release(&a);
    *result = (ezpz_result){0};
}
