/* What the comparison with the original cannot cover: derivatives, the reports the
 * original does not have, and wrong input. */
#include "ezpz.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(x) \
    ((x) ? (void)0 : (void)(failures++, printf("%s:%d: failed: %s\n", __FILE__, __LINE__, #x)))
#define LEN(a) (sizeof(a) / sizeof *(a))

static uint64_t state = 1;
static double uniform(double low, double high)
{
    state = state * 6364136223846793005u + 1442695040888963407u;
    return low + (high - low) * (double)(state >> 11) / 9007199254740992.0;
}
static bool near(double a, double b, double by) { return fabs(a - b) <= by; }
static bool is_free(const ezpz_result *r, ezpz_id v)
{
    for (size_t i = 0; i < r->free_count; i++)
        if (r->free[i] == v) return true;
    return false;
}
static bool names(const ezpz_problem *p, uint32_t constraint)
{
    for (size_t i = 0; i < p->other_count; i++)
        if (p->others[i] == constraint) return true;
    return false;
}
static ezpz_point pt(ezpz_id i) { return (ezpz_point){i, i + 1}; }
static ezpz_line ln(ezpz_id a, ezpz_id b) { return (ezpz_line){pt(a), pt(b)}; }

static void derivatives(void)
{
    int checked[EZPZ_KIND_COUNT] = {0};
    for (int round = 0; round < 40000; round++) {
        ezpz_constraint c = {.kind = (ezpz_kind)(round % EZPZ_KIND_COUNT), .weight = 1};
        double x[8];
        for (ezpz_id i = 0; i < 8; i++) c.vars[i] = i, x[i] = uniform(-10, 10);
        bool circles = c.kind == EZPZ_CIRCLE_TANGENT_TO_CIRCLE;
        c.side = circles ? (round & 64 ? EZPZ_EXTERIOR : EZPZ_INTERIOR) : (round & 64 ? EZPZ_LEFT : EZPZ_RIGHT);
        c.value = uniform(-3, 3);
        double r[2], d[2][8], lo[2], hi[2], h = 1e-5;
        if (!ezpz_residual(&c, x, r, d)) continue;
        for (unsigned k = 0; k < ezpz_var_count(c.kind); k++) {
            double keep = x[k];
            x[k] = keep - h;
            ezpz_residual(&c, x, lo, NULL);
            x[k] = keep + h;
            ezpz_residual(&c, x, hi, NULL);
            x[k] = keep;
            for (unsigned e = 0; e < ezpz_equation_count(c.kind); e++) {
                /* Skip where the formula switches between two cases. */
                if (fabs(hi[e] + lo[e] - 2 * r[e]) > 1e-6) continue;
                double slope = (hi[e] - lo[e]) / (2 * h);
                if (!near(slope, d[e][k], 1e-4 * (1 + fabs(slope)))) {
                    failures++;
                    printf("%s: equation %u, variable %u: %g, measured %g\n", ezpz_kind_name(c.kind), e, k, d[e][k], slope);
                }
                checked[c.kind]++;
            }
        }
    }
    for (int k = 0; k < EZPZ_KIND_COUNT; k++) CHECK(checked[k] > 500);
}

/* A rectangle with one diagonal; every way of saying too much about it. */
static void redundancy(void)
{
    double x[] = {0, 0, 4.1, 0.1, 3.9, 3.2, 0, 2.9, 9, 9};
    ezpz_constraint c[] = {
        ezpz_fixed(0, 0), ezpz_fixed(1, 0),
        ezpz_horizontal(ln(0, 2)), ezpz_vertical(ln(2, 4)), ezpz_horizontal(ln(4, 6)),
        ezpz_vertical(ln(6, 0)), ezpz_distance(pt(0), pt(2), 4), ezpz_distance(pt(2), pt(4), 3),
        ezpz_distance(pt(0), pt(4), 5),
    };
    ezpz_result r;
    CHECK(ezpz_solve(c, 8, x, 10, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && r.converged && r.problem_count == 0 && r.all_priorities_used);
    CHECK(r.degrees_of_freedom == 2 && r.free_count == 2 && is_free(&r, 8) && is_free(&r, 9));
    CHECK(near(x[4], 4, 1e-7) && near(x[5], 3, 1e-7) && x[8] == 9);
    ezpz_result_free(&r);

    CHECK(ezpz_solve(c, 9, x, 10, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && r.problem_count == 1 && r.degrees_of_freedom == 2);
    if (r.problem_count == 1) {
        const ezpz_problem *p = r.problems;
        CHECK(p->kind == EZPZ_REDUNDANT && p->constraint == 8 && p->other_count == 4);
        CHECK(names(p, 2) && names(p, 3) && names(p, 6) && names(p, 7));
    }
    ezpz_result_free(&r);

    c[8] = ezpz_distance(pt(0), pt(4), 5.5);
    CHECK(ezpz_solve(c, 9, x, 10, NULL, &r) == EZPZ_OK);
    CHECK(!r.satisfied && r.unsatisfied_count > 0 && r.problem_count == 1);
    if (r.problem_count == 1) CHECK(r.problems->kind == EZPZ_CONFLICTING && r.problems->constraint == 8 && r.problems->other_count == 4);
    ezpz_result_free(&r);

    /* The same with a priority: the diagonal gives way and the rest is exact. */
    c[8].priority = 1;
    CHECK(ezpz_solve(c, 9, x, 10, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && !r.all_priorities_used && r.priority_solved == 0 && r.rejected_count > 0);
    CHECK(r.problem_count == 1 && r.problems->kind == EZPZ_CONFLICTING && r.problems->constraint == 8);
    CHECK(near(x[4], 4, 1e-7) && near(x[5], 3, 1e-7));
    ezpz_result_free(&r);

    /* Half of a coincidence is known already. */
    double y[] = {0, 1, 0, 1};
    ezpz_constraint h[] = {ezpz_horizontal(ln(0, 2)), ezpz_coincident(pt(0), pt(2))};
    CHECK(ezpz_solve(h, 2, y, 4, NULL, &r) == EZPZ_OK);
    CHECK(r.problem_count == 1 && r.problems->kind == EZPZ_PARTLY_REDUNDANT && r.problems->constraint == 1);
    ezpz_result_free(&r);

    /* A point on an arc uses two equations for one fact. Not a problem. */
    double z[] = {0, 0, 5, 0, 0, 5, 3, 3};
    ezpz_arc a = {pt(0), pt(2), pt(4)};
    ezpz_constraint on[] = {ezpz_is_arc(a), ezpz_point_on_arc(pt(6), a)};
    CHECK(ezpz_solve(on, 2, z, 8, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && r.problem_count == 0 && r.degrees_of_freedom == 6);
    ezpz_result_free(&r);

    /* No triangle has sides 1, 1 and 5. */
    double t[] = {0, 0, 1, 0.5, 5, 0};
    ezpz_constraint tri[] = {ezpz_distance(pt(0), pt(2), 1), ezpz_distance(pt(2), pt(4), 1), ezpz_distance(pt(0), pt(4), 5)};
    CHECK(ezpz_solve(tri, 3, t, 6, NULL, &r) == EZPZ_OK);
    CHECK(!r.satisfied && r.problem_count == 1 && r.problems->kind == EZPZ_CONFLICTING && r.problems->other_count == 2);
    ezpz_result_free(&r);

    /* Two separate contradictions are two problems; a third part is untouched. */
    double u[] = {0, 0, 1};
    ezpz_constraint two[] = {ezpz_fixed(0, 1), ezpz_fixed(1, 1), ezpz_fixed(0, 2), ezpz_fixed(1, 3), ezpz_fixed(2, 7)};
    CHECK(ezpz_solve(two, 5, u, 3, NULL, &r) == EZPZ_OK);
    CHECK(r.problem_count == 2 && r.unsatisfied_count == 4 && near(u[2], 7, 1e-6));
    if (r.problem_count == 2) CHECK(r.problems[0].constraint == 2 && names(&r.problems[0], 0) && r.problems[1].constraint == 3 && names(&r.problems[1], 1));
    ezpz_result_free(&r);

    /* A repetition inside a contradiction is still only a repetition. */
    double v[] = {0};
    ezpz_constraint rep[] = {ezpz_fixed(0, 1), ezpz_fixed(0, 2), ezpz_fixed(0, 1)};
    CHECK(ezpz_solve(rep, 3, v, 1, NULL, &r) == EZPZ_OK);
    CHECK(r.problem_count == 2 && r.problems[0].kind == EZPZ_CONFLICTING && r.problems[0].constraint == 1);
    if (r.problem_count == 2) CHECK(r.problems[1].kind == EZPZ_REDUNDANT && r.problems[1].constraint == 2 && names(&r.problems[1], 0));
    ezpz_result_free(&r);

    /* The less important one is blamed, under the caller's number for it. */
    rep[0].priority = 1;
    ezpz_constraint order[] = {rep[0], rep[2]};
    CHECK(ezpz_solve(order, 2, v, 1, NULL, &r) == EZPZ_OK);
    CHECK(r.problem_count == 1 && r.problems[0].constraint == 0 && names(&r.problems[0], 1));
    ezpz_result_free(&r);
}

/* What this port adds, or does differently from the original. */
static void additions(void)
{
    ezpz_result r;
    /* A line, an arc and a line: a rounded corner of radius 2. */
    double x[] = {0, 0, 7, 0.2, 10, 3, 10, 10, 8, 2.2};
    ezpz_arc a = {pt(8), pt(2), pt(4)};
    ezpz_constraint c[] = {
        ezpz_fixed(0, 0), ezpz_fixed(1, 0), ezpz_horizontal(ln(0, 2)), ezpz_vertical(ln(4, 6)),
        ezpz_fixed(6, 10), ezpz_fixed(7, 10), ezpz_arc_radius(a, 2),
        ezpz_line_arc_joint(ln(0, 2), a.center, a.start), ezpz_line_arc_joint(ln(4, 6), a.center, a.end),
    };
    CHECK(ezpz_solve(c, LEN(c), x, 10, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && r.degrees_of_freedom == 0 && r.problem_count == 0);
    CHECK(near(x[8], 8, 1e-6) && near(x[9], 2, 1e-6) && near(x[2], 8, 1e-6) && near(x[5], 2, 1e-6));
    ezpz_result_free(&r);

    /* A line that touches an arc's circle somewhere else than at its ends. */
    double y[] = {-5, 3, 5, 4, 0, 0, 2, 0, 0, 2};
    ezpz_arc b = {pt(4), pt(6), pt(8)};
    ezpz_constraint t[] = {ezpz_fixed(4, 0), ezpz_fixed(5, 0), ezpz_arc_radius(b, 2),
                           ezpz_horizontal(ln(0, 2)), ezpz_line_tangent_to_arc(ln(0, 2), b, EZPZ_SIDE_AUTO)};
    CHECK(ezpz_solve(t, LEN(t), y, 10, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && near(y[1], 2, 1e-6) && near(y[3], 2, 1e-6));
    ezpz_result_free(&r);

    /* Two arcs that run into each other smoothly. */
    double s[] = {0, 0, 2, 0.1, 5, 0.3};
    ezpz_constraint j[] = {ezpz_fixed(0, 0), ezpz_fixed(1, 0), ezpz_fixed(2, 2), ezpz_fixed(3, 0),
                           ezpz_arc_arc_joint(pt(0), pt(4), pt(2)), ezpz_distance(pt(2), pt(4), 3)};
    CHECK(ezpz_solve(j, LEN(j), s, 6, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && near(s[4], 5, 1e-6) && near(s[5], 0, 1e-6));
    ezpz_result_free(&r);

    /* The circle really gets the arc's radius. */
    double m[] = {1, 1, 9, 0, 0, 3, 0, 0, 3};
    ezpz_arc e = {pt(3), pt(5), pt(7)};
    ezpz_constraint k[5] = {ezpz_fixed(3, 0), ezpz_fixed(4, 0), ezpz_arc_radius(e, 3)};
    ezpz_circle_matches_arc((ezpz_circle){pt(0), 2}, e, &k[3]);
    CHECK(ezpz_solve(k, 5, m, 9, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && near(m[2], 3, 1e-6) && near(m[0], 0, 1e-6));
    ezpz_result_free(&r);

    /* Symmetry about a line shorter than 0.1. */
    double q[] = {0, 0, 0, 0.05, 1, 1, -1.2, 1.1};
    ezpz_constraint f[] = {ezpz_fixed(0, 0), ezpz_fixed(1, 0), ezpz_fixed(2, 0), ezpz_fixed(3, 0.05),
                           ezpz_fixed(4, 1), ezpz_fixed(5, 1), ezpz_symmetric(ln(0, 2), pt(4), pt(6))};
    CHECK(ezpz_solve(f, LEN(f), q, 8, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && near(q[6], -1, 1e-6) && near(q[7], 1, 1e-6) && r.warning_count == 0);
    ezpz_result_free(&r);
}

static void input(void)
{
    ezpz_result r;
    double x[] = {1, 2, 3, 4, 5, 6, 7, 8};
    ezpz_constraint c = ezpz_fixed(8, 0);
    CHECK(ezpz_solve(&c, 1, x, 8, NULL, &r) == EZPZ_BAD_VARIABLE);
    ezpz_result_free(&r);
    c = ezpz_fixed(0, NAN);
    CHECK(ezpz_solve(&c, 1, x, 8, NULL, &r) == EZPZ_BAD_NUMBER);
    c = ezpz_fixed(0, 5);
    c.weight = 0;
    CHECK(ezpz_solve(&c, 1, x, 8, NULL, &r) == EZPZ_BAD_NUMBER);
    c = ezpz_line_tangent_to_circle(ln(0, 2), (ezpz_circle){pt(4), 6}, EZPZ_INTERIOR);
    CHECK(ezpz_solve(&c, 1, x, 8, NULL, &r) == EZPZ_BAD_KIND);
    c.kind = (ezpz_kind)99;
    CHECK(ezpz_solve(&c, 1, x, 8, NULL, &r) == EZPZ_BAD_KIND);
    double bad[] = {INFINITY};
    c = ezpz_fixed(0, 5);
    CHECK(ezpz_solve(&c, 1, bad, 1, NULL, &r) == EZPZ_BAD_NUMBER);
    CHECK(x[0] == 1);

    CHECK(ezpz_solve(NULL, 0, x, 8, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && r.free_count == 8 && r.degrees_of_freedom == 8);
    ezpz_result_free(&r);
    CHECK(ezpz_solve(NULL, 0, NULL, 0, NULL, &r) == EZPZ_OK);
    ezpz_result_free(&r);
    ezpz_result_free(&r);

    /* Warnings name the caller's constraint, once, whatever its priority. */
    double y[] = {0, 0, 1, 0, 0, 0, 1, 1, 5};
    ezpz_constraint w[] = {ezpz_lines_at_angle(ln(0, 2), ln(4, 6), EZPZ_DEGREES(180)), ezpz_fixed(8, 5)};
    w[0].priority = 3;
    CHECK(ezpz_solve(w, 2, y, 9, NULL, &r) == EZPZ_OK);
    CHECK(r.priority_solved == 3 && r.warning_count == 1);
    if (r.warning_count) CHECK(r.warnings[0].kind == EZPZ_WARN_USE_PARALLEL && r.warnings[0].constraint == 0);
    ezpz_result_free(&r);

    double z[] = {0, 0, 0, 0};
    ezpz_constraint d = ezpz_distance(pt(0), pt(2), 5);
    CHECK(ezpz_solve(&d, 1, z, 4, NULL, &r) == EZPZ_OK);
    CHECK(!r.satisfied && r.warning_count == 1 && r.warnings[0].kind == EZPZ_WARN_DEGENERATE);
    ezpz_result_free(&r);

    /* The same variable twice in one constraint. */
    double u[] = {0, 0, 3, 0.1, 0.2, 4};
    ezpz_constraint p[] = {ezpz_fixed(0, 0), ezpz_fixed(1, 0), ezpz_horizontal(ln(0, 2)),
                           ezpz_perpendicular(ln(0, 2), ln(0, 4)), ezpz_equal_length(ln(0, 2), ln(0, 4)),
                           ezpz_distance(pt(0), pt(2), 3)};
    CHECK(ezpz_solve(p, LEN(p), u, 6, NULL, &r) == EZPZ_OK);
    CHECK(r.satisfied && r.degrees_of_freedom == 0 && near(u[4], 0, 1e-6) && near(u[5], 3, 1e-6));
    ezpz_result_free(&r);
}

int main(void)
{
    derivatives();
    redundancy();
    additions();
    input();
    printf(failures ? "%d failures\n" : "all passed\n", failures);
    return failures != 0;
}
