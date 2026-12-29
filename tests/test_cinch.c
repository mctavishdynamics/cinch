/* What the comparison with the original cannot cover: derivatives, the reports the
 * original does not have, and wrong input. */
#include "cinch.h"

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
static bool is_free(const cinch_result *r, cinch_id v)
{
    for (size_t i = 0; i < r->free_count; i++)
        if (r->free[i] == v) return true;
    return false;
}
static bool names(const cinch_problem *p, uint32_t constraint)
{
    for (size_t i = 0; i < p->other_count; i++)
        if (p->others[i] == constraint) return true;
    return false;
}
static cinch_point pt(cinch_id i) { return (cinch_point){i, i + 1}; }
static cinch_line ln(cinch_id a, cinch_id b) { return (cinch_line){pt(a), pt(b)}; }

static void derivatives(void)
{
    int checked[CINCH_KIND_COUNT] = {0};
    for (int round = 0; round < 40000; round++) {
        cinch_constraint c = {.kind = (cinch_kind)(round % CINCH_KIND_COUNT), .weight = 1};
        double x[8];
        for (cinch_id i = 0; i < 8; i++) c.vars[i] = i, x[i] = uniform(-10, 10);
        bool circles = c.kind == CINCH_CIRCLE_TANGENT_TO_CIRCLE;
        c.side = circles ? (round & 64 ? CINCH_EXTERIOR : CINCH_INTERIOR) : (round & 64 ? CINCH_LEFT : CINCH_RIGHT);
        c.value = uniform(-3, 3);
        double r[2], d[2][8], lo[2], hi[2], h = 1e-5;
        if (!cinch_residual(&c, x, r, d)) continue;
        for (unsigned k = 0; k < cinch_var_count(c.kind); k++) {
            double keep = x[k];
            x[k] = keep - h;
            cinch_residual(&c, x, lo, NULL);
            x[k] = keep + h;
            cinch_residual(&c, x, hi, NULL);
            x[k] = keep;
            for (unsigned e = 0; e < cinch_equation_count(c.kind); e++) {
                /* Skip where the formula switches between two cases. */
                if (fabs(hi[e] + lo[e] - 2 * r[e]) > 1e-6) continue;
                double slope = (hi[e] - lo[e]) / (2 * h);
                if (!near(slope, d[e][k], 1e-4 * (1 + fabs(slope)))) {
                    failures++;
                    printf("%s: equation %u, variable %u: %g, measured %g\n", cinch_kind_name(c.kind), e, k, d[e][k], slope);
                }
                checked[c.kind]++;
            }
        }
    }
    for (int k = 0; k < CINCH_KIND_COUNT; k++) CHECK(checked[k] > 500);
}

/* A rectangle with one diagonal; every way of saying too much about it. */
static void redundancy(void)
{
    double x[] = {0, 0, 4.1, 0.1, 3.9, 3.2, 0, 2.9, 9, 9};
    cinch_constraint c[] = {
        cinch_fixed(0, 0), cinch_fixed(1, 0),
        cinch_horizontal(ln(0, 2)), cinch_vertical(ln(2, 4)), cinch_horizontal(ln(4, 6)),
        cinch_vertical(ln(6, 0)), cinch_distance(pt(0), pt(2), 4), cinch_distance(pt(2), pt(4), 3),
        cinch_distance(pt(0), pt(4), 5),
    };
    cinch_result r;
    CHECK(cinch_solve(c, 8, x, 10, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && r.converged && r.problem_count == 0 && r.all_priorities_used);
    CHECK(r.degrees_of_freedom == 2 && r.free_count == 2 && is_free(&r, 8) && is_free(&r, 9));
    CHECK(near(x[4], 4, 1e-7) && near(x[5], 3, 1e-7) && x[8] == 9);
    cinch_result_free(&r);

    CHECK(cinch_solve(c, 9, x, 10, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && r.problem_count == 1 && r.degrees_of_freedom == 2);
    if (r.problem_count == 1) {
        const cinch_problem *p = r.problems;
        CHECK(p->kind == CINCH_REDUNDANT && p->constraint == 8 && p->other_count == 4);
        CHECK(names(p, 2) && names(p, 3) && names(p, 6) && names(p, 7));
    }
    cinch_result_free(&r);

    c[8] = cinch_distance(pt(0), pt(4), 5.5);
    CHECK(cinch_solve(c, 9, x, 10, NULL, &r) == CINCH_OK);
    CHECK(!r.satisfied && r.unsatisfied_count > 0 && r.problem_count == 1);
    if (r.problem_count == 1) CHECK(r.problems->kind == CINCH_CONFLICTING && r.problems->constraint == 8 && r.problems->other_count == 4);
    cinch_result_free(&r);

    /* The same with a priority: the diagonal gives way and the rest is exact. */
    c[8].priority = 1;
    CHECK(cinch_solve(c, 9, x, 10, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && !r.all_priorities_used && r.priority_solved == 0 && r.rejected_count > 0);
    CHECK(r.problem_count == 1 && r.problems->kind == CINCH_CONFLICTING && r.problems->constraint == 8);
    CHECK(near(x[4], 4, 1e-7) && near(x[5], 3, 1e-7));
    cinch_result_free(&r);

    /* Half of a coincidence is known already. */
    double y[] = {0, 1, 0, 1};
    cinch_constraint h[] = {cinch_horizontal(ln(0, 2)), cinch_coincident(pt(0), pt(2))};
    CHECK(cinch_solve(h, 2, y, 4, NULL, &r) == CINCH_OK);
    CHECK(r.problem_count == 1 && r.problems->kind == CINCH_PARTLY_REDUNDANT && r.problems->constraint == 1);
    cinch_result_free(&r);

    /* A point on an arc uses two equations for one fact. Not a problem. */
    double z[] = {0, 0, 5, 0, 0, 5, 3, 3};
    cinch_arc a = {pt(0), pt(2), pt(4)};
    cinch_constraint on[] = {cinch_is_arc(a), cinch_point_on_arc(pt(6), a)};
    CHECK(cinch_solve(on, 2, z, 8, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && r.problem_count == 0 && r.degrees_of_freedom == 6);
    cinch_result_free(&r);

    /* No triangle has sides 1, 1 and 5. */
    double t[] = {0, 0, 1, 0.5, 5, 0};
    cinch_constraint tri[] = {cinch_distance(pt(0), pt(2), 1), cinch_distance(pt(2), pt(4), 1), cinch_distance(pt(0), pt(4), 5)};
    CHECK(cinch_solve(tri, 3, t, 6, NULL, &r) == CINCH_OK);
    CHECK(!r.satisfied && r.problem_count == 1 && r.problems->kind == CINCH_CONFLICTING && r.problems->other_count == 2);
    cinch_result_free(&r);

    /* Two separate contradictions are two problems; a third part is untouched. */
    double u[] = {0, 0, 1};
    cinch_constraint two[] = {cinch_fixed(0, 1), cinch_fixed(1, 1), cinch_fixed(0, 2), cinch_fixed(1, 3), cinch_fixed(2, 7)};
    CHECK(cinch_solve(two, 5, u, 3, NULL, &r) == CINCH_OK);
    CHECK(r.problem_count == 2 && r.unsatisfied_count == 4 && near(u[2], 7, 1e-6));
    if (r.problem_count == 2) CHECK(r.problems[0].constraint == 2 && names(&r.problems[0], 0) && r.problems[1].constraint == 3 && names(&r.problems[1], 1));
    cinch_result_free(&r);

    /* A repetition inside a contradiction is still only a repetition. */
    double v[] = {0};
    cinch_constraint rep[] = {cinch_fixed(0, 1), cinch_fixed(0, 2), cinch_fixed(0, 1)};
    CHECK(cinch_solve(rep, 3, v, 1, NULL, &r) == CINCH_OK);
    CHECK(r.problem_count == 2 && r.problems[0].kind == CINCH_CONFLICTING && r.problems[0].constraint == 1);
    if (r.problem_count == 2) CHECK(r.problems[1].kind == CINCH_REDUNDANT && r.problems[1].constraint == 2 && names(&r.problems[1], 0));
    cinch_result_free(&r);

    /* The less important one is blamed, under the caller's number for it. */
    rep[0].priority = 1;
    cinch_constraint order[] = {rep[0], rep[2]};
    CHECK(cinch_solve(order, 2, v, 1, NULL, &r) == CINCH_OK);
    CHECK(r.problem_count == 1 && r.problems[0].constraint == 0 && names(&r.problems[0], 1));
    cinch_result_free(&r);
}

/* What this port adds, or does differently from the original. */
static void additions(void)
{
    cinch_result r;
    /* A line, an arc and a line: a rounded corner of radius 2. */
    double x[] = {0, 0, 7, 0.2, 10, 3, 10, 10, 8, 2.2};
    cinch_arc a = {pt(8), pt(2), pt(4)};
    cinch_constraint c[] = {
        cinch_fixed(0, 0), cinch_fixed(1, 0), cinch_horizontal(ln(0, 2)), cinch_vertical(ln(4, 6)),
        cinch_fixed(6, 10), cinch_fixed(7, 10), cinch_arc_radius(a, 2),
        cinch_line_arc_joint(ln(0, 2), a.center, a.start), cinch_line_arc_joint(ln(4, 6), a.center, a.end),
    };
    CHECK(cinch_solve(c, LEN(c), x, 10, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && r.degrees_of_freedom == 0 && r.problem_count == 0);
    CHECK(near(x[8], 8, 1e-6) && near(x[9], 2, 1e-6) && near(x[2], 8, 1e-6) && near(x[5], 2, 1e-6));
    cinch_result_free(&r);

    /* A line that touches an arc's circle somewhere else than at its ends. */
    double y[] = {-5, 3, 5, 4, 0, 0, 2, 0, 0, 2};
    cinch_arc b = {pt(4), pt(6), pt(8)};
    cinch_constraint t[] = {cinch_fixed(4, 0), cinch_fixed(5, 0), cinch_arc_radius(b, 2),
                            cinch_horizontal(ln(0, 2)), cinch_line_tangent_to_arc(ln(0, 2), b, CINCH_SIDE_AUTO)};
    CHECK(cinch_solve(t, LEN(t), y, 10, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && near(y[1], 2, 1e-6) && near(y[3], 2, 1e-6));
    cinch_result_free(&r);

    /* Two arcs that run into each other smoothly. */
    double s[] = {0, 0, 2, 0.1, 5, 0.3};
    cinch_constraint j[] = {cinch_fixed(0, 0), cinch_fixed(1, 0), cinch_fixed(2, 2), cinch_fixed(3, 0),
                            cinch_arc_arc_joint(pt(0), pt(4), pt(2)), cinch_distance(pt(2), pt(4), 3)};
    CHECK(cinch_solve(j, LEN(j), s, 6, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && near(s[4], 5, 1e-6) && near(s[5], 0, 1e-6));
    cinch_result_free(&r);

    /* The circle really gets the arc's radius. */
    double m[] = {1, 1, 9, 0, 0, 3, 0, 0, 3};
    cinch_arc e = {pt(3), pt(5), pt(7)};
    cinch_constraint k[5] = {cinch_fixed(3, 0), cinch_fixed(4, 0), cinch_arc_radius(e, 3)};
    cinch_circle_matches_arc((cinch_circle){pt(0), 2}, e, &k[3]);
    CHECK(cinch_solve(k, 5, m, 9, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && near(m[2], 3, 1e-6) && near(m[0], 0, 1e-6));
    cinch_result_free(&r);

    /* Symmetry about a line shorter than 0.1. */
    double q[] = {0, 0, 0, 0.05, 1, 1, -1.2, 1.1};
    cinch_constraint f[] = {cinch_fixed(0, 0), cinch_fixed(1, 0), cinch_fixed(2, 0), cinch_fixed(3, 0.05),
                            cinch_fixed(4, 1), cinch_fixed(5, 1), cinch_symmetric(ln(0, 2), pt(4), pt(6))};
    CHECK(cinch_solve(f, LEN(f), q, 8, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && near(q[6], -1, 1e-6) && near(q[7], 1, 1e-6) && r.warning_count == 0);
    cinch_result_free(&r);
}

static void input(void)
{
    cinch_result r;
    double x[] = {1, 2, 3, 4, 5, 6, 7, 8};
    cinch_constraint c = cinch_fixed(8, 0);
    CHECK(cinch_solve(&c, 1, x, 8, NULL, &r) == CINCH_BAD_VARIABLE);
    cinch_result_free(&r);
    c = cinch_fixed(0, NAN);
    CHECK(cinch_solve(&c, 1, x, 8, NULL, &r) == CINCH_BAD_NUMBER);
    c = cinch_fixed(0, 5);
    c.weight = 0;
    CHECK(cinch_solve(&c, 1, x, 8, NULL, &r) == CINCH_BAD_NUMBER);
    c = cinch_line_tangent_to_circle(ln(0, 2), (cinch_circle){pt(4), 6}, CINCH_INTERIOR);
    CHECK(cinch_solve(&c, 1, x, 8, NULL, &r) == CINCH_BAD_KIND);
    c.kind = (cinch_kind)99;
    CHECK(cinch_solve(&c, 1, x, 8, NULL, &r) == CINCH_BAD_KIND);
    double bad[] = {INFINITY};
    c = cinch_fixed(0, 5);
    CHECK(cinch_solve(&c, 1, bad, 1, NULL, &r) == CINCH_BAD_NUMBER);
    CHECK(x[0] == 1);

    CHECK(cinch_solve(NULL, 0, x, 8, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && r.free_count == 8 && r.degrees_of_freedom == 8);
    cinch_result_free(&r);
    CHECK(cinch_solve(NULL, 0, NULL, 0, NULL, &r) == CINCH_OK);
    cinch_result_free(&r);
    cinch_result_free(&r);

    /* Warnings name the caller's constraint, once, whatever its priority. */
    double y[] = {0, 0, 1, 0, 0, 0, 1, 1, 5};
    cinch_constraint w[] = {cinch_lines_at_angle(ln(0, 2), ln(4, 6), CINCH_DEGREES(180)), cinch_fixed(8, 5)};
    w[0].priority = 3;
    CHECK(cinch_solve(w, 2, y, 9, NULL, &r) == CINCH_OK);
    CHECK(r.priority_solved == 3 && r.warning_count == 1);
    if (r.warning_count) CHECK(r.warnings[0].kind == CINCH_WARN_USE_PARALLEL && r.warnings[0].constraint == 0);
    cinch_result_free(&r);

    double z[] = {0, 0, 0, 0};
    cinch_constraint d = cinch_distance(pt(0), pt(2), 5);
    CHECK(cinch_solve(&d, 1, z, 4, NULL, &r) == CINCH_OK);
    CHECK(!r.satisfied && r.warning_count == 1 && r.warnings[0].kind == CINCH_WARN_DEGENERATE);
    cinch_result_free(&r);

    /* The same variable twice in one constraint. */
    double u[] = {0, 0, 3, 0.1, 0.2, 4};
    cinch_constraint p[] = {cinch_fixed(0, 0), cinch_fixed(1, 0), cinch_horizontal(ln(0, 2)),
                            cinch_perpendicular(ln(0, 2), ln(0, 4)), cinch_equal_length(ln(0, 2), ln(0, 4)),
                            cinch_distance(pt(0), pt(2), 3)};
    CHECK(cinch_solve(p, LEN(p), u, 6, NULL, &r) == CINCH_OK);
    CHECK(r.satisfied && r.degrees_of_freedom == 0 && near(u[4], 0, 1e-6) && near(u[5], 3, 1e-6));
    cinch_result_free(&r);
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
