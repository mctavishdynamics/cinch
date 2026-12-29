/* A 40 x 20 rectangle, drawn carelessly, and then one dimension too many. */
#include "cinch.h"

#include <stdio.h>

int main(void)
{
    double v[] = {0.3, -0.2, 38, 1, 41, 22, -1, 19}; /* a, b, c, d */
    cinch_point a = {0, 1}, b = {2, 3}, c = {4, 5}, d = {6, 7};
    cinch_constraint sketch[] = {
        cinch_fixed(a.x, 0),
        cinch_fixed(a.y, 0),
        cinch_horizontal((cinch_line){a, b}),
        cinch_vertical((cinch_line){b, c}),
        cinch_horizontal((cinch_line){c, d}),
        cinch_vertical((cinch_line){d, a}),
        cinch_distance(a, b, 40),
        cinch_distance(b, c, 20),
        cinch_distance(d, c, 45), /* contradicts the first distance */
    };

    for (size_t count = 8; count <= 9; count++) {
        cinch_result r;
        cinch_status s = cinch_solve(sketch, count, v, 8, NULL, &r);
        if (s != CINCH_OK) {
            printf("error: %s\n", cinch_status_name(s));
            return 1;
        }
        printf("%s, %u degrees of freedom\n", r.satisfied ? "solved" : "not solved",
               (unsigned)r.degrees_of_freedom);
        for (int i = 0; i < 4; i++) printf("  %c = (%.3f, %.3f)\n", "abcd"[i], v[2 * i], v[2 * i + 1]);
        for (size_t i = 0; i < r.problem_count; i++) {
            const cinch_problem *p = &r.problems[i];
            printf("  constraint %u %s:", (unsigned)p->constraint,
                   p->kind == CINCH_CONFLICTING ? "conflicts with" : "repeats");
            for (size_t k = 0; k < p->other_count; k++) printf(" %u", (unsigned)p->others[k]);
            printf("\n");
        }
        cinch_result_free(&r);
    }
    return 0;
}
