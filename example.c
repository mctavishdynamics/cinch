/* A 40 x 20 rectangle, drawn carelessly, and then one dimension too many. */
#include "ezpz.h"

#include <stdio.h>

int main(void)
{
    double v[] = {0.3, -0.2, 38, 1, 41, 22, -1, 19}; /* a, b, c, d */
    ezpz_point a = {0, 1}, b = {2, 3}, c = {4, 5}, d = {6, 7};
    ezpz_constraint sketch[] = {
        ezpz_fixed(a.x, 0),
        ezpz_fixed(a.y, 0),
        ezpz_horizontal((ezpz_line){a, b}),
        ezpz_vertical((ezpz_line){b, c}),
        ezpz_horizontal((ezpz_line){c, d}),
        ezpz_vertical((ezpz_line){d, a}),
        ezpz_distance(a, b, 40),
        ezpz_distance(b, c, 20),
        ezpz_distance(d, c, 45), /* contradicts the first distance */
    };

    for (size_t count = 8; count <= 9; count++) {
        ezpz_result r;
        ezpz_status s = ezpz_solve(sketch, count, v, 8, NULL, &r);
        if (s != EZPZ_OK) {
            printf("error: %s\n", ezpz_status_name(s));
            return 1;
        }
        printf("%s, %u degrees of freedom\n", r.satisfied ? "solved" : "not solved",
               (unsigned)r.degrees_of_freedom);
        for (int i = 0; i < 4; i++) printf("  %c = (%.3f, %.3f)\n", "abcd"[i], v[2 * i], v[2 * i + 1]);
        for (size_t i = 0; i < r.problem_count; i++) {
            const ezpz_problem *p = &r.problems[i];
            printf("  constraint %u %s:", (unsigned)p->constraint,
                   p->kind == EZPZ_CONFLICTING ? "conflicts with" : "repeats");
            for (size_t k = 0; k < p->other_count; k++) printf(" %u", (unsigned)p->others[k]);
            printf("\n");
        }
        ezpz_result_free(&r);
    }
    return 0;
}
