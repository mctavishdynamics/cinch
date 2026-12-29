/* Solves the problems in a file that the original ezpz has already answered, and
 * compares. See compare/ for where such files come from.
 *
 *   compare FILE [ALLOWED]    fails if more than ALLOWED problems differ
 *   compare --time FILE       only measures */
#include "cinch.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { double *item; size_t count, room; } numbers;

static void push(numbers *n, double v)
{
    if (n->count == n->room) {
        n->room = n->room ? n->room * 2 : 64;
        n->item = realloc(n->item, n->room * sizeof *n->item);
        if (!n->item) abort();
    }
    n->item[n->count++] = v;
}

static void read_numbers(numbers *n, char *text)
{
    n->count = 0;
    for (char *w = strtok(text, " \n"); w; w = strtok(NULL, " \n")) push(n, strtod(w, NULL));
}

static bool same_list(const numbers *want, const uint32_t *got, size_t count)
{
    if (want->count != count) return false;
    for (size_t i = 0; i < count; i++)
        if ((uint32_t)want->item[i] != got[i]) return false;
    return true;
}

static double now(void)
{
    struct timespec t;
    timespec_get(&t, TIME_UTC);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

int main(int argc, char **argv)
{
    bool timing = argc > 2 && !strcmp(argv[1], "--time");
    if (argc < 2) return 2;
    FILE *f = fopen(argv[timing ? 2 : 1], "r");
    if (!f) return perror(argv[timing ? 2 : 1]), 2;
    long allowed = argc > 2 && !timing ? strtol(argv[2], NULL, 10) : 0;

    size_t line_room = 1 << 24, room = 0, count = 0;
    char *line = malloc(line_room), name[128] = "";
    cinch_constraint *c = NULL;
    numbers values = {0}, solution = {0}, unsatisfied = {0}, is_free = {0};
    int converged = 0;
    unsigned iterations = 0, priority = 0;
    bool refused = false;
    long total = 0, differ = 0, met = 0, unmet_both = 0, path = 0, only_c = 0, only_rust = 0, free_differs = 0, drifted = 0;
    if (!line) return 2;

    while (fgets(line, (int)line_room, f)) {
        char *rest = strchr(line, ' ');
        if (rest) *rest++ = 0;
        else line[strcspn(line, "\n")] = 0, rest = line + strlen(line);

        if (!strcmp(line, "problem")) {
            rest[strcspn(rest, "\n")] = 0;
            snprintf(name, sizeof name, "%s", rest);
            count = 0;
            refused = false;
        } else if (!strcmp(line, "values")) {
            read_numbers(&values, rest);
        } else if (!strcmp(line, "expect")) {
            if (sscanf(rest, "%d %u %u", &converged, &iterations, &priority) != 3) return 2;
        } else if (!strcmp(line, "solution")) {
            read_numbers(&solution, rest);
        } else if (!strcmp(line, "unsatisfied")) {
            read_numbers(&unsatisfied, rest);
        } else if (!strcmp(line, "free")) {
            read_numbers(&is_free, rest);
        } else if (!strcmp(line, "error")) {
            refused = true;
        } else if (!strcmp(line, "solve") && timing) {
            double best[2] = {INFINITY, INFINITY};
            cinch_result r = {0};
            for (int k = 0; k < 10; k++) {
                double *x = malloc((values.count + 1) * sizeof *x);
                if (!x) return 2;
                memcpy(x, values.item, values.count * sizeof *x);
                cinch_config config = cinch_default_config();
                config.analyze = k & 1;
                cinch_result_free(&r);
                double begin = now();
                cinch_solve(c, count, x, values.count, &config, &r);
                best[k & 1] = fmin(best[k & 1], now() - begin);
                free(x);
            }
            printf("%s: %zu variables, %zu constraints, %u iterations, %s, %.3f ms, with analysis %.3f ms\n",
                   name, values.count, count, r.iterations, r.satisfied ? "met" : "not met",
                   best[0] * 1e3, best[1] * 1e3);
            cinch_result_free(&r);
        } else if (!strcmp(line, "solve")) {
        } else if (!strcmp(line, "done")) {
            total++;
            double *x = malloc((values.count + 1) * sizeof *x);
            if (!x) return 2;
            memcpy(x, values.item, values.count * sizeof *x);
            cinch_result r;
            cinch_status s = cinch_solve(c, count, x, values.count, NULL, &r);
            const char *why = NULL;
            double worst = 0, worst_fixed = 0;
            if (s != CINCH_OK || refused) {
                if ((s != CINCH_OK) != refused) why = "refused by one";
            } else {
                for (size_t i = 0, k = 0; i < values.count; i++) {
                    double by = fabs(x[i] - solution.item[i]);
                    worst = fmax(worst, by);
                    if (k < r.free_count && r.free[k] == i) k++;
                    else worst_fixed = fmax(worst_fixed, by);
                }
                bool rust_met = unsatisfied.count == 0;
                if (priority != r.priority_solved) why = "another priority reached";
                else if (rust_met && !r.satisfied) why = "only the original met it", only_rust++;
                else if (!rust_met && r.satisfied) why = "only the port met it", only_c++;
                else if (!rust_met) {
                    unmet_both++;
                    if (converged && r.converged &&
                        (worst > 1e-4 || !same_list(&unsatisfied, r.unsatisfied, r.unsatisfied_count)))
                        why = "another compromise";
                } else {
                    met++;
                    /* Rounding can push a sketch along where it is free to move, in
                     * either program. Only that may differ, and only a little. */
                    if (worst > 1e-5 && worst <= 1e-2 && worst_fixed <= 1e-5) drifted++;
                    if (worst > 1e-2 || worst_fixed > 1e-5) why = "another solution", path++;
                    else if (!same_list(&is_free, r.free, r.free_count))
                        why = "other free variables", free_differs++;
                }
            }
            if (why) {
                differ++;
                printf("%s: %s (by %.2g; %u and %u iterations, converged %d and %d)\n", name, why, worst,
                       iterations, s == CINCH_OK ? r.iterations : 0, converged, s == CINCH_OK && r.converged);
            }
            cinch_result_free(&r);
            free(x);
        } else {
            if (count == room) {
                room = room ? room * 2 : 64;
                c = realloc(c, room * sizeof *c);
                if (!c) return 2;
            }
            cinch_constraint *n = &c[count++];
            *n = (cinch_constraint){.kind = CINCH_KIND_COUNT};
            for (int k = 0; k < CINCH_KIND_COUNT; k++)
                if (!strcmp(line, cinch_kind_name((cinch_kind)k))) n->kind = (cinch_kind)k;
            char side[16];
            int used;
            if (n->kind == CINCH_KIND_COUNT ||
                sscanf(rest, "%u %lf %15s %lf%n", &n->priority, &n->weight, side, &n->value, &used) != 4)
                return fprintf(stderr, "%s: cannot read '%s'\n", name, line), 2;
            static const char *const sides[] = {"auto", "left", "right", "exterior", "interior"};
            for (int k = 0; k < 5; k++)
                if (!strcmp(side, sides[k])) n->side = (cinch_side)k;
            rest += used;
            for (unsigned k = 0; k < cinch_var_count(n->kind); k++)
                n->vars[k] = (cinch_id)strtoul(rest, &rest, 10);
        }
    }
    if (!timing) {
        printf("%ld problems: %ld met by both, %ld by neither, %ld only by the port, %ld only by the original\n",
               total, met, unmet_both, only_c, only_rust);
        printf("%ld agree but for a drift of at most 0.01 along what is free\n", drifted);
        printf("%ld differ, of which %ld in the solution found and %ld in what is free\n", differ, path, free_differs);
    }
    fclose(f);
    free(line), free(c);
    free(values.item), free(solution.item), free(unsatisfied.item), free(is_free.item);
    return !timing && (differ > allowed || total == 0);
}
