// Polar branch-end powers including shunts, line charging and complex taps.
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef struct { double v, a, gs, bs; } Bus;
typedef struct { size_t i, j; double r, x, b, tap, shift; } Line;

static void inject(size_t n, size_t m, const Bus *bus, const Line *line,
                   double *restrict p, double *restrict q) {
    for (size_t i = 0; i < n; ++i) {
        double v2 = bus[i].v * bus[i].v;
        p[i] = v2 * bus[i].gs;
        q[i] = -v2 * bus[i].bs;
    }
    for (size_t k = 0; k < m; ++k) {
        Line l = line[k];
        size_t i = l.i, j = l.j;
        double z2 = l.r*l.r + l.x*l.x;
        double g = l.r / z2, b = -l.x / z2, sh = b + l.b/2;
        double u = bus[i].v / l.tap, v = bus[j].v;
        double d = bus[i].a - bus[j].a - l.shift;
        double c = u*v*cos(d), s = u*v*sin(d);
        p[i] += g*(u*u-c) - b*s;
        q[i] += -sh*u*u + b*c - g*s;
        p[j] += g*(v*v-c) + b*s;
        q[j] += -sh*v*v + b*c + g*s;
    }
}

static long long nanos(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) exit(1);
    return t.tv_sec * 1000000000LL + t.tv_nsec;
}

int main(void) {
    size_t n, m, runs, repeats;
    if (scanf("%zu%zu%zu%zu", &n, &m, &runs, &repeats) != 4) return 1;
    Bus *bus = calloc(n, sizeof *bus);
    Line *line = calloc(m, sizeof *line);
    double *p = calloc(n, sizeof *p), *q = calloc(n, sizeof *q);
    if (!bus || !line || !p || !q) return 1;
    for (Bus *u = bus; u < bus+n; ++u)
        if (scanf("%lf%lf%lf%lf", &u->v, &u->a, &u->gs, &u->bs) != 4) return 1;
    for (Line *l = line; l < line+m; ++l)
        if (scanf("%zu%zu%lf%lf%lf%lf%lf", &l->i, &l->j, &l->r, &l->x, &l->b,
                  &l->tap, &l->shift) != 7 || l->i >= n || l->j >= n) return 1;
    for (size_t run = 0; run <= runs; ++run) {
        long long start = nanos();
        for (size_t i = 0; i < repeats; ++i) {
            inject(n, m, bus, line, p, q);
            __asm__ volatile("" : : "r"(p), "r"(q) : "memory");
        }
        long long elapsed = nanos() - start;
        if (run) printf("%lld\n", elapsed);
    }
    for (size_t i = 0; i < n; ++i) printf("%.17g %.17g\n", p[i], q[i]);
    free(q);
    free(p);
    free(line);
    free(bus);
}
