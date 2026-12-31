// Polar branch-end powers including shunts, line charging and complex taps.
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef struct { double v, a, gs, bs; } Bus;
typedef struct { size_t i, j; double g, b, h, d; } Line;
typedef struct { double x, y; } Pair;

static void inject(size_t n, size_t m, const Bus *bus, const Line *line,
                   Pair *restrict voltage, Pair *restrict power) {
    for (size_t i = 0; i < n; ++i) {
        double v = bus[i].v, a = bus[i].a;
        voltage[i] = (Pair){v*cos(a), v*sin(a)};
        power[i] = (Pair){v*v*bus[i].gs, -v*v*bus[i].bs};
    }
    for (size_t k = 0; k < m; ++k) {
        Line l = line[k];
        size_t i = l.i, j = l.j;
        Pair a = voltage[i], b = voltage[j];
        double r = a.x*b.x + a.y*b.y, t = a.y*b.x - a.x*b.y;
        power[i].x += l.g*r + l.b*t;
        power[i].y += l.g*t - l.b*r;
        power[j].x += l.h*r - l.d*t;
        power[j].y -= l.h*t + l.d*r;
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
    Pair *p = calloc(n, sizeof *p), *q = calloc(n, sizeof *q);
    if (!bus || !line || !p || !q) return 1;
    for (Bus *u = bus; u < bus+n; ++u)
        if (scanf("%lf%lf%lf%lf", &u->v, &u->a, &u->gs, &u->bs) != 4) return 1;
    for (Line *l = line; l < line+m; ++l) {
        double r, x, charging, tap, shift;
        if (scanf("%zu%zu%lf%lf%lf%lf%lf", &l->i, &l->j, &r, &x, &charging,
                  &tap, &shift) != 7 || l->i >= n || l->j >= n) return 1;
        double z = r*r+x*x, g = r/z, b = -x/z;
        double c = cos(shift)/tap, s = sin(shift)/tap;
        bus[l->i].gs += g/(tap*tap);
        bus[l->i].bs += (b+charging/2)/(tap*tap);
        bus[l->j].gs += g;
        bus[l->j].bs += b+charging/2;
        l->g = -g*c+b*s;
        l->b = -b*c-g*s;
        l->h = -g*c-b*s;
        l->d = -b*c+g*s;
    }
    for (size_t run = 0; run <= runs; ++run) {
        long long start = nanos();
        for (size_t i = 0; i < repeats; ++i) {
            inject(n, m, bus, line, p, q);
            __asm__ volatile("" : : "r"(p), "r"(q) : "memory");
        }
        long long elapsed = nanos() - start;
        if (run) printf("%lld\n", elapsed);
    }
    for (size_t i = 0; i < n; ++i) printf("%.17g %.17g\n", q[i].x, q[i].y);
    free(q);
    free(p);
    free(line);
    free(bus);
}
