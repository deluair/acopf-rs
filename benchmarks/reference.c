// Chronological XB with the same KLU library and warm starts as ProfileFlow.
#define _POSIX_C_SOURCE 200809L
#include <klu.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef struct { double x, y; } Pair;
typedef struct { double vm, va, g, b, p, q, qmin, qmax; int type; } Bus;
typedef struct { size_t i, j; double g, b, h, d; } Line;
typedef struct {
    klu_common common;
    klu_symbolic *symbolic;
    klu_numeric *numeric;
    int n;
} Factor;

static Factor factor(int n) {
    Factor f = {.n = n};
    int nz;
    if (scanf("%d", &nz) != 1 || nz <= 0) exit(1);
    int *ptr = calloc(n+1, sizeof *ptr), *idx = calloc(nz, sizeof *idx);
    double *val = calloc(nz, sizeof *val);
    if (!ptr || !idx || !val) exit(1);
    for (int i = 0; i <= n; i++)
        if (scanf("%d", ptr+i) != 1 || ptr[i] < 0 || ptr[i] > nz ||
            (i && ptr[i] < ptr[i-1])) exit(1);
    if (ptr[0] || ptr[n] != nz) exit(1);
    for (int i = 0; i < nz; i++)
        if (scanf("%d%lf", idx+i, val+i) != 2 || idx[i] < 0 || idx[i] >= n) exit(1);
    klu_defaults(&f.common);
    f.common.tol = 1.;
    f.symbolic = klu_analyze(n, ptr, idx, &f.common);
    if (!f.symbolic) exit(1);
    f.numeric = klu_factor(ptr, idx, val, f.symbolic, &f.common);
    if (!f.numeric) exit(1);
    free(ptr);
    free(idx);
    free(val);
    return f;
}

static void solve(Factor *f, double *rhs) {
    if (!klu_solve(f->symbolic, f->numeric, f->n, 1, rhs, &f->common)) exit(1);
    for (int i = 0; i < f->n; ++i) if (!isfinite(rhs[i])) exit(1);
}

static void release(Factor *f) {
    klu_free_numeric(&f->numeric, &f->common);
    klu_free_symbolic(&f->symbolic, &f->common);
}

static void inject(size_t n, size_t m, const Bus *bus, const Line *line,
                   const double *restrict vm, const double *restrict va,
                   Pair *restrict voltage, Pair *restrict power) {
    for (size_t i = 0; i < n; ++i) {
        double v = vm[i], a = va[i];
        voltage[i] = (Pair){v*cos(a), v*sin(a)};
        power[i] = (Pair){v*v*bus[i].g, -v*v*bus[i].b};
    }
    for (size_t k = 0; k < m; ++k) {
        Line l = line[k];
        size_t i = l.i, j = l.j;
        Pair a = voltage[i], b = voltage[j];
        double r = fma(a.x,b.x,a.y*b.y), t = fma(a.y,b.x,-a.x*b.y);
        power[i].x = fma(l.g,r,fma(l.b,t,power[i].x));
        power[i].y = fma(l.g,t,fma(-l.b,r,power[i].y));
        power[j].x = fma(l.h,r,fma(-l.d,t,power[j].x));
        power[j].y = fma(-l.h,t,fma(-l.d,r,power[j].y));
    }
}

static long long nanos(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) exit(1);
    return t.tv_sec * 1000000000LL + t.tv_nsec;
}

int main(void) {
    size_t n, m, runs, hours;
    if (scanf("%zu%zu%zu%zu", &n, &m, &runs, &hours) != 4 || !n || !hours) return 1;
    Bus *bus = calloc(n, sizeof *bus);
    Line *line = calloc(m, sizeof *line);
    Pair *v = calloc(n, sizeof *v), *pq = calloc(n, sizeof *pq);
    Pair *out = calloc(hours, n * sizeof *out);
    double *vm = calloc(n, sizeof *vm), *va = calloc(n, sizeof *va);
    double *rhs = calloc(n, sizeof *rhs), *scale = calloc(hours, sizeof *scale);
    size_t *a = calloc(n, sizeof *a), *b = calloc(n, sizeof *b);
    int *reset = calloc(hours, sizeof *reset);
    if (!bus || !line || !v || !pq || !out || !vm || !va || !rhs ||
        !scale || !a || !b || !reset) return 1;
    int na = 0, nb = 0;
    for (size_t i = 0; i < n; ++i) {
        Bus *u = bus+i;
        if (scanf("%d%lf%lf%lf%lf%lf%lf%lf%lf", &u->type, &u->vm, &u->va,
                  &u->g, &u->b, &u->p, &u->q, &u->qmin, &u->qmax) != 9) return 1;
        if (u->type != 3) a[na++] = i;
        if (u->type == 1) b[nb++] = i;
    }
    for (Line *l = line; l < line+m; ++l) {
        double r, x, charging, tap, shift;
        if (scanf("%zu%zu%lf%lf%lf%lf%lf", &l->i, &l->j, &r, &x, &charging,
                  &tap, &shift) != 7 || l->i >= n || l->j >= n) return 1;
        double z = r*r+x*x, g = r/z, h = -x/z;
        double c = cos(shift)/tap, s = sin(shift)/tap;
        bus[l->i].g += g/(tap*tap);
        bus[l->i].b += (h+charging/2)/(tap*tap);
        bus[l->j].g += g;
        bus[l->j].b += h+charging/2;
        l->g = -g*c+h*s;
        l->b = -h*c-g*s;
        l->h = -g*c-h*s;
        l->d = -h*c+g*s;
    }
    Factor bp = factor(na), bq = factor(nb);
    for (size_t h = 0; h < hours; ++h)
        if (scanf("%lf%d", scale+h, reset+h) != 2) return 1;

    for (size_t run = 0; run <= runs; ++run) {
        long long start = nanos();
        for (size_t h = 0; h < hours; ++h) {
            if (reset[h]) {
                for (size_t i = 0; i < n; ++i) {
                    vm[i] = bus[i].vm;
                    va[i] = bus[i].va;
                }
            }
            double s = scale[h];
            for (int it = 0; ; it++) {
                if (it == 100) return 2;
                inject(n, m, bus, line, vm, va, v, pq);
                int ok = 1;
                for (int k = 0; k < na; ++k) {
                    size_t i = a[k];
                    double p = bus[i].p*s - pq[i].x;
                    ok &= fabs(p) <= 1e-12;
                    rhs[k] = p/vm[i];
                }
                for (int k = 0; ok && k < nb; ++k) {
                    size_t i = b[k];
                    ok &= fabs(bus[i].q*s - pq[i].y) <= 1e-12;
                }
                if (ok) break;
                solve(&bp, rhs);
                for (int k = 0; k < na; ++k) va[a[k]] += rhs[k];
                inject(n, m, bus, line, vm, va, v, pq);
                for (int k = 0; k < nb; ++k) {
                    size_t i = b[k];
                    rhs[k] = (bus[i].q*s - pq[i].y)/vm[i];
                }
                solve(&bq, rhs);
                for (int k = 0; k < nb; ++k) {
                    vm[b[k]] += rhs[k];
                    if (!isfinite(vm[b[k]]) || vm[b[k]] <= 0) return 3;
                }
            }
            for (size_t i = 0; i < n; ++i) {
                double q = pq[i].y-bus[i].q*s;
                if (bus[i].type != 1 &&
                    !(q >= bus[i].qmin-1e-9 && q <= bus[i].qmax+1e-9)) return 4;
                out[h*n+i] = (Pair){vm[i], va[i]};
            }
        }
        long long elapsed = nanos() - start;
        if (run) printf("%lld\n", elapsed);
    }
    for (size_t i = 0; i < n*hours; ++i) printf("%.17g %.17g\n", out[i].x, out[i].y);
    release(&bp);
    release(&bq);
    free(bus); free(line); free(v); free(pq); free(out); free(vm); free(va);
    free(rhs); free(scale); free(a); free(b); free(reset);
}
