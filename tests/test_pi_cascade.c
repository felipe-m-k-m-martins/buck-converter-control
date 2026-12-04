/*
 * PC test of firmware/pi_cascade.c.
 *
 * Without arguments: unit tests of the Tustin integrators, the limits and
 * the anti-windup.
 *
 * With a CSV file: replays a trace of the Python simulation
 * (analysis/digital_pi.py) through the C controller and compares the duty
 * cycle of every period. File format:
 *     line 1: kp_i,ki_i,kp_v,ki_v,ts,d_min,d_max   (names)
 *     line 2: the values
 *     line 3: vref,v,i,duty                        (names)
 *     then one line per switching period: the samples given to the
 *     controller and the duty cycle the Python controller computed from them.
 *
 *     test_pi_cascade                     unit tests
 *     test_pi_cascade trace.csv [tol]     unit tests and trace replay
 *
 * Exit code 0 when every check passes.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "pi_cascade.h"

static int failures = 0;

static void check(int ok, const char *what)
{
    if (!ok) {
        printf("FAIL: %s\n", what);
        failures++;
    }
}

static int close_to(double a, double b, double tol)
{
    return fabs(a - b) <= tol * (1.0 + fabs(b));
}

static pi_cascade_params_t example_params(void)
{
    /* Digital gains of analysis/digital_pi.py, 20 kHz sampling. */
    pi_cascade_params_t p = {0.0576, 90.5, 0.591, 1257.0, 50e-6, 0.0, 0.95};
    return p;
}

static void test_zero_error(void)
{
    pi_cascade_t c;
    pi_cascade_params_t p = example_params();
    pi_cascade_init(&c, &p);
    double d = pi_cascade_step(&c, 5.0, 5.0, 0.0);
    check(d == 0.0, "zero error gives zero duty");
    check(c.saturated == 0, "zero duty at the lower limit is not counted as saturated");
}

static void test_first_step(void)
{
    /* One small error: every term can be written by hand. */
    pi_cascade_t c;
    pi_cascade_params_t p = example_params();
    pi_cascade_init(&c, &p);
    double ev = 0.01;
    double int_v = p.ki_v * p.ts / 2 * ev;
    double iref = p.kp_v * ev + int_v;
    double int_i = p.ki_i * p.ts / 2 * iref;
    double d_expected = p.kp_i * iref + int_i;
    double d = pi_cascade_step(&c, 1.0 + ev, 1.0, 0.0);
    check(close_to(c.iref, iref, 1e-6), "current reference after one step");
    check(close_to(d, d_expected, 1e-6), "duty cycle after one step");
    check(close_to(c.int_v, int_v, 1e-6), "voltage integrator after one step");
    check(close_to(c.int_i, int_i, 1e-6), "current integrator after one step");

    /* Second step with the same error: Tustin adds ki ts / 2 (e + e_prev). */
    double int_v2 = int_v + p.ki_v * p.ts / 2 * (ev + ev);
    double iref2 = p.kp_v * ev + int_v2;
    double int_i2 = int_i + p.ki_i * p.ts / 2 * (iref2 + iref);
    d = pi_cascade_step(&c, 1.0 + ev, 1.0, 0.0);
    check(close_to(c.int_v, int_v2, 1e-6), "voltage integrator after two steps");
    check(close_to(d, p.kp_i * iref2 + int_i2, 1e-6), "duty cycle after two steps");
}

static void test_upper_limit_and_antiwindup(void)
{
    pi_cascade_t c;
    pi_cascade_params_t p = example_params();
    pi_cascade_init(&c, &p);
    for (int k = 0; k < 1000; k++) {
        double d = pi_cascade_step(&c, 100.0, 0.0, 0.0);
        check(d == p.d_max, "large error holds the duty cycle at d_max");
        if (d != p.d_max) {
            break;
        }
    }
    check(c.saturated == 1, "saturation flag set at d_max");
    check(c.int_i == 0.0 && c.int_v == 0.0, "integrators do not move while saturated");

    /* As soon as the error is small the controller leaves the limit at once. */
    double d = pi_cascade_step(&c, 100.0, 99.99, 0.0);
    check(d < p.d_max, "no windup: duty leaves d_max on the first small error");
}

static void test_lower_limit(void)
{
    pi_cascade_t c;
    pi_cascade_params_t p = example_params();
    pi_cascade_init(&c, &p);
    double d = pi_cascade_step(&c, 0.0, 12.0, 15.0);
    check(d == p.d_min, "negative command is limited to d_min");
    check(c.saturated == 1, "saturation flag set at d_min");
    check(c.int_i == 0.0 && c.int_v == 0.0, "integrators held at d_min");
}

static void test_reset(void)
{
    pi_cascade_t c;
    pi_cascade_params_t p = example_params();
    pi_cascade_init(&c, &p);
    pi_cascade_step(&c, 1.01, 1.0, 0.0);
    pi_cascade_reset(&c);
    check(c.int_i == 0.0 && c.int_v == 0.0 && c.ei_prev == 0.0 && c.ev_prev == 0.0,
          "reset clears the state");
}

static int read_line(FILE *f, char *buf, size_t n)
{
    return fgets(buf, (int)n, f) != NULL;
}

static int replay(const char *path, double tol)
{
    FILE *f = fopen(path, "r");
    if (!f) {
        printf("cannot open %s\n", path);
        return 1;
    }
    char line[512];
    double v[7];
    if (!read_line(f, line, sizeof line) || !read_line(f, line, sizeof line) ||
        sscanf(line, "%lf,%lf,%lf,%lf,%lf,%lf,%lf", &v[0], &v[1], &v[2], &v[3], &v[4], &v[5], &v[6]) != 7 ||
        !read_line(f, line, sizeof line)) {
        printf("bad header in %s\n", path);
        fclose(f);
        return 1;
    }
    pi_cascade_params_t p = {(pi_real_t)v[0], (pi_real_t)v[1], (pi_real_t)v[2], (pi_real_t)v[3],
                             (pi_real_t)v[4], (pi_real_t)v[5], (pi_real_t)v[6]};
    pi_cascade_t c;
    pi_cascade_init(&c, &p);

    long n = 0, n_sat = 0, worst_n = -1;
    double worst = 0.0;
    while (read_line(f, line, sizeof line)) {
        double vref, vm, im, d_py;
        if (sscanf(line, "%lf,%lf,%lf,%lf", &vref, &vm, &im, &d_py) != 4) {
            continue;
        }
        double d = pi_cascade_step(&c, (pi_real_t)vref, (pi_real_t)vm, (pi_real_t)im);
        double err = fabs(d - d_py);
        if (err > worst) {
            worst = err;
            worst_n = n;
        }
        n_sat += c.saturated;
        n++;
    }
    fclose(f);
    printf("replay: %ld periods, %ld saturated, largest duty difference %.3g (period %ld), "
           "precision %s\n", n, n_sat, worst, worst_n, sizeof(pi_real_t) == sizeof(double) ? "double" : "float");
    check(n > 0, "trace has samples");
    check(worst <= tol, "duty cycle matches the Python controller");
    return 0;
}

int main(int argc, char **argv)
{
    test_zero_error();
    test_first_step();
    test_upper_limit_and_antiwindup();
    test_lower_limit();
    test_reset();
    if (argc > 1) {
        double tol = argc > 2 ? atof(argv[2]) : 1e-9;
        if (replay(argv[1], tol) != 0) {
            failures++;
        }
    }
    if (failures == 0) {
        printf("all checks passed\n");
        return 0;
    }
    printf("%d check(s) failed\n", failures);
    return 1;
}
