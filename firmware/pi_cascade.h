/*
 * Cascaded PI controller for the buck converter: outer voltage loop, inner
 * current loop, Tustin discretization and anti-windup.
 *
 * Simulation and PC tests only; this code was not run on a microcontroller
 * or on the converter.
 *
 * Same controller as analysis/digital_pi.py:
 *   - both PIs discretized with the Tustin rule at the sampling period ts
 *     (one switching period);
 *   - the voltage PI gives the inductor current reference, the current PI
 *     gives the duty cycle;
 *   - the duty cycle is limited to [d_min, d_max];
 *   - anti-windup by conditional integration: when the duty cycle is
 *     saturated, neither integrator is updated in that step.
 *
 * Intended use: call pi_cascade_step() once per switching period with the
 * samples of vo and iL taken at the start of the period (middle of the off
 * time with center-aligned PWM), and load the returned duty cycle into the
 * PWM compare register for the next period.
 *
 * PI_REAL is float by default (single precision, as on a microcontroller
 * with a single precision FPU). Compile with -DPI_REAL=double to get the
 * same arithmetic as the Python simulation.
 */
#ifndef PI_CASCADE_H
#define PI_CASCADE_H

#ifndef PI_REAL
#define PI_REAL float
#endif

typedef PI_REAL pi_real_t;

typedef struct {
    pi_real_t kp_i;   /* current loop proportional gain [1/A] */
    pi_real_t ki_i;   /* current loop integral gain [1/(A s)] */
    pi_real_t kp_v;   /* voltage loop proportional gain [A/V] */
    pi_real_t ki_v;   /* voltage loop integral gain [A/(V s)] */
    pi_real_t ts;     /* sampling period [s] */
    pi_real_t d_min;  /* lower duty cycle limit */
    pi_real_t d_max;  /* upper duty cycle limit */
} pi_cascade_params_t;

typedef struct {
    pi_cascade_params_t p;
    pi_real_t half_ki_ts_i; /* ki_i * ts / 2, Tustin integrator coefficient */
    pi_real_t half_ki_ts_v; /* ki_v * ts / 2 */
    pi_real_t int_i;        /* current loop integrator output */
    pi_real_t int_v;        /* voltage loop integrator output */
    pi_real_t ei_prev;      /* current error of the previous step */
    pi_real_t ev_prev;      /* voltage error of the previous step */
    pi_real_t iref;         /* last current reference [A] */
    pi_real_t duty;         /* last duty cycle */
    int saturated;          /* 1 if the last duty cycle was limited */
} pi_cascade_t;

/* Copy the parameters, precompute the integrator coefficients and reset the state. */
void pi_cascade_init(pi_cascade_t *c, const pi_cascade_params_t *p);

/* Clear the integrators, the stored errors and the outputs. */
void pi_cascade_reset(pi_cascade_t *c);

/*
 * One controller step. vref and v_meas in volts, i_meas in amperes.
 * Returns the duty cycle to apply in the next switching period.
 */
pi_real_t pi_cascade_step(pi_cascade_t *c, pi_real_t vref, pi_real_t v_meas, pi_real_t i_meas);

#endif /* PI_CASCADE_H */
