/*
 * Cascaded PI controller for the buck converter (see pi_cascade.h).
 * Simulation and PC tests only; not run on a microcontroller or on the converter.
 */
#include "pi_cascade.h"

void pi_cascade_init(pi_cascade_t *c, const pi_cascade_params_t *p)
{
    c->p = *p;
    c->half_ki_ts_i = p->ki_i * p->ts / (pi_real_t)2;
    c->half_ki_ts_v = p->ki_v * p->ts / (pi_real_t)2;
    pi_cascade_reset(c);
}

void pi_cascade_reset(pi_cascade_t *c)
{
    c->int_i = 0;
    c->int_v = 0;
    c->ei_prev = 0;
    c->ev_prev = 0;
    c->iref = 0;
    c->duty = 0;
    c->saturated = 0;
}

pi_real_t pi_cascade_step(pi_cascade_t *c, pi_real_t vref, pi_real_t v_meas, pi_real_t i_meas)
{
    /* Voltage loop: Tustin integrator, candidate value kept until the saturation check. */
    pi_real_t ev = vref - v_meas;
    pi_real_t new_int_v = c->int_v + c->half_ki_ts_v * (ev + c->ev_prev);
    pi_real_t iref = c->p.kp_v * ev + new_int_v;

    /* Current loop. */
    pi_real_t ei = iref - i_meas;
    pi_real_t new_int_i = c->int_i + c->half_ki_ts_i * (ei + c->ei_prev);
    pi_real_t d_unsat = c->p.kp_i * ei + new_int_i;

    pi_real_t d = d_unsat;
    if (d < c->p.d_min) {
        d = c->p.d_min;
    } else if (d > c->p.d_max) {
        d = c->p.d_max;
    }

    /* Anti-windup: the integrators move only when the duty cycle is inside its limits. */
    c->saturated = (d != d_unsat);
    if (!c->saturated) {
        c->int_i = new_int_i;
        c->int_v = new_int_v;
    }
    c->ei_prev = ei;
    c->ev_prev = ev;
    c->iref = iref;
    c->duty = d;
    return d;
}
