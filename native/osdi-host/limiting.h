/* SPDX-License-Identifier: BSD-3-Clause
 * Native wrappers of the solver's junction/FET limiting laws.
 */
#ifndef SPICE_OSDI_LIMITING_H
#define SPICE_OSDI_LIMITING_H
#include <math.h>
#include <stdbool.h>

static double pnjlim(bool init, bool *check, double v, double old, double vt, double crit) {
    if (init) { *check = true; return crit; }
    if (v > crit && fabs(v-old) > 2*vt) {
        *check = true;
        if (old <= 0) return vt*log(v/vt);
        double arg = (v-old)/vt;
        return arg > 0 ? fma(vt,2+log(arg-2),old) : fma(-vt,2+log(2-arg),old);
    }
    if (v < 0) {
        double floor = old > 0 ? -old-1 : fma(2,old,-1);
        if (v < floor) { *check = true; return floor; }
    }
    *check = false;
    return v;
}

static double gate_limit(double v, double old, double threshold) {
    double high = fma(2,fabs(old-threshold),2);
    double low = fabs(old-threshold)+1;
    double on = threshold+3.5;
    double delta = v-old;
    if (old >= threshold) {
        if (old >= on) {
            if (delta <= 0) {
                if (v >= on) return -delta > low ? old-low : v;
                return fmax(v,threshold+2);
            }
            return delta >= high ? old+high : v;
        }
        return delta <= 0 ? fmax(v,threshold-0.5) : fmin(v,threshold+4);
    }
    if (delta <= 0) return -delta > high ? old-high : v;
    return v <= threshold+0.5 ? (delta > low ? old+low : v) : threshold+0.5;
}

static double fetlim(bool init, bool *check, double v, double old, double threshold) {
    if (init) { *check = true; return threshold+0.1; }
    double result=gate_limit(v,old,threshold);
    if (result != v) *check = true;
    return result;
}

static double limvds(bool init, bool *check, double v, double old) {
    if (init) { *check = true; return 0.1; }
    double result = v;
    if (old >= 3.5) {
        if (v > old) result=fmin(v,fma(3,old,2));
        else if (v < 3.5) result=fmax(v,2);
    } else result = v > old ? fmin(v,4) : fmax(v,-0.5);
    if (result != v) *check = true;
    return result;
}

static double limitlog(bool init, bool *check, double v, double old, double tolerance) {
    if (init) { *check = true; return 0; }
    *check = false;
    if (isnan(v) || isnan(old)) { *check = true; return 0; }
    if (v > old+tolerance) {
        *check = true;
        return old+tolerance+log10((v-old)/tolerance);
    }
    if (v < old-tolerance) {
        *check = true;
        return old-tolerance-log10((old-v)/tolerance);
    }
    return v;
}
#endif
