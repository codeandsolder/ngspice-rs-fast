/* SPDX-License-Identifier: BSD-3-Clause
 * Minimal declarations of the public OSDI 0.3 descriptor prefix, also used
 * by 0.4. The 0.4 descriptor stride is supplied by its exported size.
 * See the OpenVAF OSDI specification and ngspice src/osdi/osdi.h for ABI
 * field order. This header declares only the binary interface.
 */
#ifndef SPICE_OSDI_ABI_H
#define SPICE_OSDI_ABI_H
#include <stdbool.h>
#include <stdint.h>

typedef struct { uint32_t first, second; } Pair;
typedef struct { Pair pair; uint32_t reactive, flags; } Jacobian;
typedef struct {
    const char *name, *units, *residual_units;
    uint32_t resistive, reactive, resistive_limit, reactive_limit;
    bool flow;
} Node;
typedef struct {
    const char *const *names;
    uint32_t aliases;
    const char *description, *units;
    uint32_t flags, length;
} Parameter;
typedef struct { const char *name; Pair pair; } Noise;
typedef struct { const char *name; uint32_t arguments; void *function; } Limit;
typedef struct {
    const char *const *names;
    double *values;
    const char *const *string_names;
    const char *const *string_values;
} SimParams;
typedef struct {
    SimParams params;
    double time;
    double *solution, *previous, *next;
    uint32_t flags;
} SimInfo;
typedef struct { uint32_t code, parameter; } InitError;
typedef struct { uint32_t flags, count; InitError *errors; } InitInfo;
typedef struct {
    const char *name;
    uint32_t nodes, terminals;
    const Node *node;
    uint32_t entries;
    const Jacobian *jacobian;
    uint32_t collapses;
    const Pair *collapse;
    uint32_t collapse_offset;
    const Noise *noise;
    uint32_t noises, params, instance_params, opvars;
    const Parameter *parameter;
    uint32_t node_mapping, jac_mapping, states, state_mapping, bound_step;
    uint32_t instance_size, model_size;
    void *(*access)(void *, void *, uint32_t, uint32_t);
    void (*setup_model)(void *, void *, SimParams *, InitInfo *);
    void (*setup_instance)(void *, void *, void *, double, uint32_t, SimParams *, InitInfo *);
    uint32_t (*eval)(void *, void *, const void *, const SimInfo *);
    void (*load_noise)(void *, void *, double, double *);
    void (*resistive)(void *, void *, double *);
    void (*reactive)(void *, void *, double *);
    void (*limit_resistive)(void *, void *, double *);
    void (*limit_reactive)(void *, void *, double *);
    void (*rhs_dc)(void *, void *, double *, double *);
    void (*rhs_tran)(void *, void *, double *, double *, double);
    void (*jac_resistive)(void *, void *);
    void (*jac_reactive)(void *, void *, double);
    void (*jac_tran)(void *, void *, double);
} Descriptor;

enum {
    CALC_RESISTIVE = 1, CALC_REACTIVE = 2,
    CALC_G = 4, CALC_C = 8, CALC_NOISE = 16, CALC_OP = 32,
    CALC_LIMIT_R = 64, CALC_LIMIT_Q = 128,
    ENABLE_LIMIT = 256, INIT_LIMIT = 512,
    ANALYSIS_NOISE = 1024, ANALYSIS_DC = 2048, ANALYSIS_AC = 4096,
    ANALYSIS_TRAN = 8192, ANALYSIS_IC = 16384, ANALYSIS_STATIC = 32768
};
#endif
