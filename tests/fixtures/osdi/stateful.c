/* SPDX-License-Identifier: BSD-3-Clause
 * Independent analytical, stateful OSDI fixture. Not a compact-model
 * implementation: it deliberately exposes the ABI lifecycle and sparse
 * topology with a linear two-branch RC network.
 */
#include "abi.h"
#include <math.h>
#include <stddef.h>
#include <string.h>

#ifndef MINOR
#define MINOR 3
#endif
#define OFF(member) ((uint32_t)offsetof(Instance,member))
#define NONE UINT32_MAX

typedef struct {
    double coefficients[2];
    const char *labels[2];
    bool coefficients_given, labels_given;
} Model;

typedef struct {
    double scale;
    int32_t collapse;
    bool scale_given, collapse_given, collapsed;
    uint32_t nodes[3], state_index[2];
    double *g[7], *c[7];
    double residual[3], charge[3], bound;
    double conductance, capacitance, noise;
    unsigned scratch;
} Instance;

typedef double (*Limiter)(bool,bool*,double,double);
const uint32_t OSDI_LIM_TABLE_LEN=1;
Limit OSDI_LIM_TABLE[]={{"limvds",0,NULL}};
const uint32_t OSDI_VERSION_MAJOR=0;
const uint32_t OSDI_VERSION_MINOR=MINOR;
const uint32_t OSDI_NUM_DESCRIPTORS=1;

static void *access(void *inst, void *model, uint32_t id, uint32_t flags) {
    if (flags!=1 && flags!=5) return NULL;
    if (inst) {
        Instance *i=inst;
        if (id==0) { i->scale_given=true; return &i->scale; }
        if (id==1) { i->collapse_given=true; return &i->collapse; }
    } else {
        Model *m=model;
        if (id==2) { m->coefficients_given=true; return m->coefficients; }
        if (id==3) { m->labels_given=true; return m->labels; }
    }
    return NULL;
}
static void setup_model(void *handle,void *model,SimParams *params,InitInfo *info) {
    (void)handle; (void)params;
    Model *m=model;
    if (!m->coefficients_given) {
        m->coefficients[0]=1e-3;
        m->coefficients[1]=1e-9;
    }
    if (!m->labels_given) { m->labels[0]="normal"; m->labels[1]="normal"; }
    if (!(m->coefficients[0]>0 && m->coefficients[1]>=0)) info->flags=2;
}
static void setup_instance(void *handle,void *inst,void *model,double temp,uint32_t terminals,SimParams *params,InitInfo *info) {
    (void)handle; (void)params;
    Model *m=model;
    Instance *i=inst;
    if (!i->scale_given) i->scale=1;
    if (!i->collapse_given) i->collapse=1;
    if (terminals!=2 || i->scale<=0) {info->flags=2;return;}
    i->collapsed=i->collapse!=0;
    double multiplier=strcmp(m->labels[0],"double")==0 && strcmp(m->labels[1],"on")==0 ? 2 : 1;
    i->conductance=m->coefficients[0]*i->scale*multiplier;
    i->capacitance=m->coefficients[1]*i->scale;
    i->noise=4*1.380649e-23*temp*i->conductance;
    i->bound=2e-6;
}
static uint32_t eval(void *handle,void *inst,const void *model,const SimInfo *info) {
    (void)handle; (void)model;
    Instance *i=inst;
    double p=info->solution[i->nodes[0]], n=info->solution[i->nodes[1]], h=info->solution[i->nodes[2]];
    double a=p-h,b=h-n;
    bool limited=false;
    double prior=info->previous[i->state_index[0]];
    double accumulator=info->previous[i->state_index[1]];
    if (info->flags&ENABLE_LIMIT) {
        Limiter fn;
        memcpy(&fn,&OSDI_LIM_TABLE[0].function,sizeof fn);
        a=fn((info->flags&INIT_LIMIT)!=0,&limited,a,prior);
    }
    // Hidden scratch must not leak between independent trial evaluations.
    // The state supplied by the solver is the only persistent input.
    info->next[i->state_index[0]]=a;
    info->next[i->state_index[1]]=accumulator+a+(double)++i->scratch;
    i->residual[0]=i->conductance*a;
    i->residual[1]=-i->conductance*b;
    i->residual[2]=i->conductance*(b-a);
    i->charge[0]=i->capacitance*a;
    i->charge[1]=-i->capacitance*b;
    i->charge[2]=i->capacitance*(b-a);
    return limited ? 1u : 0u;
}
static void load_res(void *inst,void *model,double *dst) {
    (void)model; Instance *i=inst;
    for(unsigned n=0;n<3;n++) dst[i->nodes[n]]+=i->residual[n];
}
static void load_charge(void *inst,void *model,double *dst) {
    (void)model; Instance *i=inst;
    for(unsigned n=0;n<3;n++) dst[i->nodes[n]]+=i->charge[n];
}
static const int signs[]={1,-1,1,-1,-1,-1,2};
static void jac_r(void *inst,void *model) {
    (void)model; Instance *i=inst;
    for(unsigned k=0;k<7;k++) *i->g[k]+=signs[k]*i->conductance;
}
static void jac_c(void *inst,void *model,double alpha) {
    (void)model; Instance *i=inst;
    for(unsigned k=0;k<7;k++) *i->c[k]+=signs[k]*i->capacitance*alpha;
}
static void jac_tran(void *inst,void *model,double alpha) {
    (void)model; Instance *i=inst;
    for(unsigned k=0;k<7;k++) *i->g[k]+=signs[k]*(i->conductance+i->capacitance*alpha);
}
static const Pair pairs[]={{0,0},{0,2},{1,1},{1,2},{2,0},{2,1},{2,2}};
static void rhs_dc(void *inst,void *model,double *dst,double *solution) {
    (void)model; (void)solution; (void)dst; (void)inst;
    // The physical RC law is linear, including its limiting correction.
    // Native affine resistive RHS is identically zero.
}
static void rhs_tran(void *inst,void *model,double *dst,double *solution,double alpha) {
    (void)model; Instance *i=inst;
    for(unsigned k=0;k<7;k++)
        dst[i->nodes[pairs[k].first]]+=alpha*signs[k]*i->capacitance*solution[i->nodes[pairs[k].second]];
}
static void load_noise(void *inst,void *model,double freq,double *density) {
    (void)model; (void)freq; Instance *i=inst;
    density[0]=i->noise;
}
static const Node nodes[]={
    {"p","V","A",OFF(residual[0]),OFF(charge[0]),NONE,NONE,false},
    {"n","V","A",OFF(residual[1]),OFF(charge[1]),NONE,NONE,false},
    {"h","V","A",OFF(residual[2]),OFF(charge[2]),NONE,NONE,false}
};
static const Pair collapse[]={{2,1}};
static const Jacobian jacobian[]={
    {{0,0},OFF(c[0]),15},{{0,2},OFF(c[1]),15},{{1,1},OFF(c[2]),15},
    {{1,2},OFF(c[3]),15},{{2,0},OFF(c[4]),15},{{2,1},OFF(c[5]),15},{{2,2},OFF(c[6]),15}
};
static const char *const scale_names[]={"scale"};
static const char *const collapse_names[]={"collapse"};
static const char *const coefficient_names[]={"coefficients"};
static const char *const label_names[]={"labels"};
static const Parameter parameters[]={
    {scale_names,0,"instance scale","",1u<<30,0},
    {collapse_names,0,"collapse hidden node","",(1u<<30)|1u,0},
    {coefficient_names,0,"conductance and capacitance","",0,2},
    {label_names,0,"model strings","",2,2}
};
static const Noise noise[]={{"thermal",{0,2}}};
#define PREFIX { \
    .name="stateful_rc",.nodes=3,.terminals=2,.node=nodes, \
    .entries=7,.jacobian=jacobian,.collapses=1,.collapse=collapse,.collapse_offset=OFF(collapsed), \
    .noise=noise,.noises=1,.params=4,.instance_params=2,.opvars=0,.parameter=parameters, \
    .node_mapping=OFF(nodes),.jac_mapping=OFF(g),.states=2,.state_mapping=OFF(state_index), \
    .bound_step=OFF(bound),.instance_size=sizeof(Instance),.model_size=sizeof(Model), \
    .access=access,.setup_model=setup_model,.setup_instance=setup_instance,.eval=eval,.load_noise=load_noise, \
    .resistive=load_res,.reactive=load_charge,.rhs_dc=rhs_dc,.rhs_tran=rhs_tran, \
    .jac_resistive=jac_r,.jac_reactive=jac_c,.jac_tran=jac_tran }
#if MINOR==3
const Descriptor OSDI_DESCRIPTORS[]={PREFIX};
#else
typedef void (*Optional)(void);
typedef struct {
    Descriptor prefix;
    Optional given[2];
    uint32_t resistive_entries, reactive_entries;
    Optional write[2];
    uint32_t inputs;
    const Pair *input;
    Optional load_offset[2];
    const Pair *unknown_nature, *residual_nature;
    const uint32_t *noise_types;
    Optional noise_params;
    uint32_t flags;
} DescriptorV4;
static const Pair natures[]={{0,0},{0,0},{0,0}};
static const uint32_t noise_types[]={0};
const uint32_t OSDI_DESCRIPTOR_SIZE=sizeof(DescriptorV4);
const DescriptorV4 OSDI_DESCRIPTORS[]={{
    .prefix=PREFIX,.resistive_entries=7,.reactive_entries=7,
    .unknown_nature=natures,.residual_nature=natures,.noise_types=noise_types
}};
#endif
