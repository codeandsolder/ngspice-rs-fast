/* SPDX-License-Identifier: BSD-3-Clause
 * Persistent, explicitly selected native OSDI callback host. No circuit
 * parsing, numerical integration, or model compilation happens here.
 */
#define _GNU_SOURCE
#include "abi.h"
#include "limiting.h"
#include <dlfcn.h>
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>

enum { LOAD=1, MODEL=2, INSTANCE=3, BIND=4, EVALUATE=5, QUIT=6 };
enum { PROTOCOL=1, SIM_PARAM_COUNT=10 };
static FILE *output;
static const char *const sim_names[] = {
    "iniLim", "gmin", "gdev", "tnom", "simulatorVersion",
    "sourceScaleFactor", "epsmin", "reltol", "vntol", "abstol", NULL
};
static const char *const no_strings[] = {NULL};

static _Noreturn void fail(const char *message) {
    fprintf(stderr,"OSDI host: %s\n",message);
    exit(EXIT_FAILURE);
}
static void read_exact(void *dst, size_t count) {
    if (count && fread(dst,1,count,stdin)!=count) fail("truncated request");
}
static void send(const void *src, size_t count) {
    if (count && fwrite(src,1,count,output)!=count) fail("response write");
}
static uint32_t read_u32(void) {
    uint32_t value; read_exact(&value,sizeof value); return value;
}
static uint64_t read_u64(void) {
    uint64_t value; read_exact(&value,sizeof value); return value;
}
static double read_real(void) {
    double value; read_exact(&value,sizeof value);
    if (!isfinite(value)) fail("nonfinite request");
    return value;
}
static void send_u32(uint32_t value) { send(&value,sizeof value); }
static void send_real(double value) { send(&value,sizeof value); }
static void reply(void) {
    send_u32(0);
    if (fflush(output)) fail("response flush");
}
static void *allocate(size_t count, size_t width) {
    if (width && count>SIZE_MAX/width) fail("allocation overflow");
    void *result=calloc(count ? count : 1,width ? width : 1);
    if (!result) fail("allocation");
    return result;
}
static void *append_slot(void *previous, uint32_t count, size_t width) {
    if (count==UINT32_MAX || (size_t)count+1>SIZE_MAX/width) fail("object table overflow");
    void *result=realloc(previous,((size_t)count+1)*width);
    if (!result) fail("object table allocation");
    return result;
}
static void log_message(void *handle, const char *message, uint32_t level) {
    (void)handle; (void)level;
    if (message) fputs(message,stderr);
}
static void *library;
static int image_fd=-1;
static const unsigned char *descriptors;
static uint32_t descriptor_count, descriptor_stride;
static const Descriptor *descriptor(uint32_t id) {
    if (id>=descriptor_count) fail("unknown descriptor");
    return (const void *)(descriptors+(size_t)id*descriptor_stride);
}
static uint32_t export_u32(const char *name) {
    const uint32_t *value=dlsym(library,name);
    if (!value) fail(name);
    return *value;
}
static void install_limits(void) {
    typedef void (*Logger)(void *,const char *,uint32_t);
    Logger *slot=dlsym(library,"osdi_log");
    if (slot) *slot=log_message;
    const uint32_t *count=dlsym(library,"OSDI_LIM_TABLE_LEN");
    Limit *limits=dlsym(library,"OSDI_LIM_TABLE");
    if (!count) {
        if (limits) fail("missing limit table length");
        return;
    }
    if (*count && !limits) fail("missing limit table");
    for (uint32_t i=0;i<*count;i++) {
        Limit *entry=&limits[i];
        if (!entry->name) fail("unnamed limiting callback");
        if (!strcmp(entry->name,"pnjlim") && entry->arguments==2) {
            double (*fn)(bool,bool*,double,double,double,double)=pnjlim;
            _Static_assert(sizeof fn==sizeof entry->function,"function pointer width");
            memcpy(&entry->function,&fn,sizeof fn);
        } else if (!strcmp(entry->name,"limvds") && entry->arguments==0) {
            double (*fn)(bool,bool*,double,double)=limvds;
            memcpy(&entry->function,&fn,sizeof fn);
        } else if (entry->arguments==1 &&
                   (!strcmp(entry->name,"fetlim") || !strcmp(entry->name,"limitlog"))) {
            double (*fn)(bool,bool*,double,double,double)=
                !strcmp(entry->name,"fetlim") ? fetlim : limitlog;
            memcpy(&entry->function,&fn,sizeof fn);
        } else {
            fprintf(stderr,"Unsupported OSDI limiting callback %s/%u\n",entry->name,entry->arguments);
            fail("unsupported limit function");
        }
    }
}
static void load(void) {
    if (library) fail("module already loaded");
    uint32_t version=read_u32(), minor=read_u32(), count=read_u32(), stride=read_u32();
    if (version!=PROTOCOL || (minor!=3 && minor!=4)) fail("protocol/ABI mismatch");
    uint64_t remaining=read_u64();
    if (!remaining) fail("empty module");
    image_fd=memfd_create("spice-osdi",MFD_CLOEXEC|MFD_ALLOW_SEALING);
    if (image_fd<0) fail("memfd_create");
    unsigned char buffer[65536];
    while (remaining) {
        size_t length=remaining<sizeof buffer ? (size_t)remaining : sizeof buffer;
        read_exact(buffer,length);
        size_t offset=0;
        while (offset<length) {
            ssize_t n=write(image_fd,buffer+offset,length-offset);
            if (n<0 && errno==EINTR) continue;
            if (n<=0) fail("module snapshot write");
            offset+=(size_t)n;
        }
        remaining-=length;
    }
    if (fcntl(image_fd,F_ADD_SEALS,F_SEAL_WRITE|F_SEAL_GROW|F_SEAL_SHRINK|F_SEAL_SEAL)<0)
        fail("seal module snapshot");
    char path[64];
    int length=snprintf(path,sizeof path,"/proc/self/fd/%d",image_fd);
    if (length<0 || (size_t)length>=sizeof path) fail("module snapshot path");
    library=dlopen(path,RTLD_NOW|RTLD_LOCAL);
    if (!library) fail(dlerror());
    if (export_u32("OSDI_VERSION_MAJOR")!=0 || export_u32("OSDI_VERSION_MINOR")!=minor)
        fail("loaded ABI differs from admitted module");
    descriptor_count=export_u32("OSDI_NUM_DESCRIPTORS");
    descriptor_stride=minor==3 ? (uint32_t)sizeof(Descriptor) : export_u32("OSDI_DESCRIPTOR_SIZE");
    if (descriptor_count!=count || descriptor_stride!=stride || stride<sizeof(Descriptor))
        fail("loaded descriptor layout differs from admitted module");
    descriptors=dlsym(library,"OSDI_DESCRIPTORS");
    if (!descriptors) fail("missing descriptor table");
    install_limits();
    reply();
}

typedef struct Strings {
    struct Strings *next;
    char value[];
} Strings;
typedef struct {
    const Descriptor *d;
    void *data;
    Strings *strings;
} Model;
typedef struct {
    uint32_t model, width;
    void *data, *setup;
    Strings *strings;
    double *solution, *state, *g, *c, *rhs, *residual, *charge, *noise;
    uint32_t flags;
    double bound;
    bool bound_mapping, in_batch;
} Instance;
static Model *models;
static Instance *instances;
static uint32_t model_count, instance_count;
static uint32_t *batch_ids;
static Model *get_model(uint32_t id) {
    if (id>=model_count) fail("unknown model");
    return &models[id];
}
static Instance *get_instance(uint32_t id) {
    if (id>=instance_count) fail("unknown instance");
    return &instances[id];
}
static void set_string(unsigned char *dst, Strings **owned) {
    uint32_t length=read_u32();
    if ((uint64_t)length+sizeof(Strings)+1>SIZE_MAX) fail("string size overflow");
    Strings *entry=allocate(sizeof(Strings)+(size_t)length+1,1);
    read_exact(entry->value,length);
    if (memchr(entry->value,0,length)) fail("embedded NUL in string parameter");
    entry->next=*owned;
    *owned=entry;
    char *value=entry->value;
    memcpy(dst,&value,sizeof value);
}
static void set_parameters(const Descriptor *d, void *inst, void *model, Strings **strings) {
    uint32_t count=read_u32();
    for (uint32_t i=0;i<count;i++) {
        uint32_t id=read_u32(), length=read_u32();
        if (id>=d->params || (inst ? id>=d->instance_params : id<d->instance_params))
            fail("parameter scope mismatch");
        const Parameter *p=&d->parameter[id];
        uint32_t expected=p->length ? p->length : 1;
        if (length!=expected) fail("parameter shape mismatch");
        unsigned char *dst=d->access(inst,model,id,inst ? 5u : 1u);
        if (!dst) fail("parameter access rejected");
        for (uint32_t k=0;k<length;k++) {
            switch (p->flags&3u) {
                case 0: { double value=read_real(); memcpy(dst,&value,sizeof value); dst+=sizeof value; break; }
                case 1: { uint32_t value=read_u32(); memcpy(dst,&value,sizeof value); dst+=sizeof value; break; }
                case 2: set_string(dst,strings); dst+=sizeof(char *); break;
                default: fail("unknown parameter representation");
            }
        }
    }
}
static SimParams read_sim(double values[SIM_PARAM_COUNT]) {
    for (unsigned i=0;i<SIM_PARAM_COUNT;i++) values[i]=read_real();
    return (SimParams){sim_names,values,no_strings,NULL};
}
static void check_init(InitInfo info) {
    if (!info.flags && !info.count) return;
    fprintf(stderr,"OSDI setup flags=%u, errors=%u\n",info.flags,info.count);
    for (uint32_t i=0;i<info.count;i++)
        fprintf(stderr,"OSDI setup error %u parameter %u\n",info.errors[i].code,info.errors[i].parameter);
    fail("setup rejected");
}
static void create_model(void) {
    const Descriptor *d=descriptor(read_u32());
    if (!d->access || !d->setup_model || !d->setup_instance || !d->eval ||
        !d->resistive || !d->jac_resistive || !d->rhs_dc)
        fail("missing native runtime callback");
    bool charge=false;
    for (uint32_t i=0;i<d->nodes;i++) charge |= d->node[i].reactive!=UINT32_MAX;
    for (uint32_t i=0;i<d->entries;i++) charge |= d->jacobian[i].reactive!=UINT32_MAX;
    if (charge && (!d->jac_reactive || !d->rhs_tran))
        fail("missing native charge callback");
    if (d->noises && !d->load_noise) fail("missing native noise callback");
    double values[SIM_PARAM_COUNT]; SimParams sim=read_sim(values);
    Model m={.d=d,.data=allocate(d->model_size,1)};
    set_parameters(d,NULL,m.data,&m.strings);
    InitInfo info={0};
    d->setup_model(NULL,m.data,&sim,&info);
    check_init(info);
    models=append_slot(models,model_count,sizeof *models);
    models[model_count++]=m;
    reply();
}
static void create_instance(void) {
    uint32_t model=read_u32();
    Model *m=get_model(model);
    const Descriptor *d=m->d;
    uint32_t terminals=read_u32();
    if (terminals>d->terminals) fail("too many terminals");
    double temperature=read_real(), values[SIM_PARAM_COUNT];
    if (temperature<=0) fail("invalid instance temperature");
    SimParams sim=read_sim(values);
    Instance inst={.model=model,.data=allocate(d->instance_size,1)};
    set_parameters(d,inst.data,NULL,&inst.strings);
    InitInfo info={0};
    d->setup_instance(NULL,inst.data,m->data,temperature,terminals,&sim,&info);
    check_init(info);
    instances=append_slot(instances,instance_count,sizeof *instances);
    batch_ids=append_slot(batch_ids,instance_count,sizeof *batch_ids);
    instances[instance_count++]=inst;
    send_u32(0);
    for (uint32_t i=0;i<d->collapses;i++) {
        bool active;
        memcpy(&active,(unsigned char*)inst.data+d->collapse_offset+i,sizeof active);
        send_u32(active ? 1u : 0u);
    }
    if (fflush(output)) fail("response flush");
}
static void bind_instance(void) {
    Instance *inst=get_instance(read_u32());
    const Descriptor *d=get_model(inst->model)->d;
    if (inst->bound_mapping) fail("instance already bound");
    uint32_t width=read_u32();
    if (!width || (uint64_t)width>(uint64_t)d->nodes+1) fail("invalid compact coordinate count");
    inst->width=width;
    inst->solution=allocate(width,sizeof(double));
    inst->state=allocate(d->states,sizeof(double));
    inst->g=allocate(d->entries,sizeof(double));
    inst->c=allocate(d->entries,sizeof(double));
    inst->rhs=allocate(width,sizeof(double));
    inst->residual=allocate(width,sizeof(double));
    inst->charge=allocate(d->nodes,sizeof(double));
    inst->noise=allocate(d->noises,sizeof(double));
    unsigned char *base=inst->data;
    for (uint32_t i=0;i<d->nodes;i++) {
        uint32_t index=read_u32();
        if (index>=width) fail("invalid compact coordinate");
        memcpy(base+d->node_mapping+(size_t)i*sizeof index,&index,sizeof index);
    }
    for (uint32_t i=0;i<d->states;i++)
        memcpy(base+d->state_mapping+(size_t)i*sizeof i,&i,sizeof i);
    for (uint32_t i=0;i<d->entries;i++) {
        double *g=&inst->g[i], *c=&inst->c[i];
        memcpy(base+d->jac_mapping+(size_t)i*sizeof g,&g,sizeof g);
        if (d->jacobian[i].reactive!=UINT32_MAX)
            memcpy(base+d->jacobian[i].reactive,&c,sizeof c);
    }
    inst->setup=allocate(d->instance_size,1);
    memcpy(inst->setup,inst->data,d->instance_size);
    inst->bound_mapping=true;
    reply();
}
static void evaluate(Instance *inst) {
    Model *m=get_model(inst->model);
    const Descriptor *d=m->d;
    uint32_t flags=read_u32();
    double time=read_real(), alpha=read_real(), frequency=read_real();
    if (alpha<0 || frequency<0) fail("invalid analysis context");
    double values[SIM_PARAM_COUNT]; SimParams sim=read_sim(values);
    for (uint32_t i=0;i<inst->width;i++) inst->solution[i]=read_real();
    if (inst->solution[0]!=0) fail("nonzero ground coordinate");
    for (uint32_t i=0;i<d->states;i++) inst->state[i]=read_real();
    // Discard all previous callback scratch, but keep the caller's Newton
    // state, the setup values and prebound, stable Jacobian pointers.
    memcpy(inst->data,inst->setup,d->instance_size);
    memset(inst->g,0,(size_t)d->entries*sizeof(double));
    memset(inst->c,0,(size_t)d->entries*sizeof(double));
    memset(inst->rhs,0,(size_t)inst->width*sizeof(double));
    memset(inst->residual,0,(size_t)inst->width*sizeof(double));
    memset(inst->charge,0,(size_t)d->nodes*sizeof(double));
    memset(inst->noise,0,(size_t)d->noises*sizeof(double));
    SimInfo info={sim,time,inst->solution,inst->state,inst->state,flags};
    inst->flags=d->eval(NULL,inst->data,m->data,&info);
    if (inst->flags&~1u) fail("evaluation returned stop/fatal/unknown flag");
    d->resistive(inst->data,m->data,inst->residual);
    d->jac_resistive(inst->data,m->data);
    if (d->jac_reactive) d->jac_reactive(inst->data,m->data,1);
    if ((flags&ANALYSIS_TRAN) && alpha>0 && d->rhs_tran)
        d->rhs_tran(inst->data,m->data,inst->rhs,inst->solution,alpha);
    else d->rhs_dc(inst->data,m->data,inst->rhs,inst->solution);
    const unsigned char *base=inst->data;
    for (uint32_t i=0;i<d->nodes;i++) {
        uint32_t offset=d->node[i].reactive;
        if (offset!=UINT32_MAX) memcpy(&inst->charge[i],base+offset,sizeof(double));
    }
    if ((flags&ANALYSIS_NOISE) && d->noises)
        d->load_noise(inst->data,m->data,frequency,inst->noise);
    inst->bound=INFINITY;
    if (d->bound_step!=UINT32_MAX)
        memcpy(&inst->bound,base+d->bound_step,sizeof(double));
}
static void evaluate_batch(void) {
    uint32_t count=read_u32();
    if (!count || count>instance_count) fail("invalid batch count");
    for (uint32_t i=0;i<count;i++) {
        uint32_t id=read_u32();
        Instance *inst=get_instance(id);
        if (!inst->bound_mapping || inst->in_batch) fail("unbound or duplicate batch instance");
        inst->in_batch=true;
        batch_ids[i]=id;
        evaluate(inst);
    }
    // Read every input before writing any result, so large batches cannot
    // deadlock on two full pipes.
    send_u32(0);
    for (uint32_t i=0;i<count;i++) {
        Instance *inst=get_instance(batch_ids[i]);
        const Descriptor *d=get_model(inst->model)->d;
        inst->in_batch=false;
        send_u32(inst->flags);
        send_real(inst->bound);
        send(inst->g,(size_t)d->entries*sizeof(double));
        send(inst->c,(size_t)d->entries*sizeof(double));
        send(inst->rhs,(size_t)inst->width*sizeof(double));
        send(inst->residual,(size_t)inst->width*sizeof(double));
        send(inst->charge,(size_t)d->nodes*sizeof(double));
        send(inst->state,(size_t)d->states*sizeof(double));
        send(inst->noise,(size_t)d->noises*sizeof(double));
    }
    if (fflush(output)) fail("response flush");
}
int main(void) {
    // Native model log output must not corrupt the wire protocol.
    int fd=dup(STDOUT_FILENO);
    if (fd<0 || dup2(STDERR_FILENO,STDOUT_FILENO)<0) fail("protocol descriptor");
    output=fdopen(fd,"wb");
    if (!output) fail("protocol stream");
    for (;;) {
        uint32_t operation;
        if (fread(&operation,sizeof operation,1,stdin)!=1) {
            if (feof(stdin)) return 0;
            fail("request read");
        }
        if (operation==QUIT) return 0;
        if (!library && operation!=LOAD) fail("load required");
        switch(operation) {
            case LOAD: load(); break;
            case MODEL: create_model(); break;
            case INSTANCE: create_instance(); break;
            case BIND: bind_instance(); break;
            case EVALUATE: evaluate_batch(); break;
            default: fail("unknown operation");
        }
    }
}
