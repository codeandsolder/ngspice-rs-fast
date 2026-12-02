//! HFET1, the `Z` designator at level 5 (`hfet1/`, the `hfeta` channel).
//!
//! C references, read as behaviour only: `hfet1/hfetsetup.c` (defaults and the
//! conditional internal nodes), `hfet1/hfettemp.c` (`HFETAtemp`: every
//! per-instance derived quantity), `hfet1/hfetload.c` (`HFETAload`, the `leak`
//! junction and the `hfeta` channel), `hfet1/hfetacl.c`, `hfet1/hfetpzl.c`,
//! `hfet1/hfettrunc.c`, `hfet1/hfetgetic.c`, `hfet1/hfetask.c`,
//! `hfet1/hfetparam.c` and `hfet1/hfetmpar.c`.
//!
//! # Differences from MESA, which this file must not import
//!
//! - HFET1 is **two-polarity** (`nhfet`/`phfet`): every node difference is
//!   multiplied by the type (`+1`/`-1`) before the device equations and the
//!   loaded residual is multiplied back. MESA forces NMF instead.
//! - There is **one instance temperature**, `temp`, not `td`/`ts`, and the
//!   model's `threshold` is stored normalized (`threshold *= type` in C's
//!   temperature routine).
//! - The resistances have **no temperature coefficients**: `hfettemp.c` turns
//!   the model's `rd`/`rs`/`rg`/`ri`/`rf` straight into conductances.
//! - The gate junctions are `leak()` (two-exponential, optionally with a
//!   series resistance and the `diode()` approximation) or, with
//!   `gatemod != 0`, thermionic currents with the `gmg`/`gmd` cross terms.
//! - The charges are `qgs`/`qgd` **and** a fixed-`cds` drain-source charge
//!   whose integration folds into `gds`/`cd`.
//!
//! # C quirks reproduced deliberately
//!
//! - `hfeta`'s argument is `vds > 0 ? vgs : vgd` *after* `vds` has been made
//!   positive, so it is `vgs` in inverse mode too (a slip against MESA's
//!   `inverse ? vgd : vgs`). The goldens below pin which one C does.
//! - `gmg`/`gmd` are only written when `gatemod != 0`; C's `else` branch nulls
//!   local pointers, leaving the caller's zeros.
//! - `HFETAtemp` multiplies the model's threshold by the type every time it
//!   runs; the port applies the factor in its derivation instead, which is the
//!   same value for one analysis.
//! - The `type` string setter (`type=NHFET`) is not representable in the
//!   port's scalar schema: use the `nhfet`/`phfet` flag or the card base, which
//!   C resolves the same way.

mod leak;
mod taylor;

use super::channel::{ChannelModel, ChannelTemperature};
use super::lifecycle::{
    ChargeInput, Linearization, PrimePrimeLoad, Start, accepted, charge_step, prime_prime,
};
use super::{CELSIUS_TO_KELVIN, HfetInstance as Instance};
use super::{NodeSetup, TemperatureCache, ask_hfet, set_hfet};
use crate::devices::initial::InstanceInitial;
use crate::devices::jfet::{self, BOLTZMANN, CHARGE, p};
use crate::devices::limiting;
use crate::devices::mos::arithmetic::Value;
use crate::devices::schema::{
    ScalarDomain as D, ScalarParameter as P, ScalarSchema, ScalarUnit as U,
};
use crate::devices::sensitivity::{
    ParameterScope, RecordPair, ResetAcDevice, SensitivityFamily, SensitivityKernel,
    SensitivityParameter, SensitivityRecord, StampPart, node_stamps, reconstructed_loads,
    stamp_reset,
};
use crate::devices::{
    Device, DeviceState, LinearContext, ModelContext, ResolvedModel, StampContext,
};
use crate::maths::Vector;
use crate::netlist::ast::DeviceInstance;
use crate::primitives::{NodeAppend, NodeId, Real, SpiceError, SpiceResult};
use std::cmp::Ordering;

/// `hfetsetup.c`'s `EPSI` default, C's spelling of the `GaAs` permittivity.
const EPSILON_GAAS: Real = 12.244 * 8.854_18e-12;
/// C `CONSTKoverQ`.
const K_OVER_Q: Real = BOLTZMANN / CHARGE;

/// The state slots of `HFETAload`'s `CKTstate0`, in the port's own order. Each
/// charge is followed by its derivative, as `CKTterr`/`NIintegrate` require.
mod slot {
    pub(super) const VGS: usize = 0;
    pub(super) const VGSPP: usize = 1;
    pub(super) const VGD: usize = 2;
    pub(super) const VGDPP: usize = 3;
    pub(super) const CG: usize = 4;
    pub(super) const CD: usize = 5;
    pub(super) const CGD: usize = 6;
    pub(super) const CGS: usize = 7;
    pub(super) const GM: usize = 8;
    pub(super) const GDS: usize = 9;
    pub(super) const GGS: usize = 10;
    pub(super) const GGD: usize = 11;
    pub(super) const GGSPP: usize = 12;
    pub(super) const GGDPP: usize = 13;
    pub(super) const GMG: usize = 14;
    pub(super) const GMD: usize = 15;
    pub(super) const QGS: usize = 16;
    pub(super) const CQGS: usize = 17;
    pub(super) const QGD: usize = 18;
    pub(super) const CQGD: usize = 19;
    /// `CDS * vds`: a linear drain-source charge, integrated like the gates.
    pub(super) const QDS: usize = 20;
    pub(super) const CQDS: usize = 21;
    pub(super) const DRIVE: [usize; 2] = [22, 24];
    pub(super) const COUNT: usize = 26;
}

/// `HFETAmPTable` with `hfetsetup.c`'s defaults. The type-dependent defaults
/// (`vt0`, `eta`, `mu`, `vs`) are absent here and resolved by
/// [`Model::resolve`]; `vto` is the `vt0` alias, and `vt1`/`vt2` have their own
/// defaults in `HFETAtemp`.
const MODEL: &[P] = &[
    p("vt0", U::Volt, D::Finite, None),
    p("vto", U::Volt, D::Finite, None),
    p("lambda", U::InverseVolt, D::NonNegative, Some(0.15)),
    p("rd", U::Ohm, D::NonNegative, Some(0.)),
    p("rs", U::Ohm, D::NonNegative, Some(0.)),
    p("rg", U::Ohm, D::NonNegative, Some(0.)),
    p("rdi", U::Ohm, D::NonNegative, Some(0.)),
    p("rsi", U::Ohm, D::NonNegative, Some(0.)),
    p("rgs", U::Ohm, D::Positive, Some(90.)),
    p("rgd", U::Ohm, D::Positive, Some(90.)),
    p("ri", U::Ohm, D::NonNegative, Some(0.)),
    p("rf", U::Ohm, D::NonNegative, Some(0.)),
    p("eta", U::Dimensionless, D::Finite, None),
    p("m", U::Dimensionless, D::Finite, Some(3.0)),
    p("mc", U::Dimensionless, D::Finite, Some(3.0)),
    p("gamma", U::Dimensionless, D::Finite, Some(3.0)),
    p("sigma0", U::Dimensionless, D::Finite, Some(0.057)),
    p("vsigmat", U::Volt, D::Finite, Some(0.3)),
    p("vsigma", U::Volt, D::Positive, Some(0.1)),
    p("mu", U::SquareCentimetrePerVoltSecond, D::NonNegative, None),
    p("di", U::Metre, D::Positive, Some(0.04e-6)),
    p("delta", U::Dimensionless, D::Finite, Some(3.0)),
    p("vs", U::MetrePerSecond, D::Positive, None),
    p("nmax", U::PerCubicCentimetre, D::NonNegative, Some(2e16)),
    p("deltad", U::Metre, D::NonNegative, Some(4.5e-9)),
    p("js1d", U::Ampere, D::NonNegative, Some(1.0)),
    p("js2d", U::Ampere, D::NonNegative, Some(1.15e6)),
    p("js1s", U::Ampere, D::NonNegative, Some(1.0)),
    p("js2s", U::Ampere, D::NonNegative, Some(1.15e6)),
    p("m1d", U::Dimensionless, D::Finite, Some(1.32)),
    p("m2d", U::Dimensionless, D::Finite, Some(6.9)),
    p("m1s", U::Dimensionless, D::Finite, Some(1.32)),
    p("m2s", U::Dimensionless, D::Finite, Some(6.9)),
    p("epsi", U::FaradPerMetre, D::Positive, Some(EPSILON_GAAS)),
    p("p", U::Dimensionless, D::Finite, Some(1.)),
    p("cm3", U::Dimensionless, D::Finite, Some(0.17)),
    p("a1", U::Dimensionless, D::Finite, Some(0.)),
    p("a2", U::Dimensionless, D::Finite, Some(0.)),
    p("mv1", U::Dimensionless, D::NonNegative, Some(3.)),
    p("kappa", U::Dimensionless, D::Finite, Some(0.)),
    p("delf", U::Dimensionless, D::NonNegative, Some(0.)),
    p("fgds", U::Dimensionless, D::NonNegative, Some(0.)),
    p("tf", U::Kelvin, D::NonZero, None),
    p("cds", U::Farad, D::NonNegative, Some(0.)),
    // `hfetmpar.c` stores PHIB as `value * CHARGE` (electron-volts in, joules
    // out), so the schema default is the eV figure.
    p("phib", U::Volt, D::Finite, Some(0.5)),
    p("talpha", U::Dimensionless, D::Finite, Some(1200.)),
    p("mt1", U::Dimensionless, D::NonZero, Some(3.5)),
    p("mt2", U::Dimensionless, D::NonZero, Some(9.9)),
    p("ck1", U::Dimensionless, D::Finite, Some(1.)),
    p("ck2", U::Volt, D::Finite, Some(0.)),
    p("cm1", U::Dimensionless, D::Finite, Some(3.)),
    p("cm2", U::Volt, D::Finite, Some(0.)),
    p("astar", U::Dimensionless, D::NonNegative, Some(4.0e4)),
    p("eta1", U::Dimensionless, D::Finite, Some(2.)),
    p("d1", U::Metre, D::Positive, Some(0.03e-6)),
    p("vt1", U::Volt, D::Finite, None),
    p("eta2", U::Dimensionless, D::Finite, Some(2.)),
    p("d2", U::Metre, D::Positive, Some(0.2e-6)),
    p("vt2", U::Volt, D::Finite, None),
    p("ggr", U::SiemensPerMetre, D::NonNegative, Some(40.)),
    p("del", U::Dimensionless, D::NonNegative, Some(0.04)),
    p("gatemod", U::Dimensionless, D::Finite, Some(0.)),
    p("klambda", U::Dimensionless, D::Finite, Some(0.)),
    p("kmu", U::Dimensionless, D::Finite, Some(0.)),
    p("kvto", U::Dimensionless, D::Finite, Some(0.)),
    p("level", U::Dimensionless, D::Finite, Some(5.)),
];

/// The validated model card.
#[derive(Debug, Clone, Copy)]
pub(super) struct Model {
    channel: ChannelModel,
    /// `+1` for N, `-1` for P (`nhfet`/`phfet`, which C also applies to
    /// `HFETAthreshold` in its temperature routine).
    pol: Real,
    threshold: Real,
    lambda: Real,
    rd: Real,
    rs: Real,
    rg: Real,
    rgs: Real,
    rgd: Real,
    ri: Real,
    rf: Real,
    mu: Real,
    di: Real,
    delta: Real,
    nmax: Real,
    deltad: Real,
    js1d: Real,
    js2d: Real,
    js1s: Real,
    js2s: Real,
    m1d: Real,
    m2d: Real,
    m1s: Real,
    m2s: Real,
    cm3: Real,
    a1: Real,
    a2: Real,
    mv1: Real,
    kappa: Real,
    delf: Real,
    fgds: Real,
    /// `hfettemp.c`'s `Given` flags `hfeta` reads: the two-exponential branch
    /// needs both `eta2` and `d2`, and `n02` needs `eta2` alone.
    eta2_given: bool,
    d2_given: bool,
    /// `hfetsetup.c` defaults `tf` to `CKTtemp` (kelvin).
    tf: Option<Real>,
    cds: Real,
    phib: Real,
    talpha: Real,
    mt1: Real,
    mt2: Real,
    ck1: Real,
    ck2: Real,
    cm1: Real,
    cm2: Real,
    astar: Real,
    vt1: Option<Real>,
    d2: Real,
    vt2: Option<Real>,
    ggr: Real,
    del: Real,
    gatemod: Real,
    klambda: Real,
    kmu: Real,
    kvto: Real,
}

impl Model {
    /// `HFETAsetup`'s defaults, `hfetmpar.c`'s setters and `inpdomod.c`'s level
    /// check. A `phfet` base (or the `phfet` flag) makes the model p-type.
    pub(super) fn resolve<'a>(
        resolved: &'a ResolvedModel<'_>,
    ) -> SpiceResult<(Self, Vec<&'a crate::netlist::ast::ParameterAssignment>)> {
        let (pol, scalars) = jfet::typed_scalars(
            resolved,
            resolved.family() == crate::devices::ModelFamily::Pmf,
            ["nhfet", "phfet"],
        );
        // `inpgmod.c::create_model`: a setter outside the model table that is
        // a settable instance parameter becomes a model-level instance
        // default, applied before the instance card's own setters.
        let (scalars, defaults) = crate::devices::schema::split_model_setters(
            scalars,
            &MODEL_SCHEMA,
            &super::HFET_INSTANCE_SCHEMA,
        );
        let values = MODEL_SCHEMA.validate(scalars, &resolved.card().location)?;
        let r = |name: &str| jfet::required(&values, name);
        let alias = |names: &[&str]| jfet::last_setter(&values, names);
        // `hfetsetup.c` gives the threshold, `eta`, `mu` and `vs` per type.
        let typed = |explicit: Option<Real>, n: Real, p: Real| {
            explicit.unwrap_or(if pol > 0. { n } else { p })
        };
        let model = Self {
            channel: ChannelModel {
                eta: typed(values.get("eta").map(|v| v.value), 1.28, 1.4),
                vs: typed(values.get("vs").map(|v| v.value), 1.5e5, 0.8e5),
                rsi: r("rsi")?,
                rdi: r("rdi")?,
                vsigmat: r("vsigmat")?,
                vsigma: r("vsigma")?,
                sigma0: r("sigma0")?,
                eta2: r("eta2")?,
                gamma: r("gamma")?,
                m: r("m")?,
                eta1: r("eta1")?,
                d1: r("d1")?,
                epsi: r("epsi")?,
                mc: r("mc")?,
                pm: r("p")?,
            },
            pol,
            // `hfettemp.c` stores `HFETAthreshold` already multiplied by the
            // type (`threshold *= type` on every call), so the first
            // temperature update leaves this product behind. Keeping the
            // product here - instead of in `derived` - is what lets the
            // sensitivity walk reproduce the repeated multiplication.
            threshold: typed(alias(&["vt0", "vto"]), 0.15, -0.15) * pol,
            lambda: r("lambda")?,
            rd: r("rd")?,
            rs: r("rs")?,
            rg: r("rg")?,
            rgs: r("rgs")?,
            rgd: r("rgd")?,
            ri: r("ri")?,
            rf: r("rf")?,
            mu: typed(values.get("mu").map(|v| v.value), 0.4, 0.03),
            di: r("di")?,
            delta: r("delta")?,
            nmax: r("nmax")?,
            deltad: r("deltad")?,
            js1d: r("js1d")?,
            js2d: r("js2d")?,
            js1s: r("js1s")?,
            js2s: r("js2s")?,
            m1d: r("m1d")?,
            m2d: r("m2d")?,
            m1s: r("m1s")?,
            m2s: r("m2s")?,
            cm3: r("cm3")?,
            a1: r("a1")?,
            a2: r("a2")?,
            mv1: r("mv1")?,
            kappa: r("kappa")?,
            delf: r("delf")?,
            fgds: r("fgds")?,
            tf: values.get("tf").map(|v| v.value),
            cds: r("cds")?,
            phib: CHARGE * r("phib")?,
            talpha: r("talpha")?,
            mt1: r("mt1")?,
            mt2: r("mt2")?,
            ck1: r("ck1")?,
            ck2: r("ck2")?,
            cm1: r("cm1")?,
            cm2: r("cm2")?,
            astar: r("astar")?,
            vt1: values.get("vt1").map(|v| v.value),
            d2: r("d2")?,
            vt2: values.get("vt2").map(|v| v.value),
            // C's `*Given` flags: a schema default is not a given setter.
            eta2_given: values.get("eta2").is_some_and(|v| v.location.is_some()),
            d2_given: values.get("d2").is_some_and(|v| v.location.is_some()),
            ggr: r("ggr")?,
            del: r("del")?,
            gatemod: r("gatemod")?,
            klambda: r("klambda")?,
            kmu: r("kmu")?,
            kvto: r("kvto")?,
        };
        if model.channel.vsigma == 0. || model.di == 0. {
            return Err(SpiceError::circuit(format!(
                "{}: HFET1 model '{}' needs VSIGMA and DI nonzero (hfeta divides by them)",
                resolved.card().location,
                resolved.card().name
            )));
        }
        Ok((model, defaults))
    }
}

/// `hfettemp.c`'s per-instance quantities.
#[derive(Debug, Clone, Copy)]
struct Derived {
    channel: ChannelTemperature,
    temp: Real,
    is1d: Real,
    is2d: Real,
    is1s: Real,
    is2s: Real,
    iso: Real,
    ggrwl: Real,
    fgds: Real,
    delf: Real,
    gdpr: Real,
    gspr: Real,
    ggate: Real,
    tgf: Real,
    tgi: Real,
}

/// One `hfeta` evaluation: the channel, the two gate currents and the
/// `gatemod != 0` cross terms.
#[derive(Debug, Clone, Copy)]
struct Channel<T = Real> {
    cdrain: T,
    gm: Real,
    gds: Real,
    capgs: T,
    capgd: T,
    /// `cgd`/`cgs`/`ggs` are the caller's junction currents, which `hfeta`
    /// replaces when `gatemod != 0`.
    cgd: T,
    cgs: T,
    ggs: Real,
    gmg: Real,
    gmd: Real,
}

/// Gate correction values and the reference scalar Newton derivatives.
struct GateTerms<T> {
    cgd: T,
    cgs: T,
    ggs: Real,
    gmg: Real,
    gmd: Real,
}

/// `hfetsetup.c`'s internal nodes and the intrinsic terminals they lead to.
#[derive(Debug, Clone, Copy)]
struct Nodes {
    d: NodeId,
    g: NodeId,
    s: NodeId,
    sp: NodeId,
    dp: NodeId,
    gp: NodeId,
    spp: NodeId,
    dpp: NodeId,
}

impl Nodes {
    /// Conductances of physically distinct edges in the prepared topology.
    fn series(self, derived: &Derived) -> [Real; 5] {
        let edge = |a, b, g| if a == b { 0. } else { g };
        [
            edge(self.d, self.dp, derived.gdpr),
            edge(self.s, self.sp, derived.gspr),
            edge(self.g, self.gp, derived.ggate),
            edge(self.sp, self.spp, derived.tgi),
            edge(self.dp, self.dpp, derived.tgf),
        ]
    }
}

/// HFET1, `Z` level 5.
#[derive(Debug, Clone)]
pub(in crate::devices) struct Hfet1 {
    name: String,
    model_name: String,
    terminals: Vec<NodeId>,
    nodes: Nodes,
    model: Model,
    instance: Instance,
    initial: InstanceInitial,
    temperature_cache: TemperatureCache<Derived, 1>,
}

impl Hfet1 {
    pub(crate) fn instantiate(
        i: &DeviceInstance,
        nodes: &mut NodeAppend<'_>,
        resolved: &ResolvedModel<'_>,
        context: &ModelContext,
    ) -> SpiceResult<Box<dyn Device>> {
        if resolved.levels().backend != crate::devices::ModelBackend::Hfet1 {
            return Err(SpiceError::circuit(format!(
                "{}: HFET1 needs level 5",
                i.name
            )));
        }
        if i.nodes.len() != 3 {
            return Err(SpiceError::circuit(format!(
                "{}: HFET1 needs three terminals",
                i.name
            )));
        }
        let (model, model_defaults) = Model::resolve(resolved)?;
        let (initial, setters) = Instance::resolve(i)?;
        let instance = Instance::validate(&model_defaults, &setters, &i.location)?;
        nodes.transaction(|nodes| {
            let (mut topology, [d, g, s]) = NodeSetup::new(nodes, i, "HFET1")?;
            // C creates source and drain primes in this order.
            // Gate and prime-prime nodes follow, aliasing the corresponding prime
            // when RG, RI or RF is zero. RDI/RSI do not create nodes.
            let sp = topology.prime(model.rs, "source", s)?;
            let dp = topology.prime(model.rd, "drain", d)?;
            let gp = topology.prime(model.rg, "gate", g)?;
            let spp = topology.prime(model.ri, "gs", sp)?;
            let dpp = topology.prime(model.rf, "gd", dp)?;
            let nodes_of = Nodes {
                d,
                g,
                s,
                sp,
                dp,
                gp,
                spp,
                dpp,
            };
            let terminals = topology.finish();
            let device = Self {
                name: i.name.clone(),
                model_name: resolved.card().name.clone(),
                terminals,
                nodes: nodes_of,
                model,
                instance,
                initial,
                temperature_cache: TemperatureCache::new(),
            };
            device.derived(context.temperature)?;
            Ok(Box::new(device) as Box<dyn Device>)
        })
    }

    /// `hfettemp.c`. `temperature` is Celsius (`CKTtemp`), while `TEMP` is
    /// kelvin.
    fn derived(&self, temperature: Real) -> SpiceResult<Derived> {
        self.temperature_cache
            .get_or_compute([temperature], || self.compute_derived(temperature))
    }

    fn compute_derived(&self, temperature: Real) -> SpiceResult<Derived> {
        let model = &self.model;
        let instance = &self.instance;
        let temp = self.instance.temperature(temperature);
        let nominal = temperature + CELSIUS_TO_KELVIN;
        let delta = temp - nominal;
        // `hfettemp.c` multiplied the stored threshold by the type before
        // this load; [`Model::resolve`] keeps that product.
        let vto = model.threshold;
        let vt = K_OVER_Q * temp;
        let tlambda = model.klambda.mul_add(delta, model.lambda);
        let tmu = model.kmu.mul_add(-delta, model.mu);
        let tvto = model.kvto.mul_add(-delta, vto);
        let n0 =
            model.channel.epsi * model.channel.eta * vt / 2. / CHARGE / (model.di + model.deltad);
        let n01 = model.channel.epsi * model.channel.eta1 * vt / 2. / CHARGE / model.channel.d1;
        let n02 = if model.eta2_given {
            model.channel.epsi * model.channel.eta2 * vt / 2. / CHARGE / model.d2
        } else {
            0.
        };
        let _ = n01;
        let gchi0 = CHARGE * instance.w * tmu / instance.l;
        let cf = 0.5 * model.channel.epsi * instance.w;
        let imax = CHARGE * model.nmax * model.channel.vs * instance.w;
        let area = instance.w * instance.l;
        let exp_tf = (temp / model.tf.unwrap_or(temperature + CELSIUS_TO_KELVIN)).exp();
        let derived = Derived {
            channel: ChannelTemperature {
                vt,
                tmu,
                tvto,
                delta_sqr: model.delta * model.delta,
                n0,
                two_exponentials: model.eta2_given && model.d2_given,
                n02,
                vt2: model.vt2.unwrap_or(vto),
                gchi0,
                imax,
                tlambda,
                vt1: model
                    .vt1
                    .unwrap_or(vto + CHARGE * model.nmax * model.di / model.channel.epsi),
                cf,
                nmax: model.nmax,
            },
            temp,
            is1d: model.js1d * area / 2.,
            is2d: model.js2d * area / 2.,
            is1s: model.js1s * area / 2.,
            is2s: model.js2s * area / 2.,
            iso: model.astar * area / 2.,
            ggrwl: model.ggr * instance.l * instance.w / 2.,
            fgds: model.fgds * exp_tf,
            delf: model.delf * exp_tf,
            // `hfettemp.c` also derives `HFETAvcrit`, which only feeds
            // `DEVpnjlim`; HFET1's load never calls it, so it is not carried.
            gdpr: if model.rd == 0. { 0. } else { 1. / model.rd },
            gspr: if model.rs == 0. { 0. } else { 1. / model.rs },
            ggate: if model.rg == 0. { 0. } else { 1. / model.rg },
            tgf: if model.rf == 0. { 0. } else { 1. / model.rf },
            tgi: if model.ri == 0. { 0. } else { 1. / model.ri },
        };
        if [
            derived.temp,
            derived.channel.vt,
            derived.channel.tlambda,
            derived.channel.tmu,
            derived.channel.tvto,
            derived.channel.vt1,
            derived.channel.vt2,
            derived.channel.n0,
            derived.channel.gchi0,
            derived.channel.cf,
            derived.channel.imax,
            derived.iso,
            derived.ggrwl,
            derived.channel.imax,
        ]
        .iter()
        .any(|v| !v.is_finite())
            || derived.channel.vt == 0.
        {
            return Err(SpiceError::circuit(format!(
                "{}: HFET1 temperature derivation is out of range (check TF, DI, DELTAD, \
                 NMU and the instance temperature)",
                self.name
            )));
        }
        Ok(derived)
    }

    /// Scalar reference load using the same intrinsic and gate correction
    /// value equations as the continuous physical derivative formulation.
    fn hfeta(
        &self,
        derived: &Derived,
        vgs: Real,
        vds: Real,
        junction: (Real, Real, Real),
        gmin: Real,
    ) -> SpiceResult<Channel> {
        let point = match self.hfeta_law(
            derived,
            &vgs,
            &vds,
            junction,
            gmin,
            |_, value, boundary, direction| Ok(value.partial_cmp(&boundary) == Some(direction)),
        ) {
            Ok(point) => point,
            Err(never) => match never {},
        };
        if [point.cdrain, point.gm, point.gds, point.capgs, point.capgd]
            .iter()
            .any(|value| !value.is_finite())
        {
            return Err(SpiceError::circuit(format!(
                "{}: nonfinite hfeta channel equations",
                self.name
            )));
        }
        Ok(point)
    }

    /// The common HFET carrier and transport law, plus HFET1-specific
    /// thermionic and drain-current corrections. The scalar Newton slopes
    /// remain the reference ones; T propagates the actual physical partials.
    fn hfeta_law<T: Value>(
        &self,
        derived: &Derived,
        vgs: &T,
        vds: &T,
        junction: (T, T, Real),
        gmin: Real,
        mut guard: impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<Channel<T>, T::Error> {
        let model = &self.model;
        let intrinsic = super::channel::evaluate_law(
            &model.channel,
            &derived.channel,
            &self.instance,
            vgs,
            vds,
            &mut guard,
        )?;
        let terms = self.gatemod_law(
            derived,
            [vgs, vds],
            intrinsic.saturation.as_ref(),
            gmin,
            junction,
            &mut guard,
        )?;
        let mut cdrain = intrinsic.cdrain;
        let mut gm = intrinsic.gm;
        let mut gds = intrinsic.gds;
        if let Some(sat) = intrinsic.saturation
            && model.gatemod != 0.
            && (model.a1 != 0. || model.a2 != 0.)
        {
            let vmax = sat.vsate.scaled(model.cm3);
            let drain_power = vds.ratio(&vmax)?.power(model.mv1)?;
            let drain_scale = drain_power.offset(1.).power(model.mv1.recip())?;
            let vdse = vds.ratio(&drain_scale)?;
            let delvdsevmax =
                vdse.point() * drain_power.point() / ((1. + drain_power.point()) * vmax.point());
            let delvdsevds = 1. / ((1. + drain_power.point()) * drain_scale.point());
            let effective_drain_gate_slope =
                delvdsevmax * model.cm3 * sat.delvsatevgt * sat.delvgtvgs;
            let effective_drain_bias_slope =
                (delvdsevmax * model.cm3 * sat.delvsatevgt).mul_add(sat.sigma, delvdsevds);
            let gate_multiplier = sat
                .vgte
                .times(&vdse)
                .scaled_add(model.a2, &vgs.constant(1.));
            let effective_gate_slope = vdse.point() * sat.delvgtevgt;
            let drain_current_scale = model.a2 * terms.cgd.point();
            cdrain = gate_multiplier
                .product_add(&terms.cgd, &terms.cgs.scaled(-1.))
                .scaled_add(model.a1, &cdrain);
            gds = model.a1.mul_add(
                drain_current_scale.mul_add(
                    effective_gate_slope
                        .mul_add(sat.sigma, sat.vgte.point() * effective_drain_bias_slope),
                    gate_multiplier.point() * terms.gmd,
                ),
                gds,
            );
            gm = model.a1.mul_add(
                drain_current_scale.mul_add(
                    effective_gate_slope
                        .mul_add(sat.delvgtvgs, sat.vgte.point() * effective_drain_gate_slope),
                    gate_multiplier.point() * terms.gmg,
                ) - terms.ggs,
                gm,
            );
        }
        Ok(Channel {
            cdrain,
            gm,
            gds,
            capgs: intrinsic.capgs,
            capgd: intrinsic.capgd,
            cgd: terms.cgd,
            cgs: terms.cgs,
            ggs: terms.ggs,
            gmg: terms.gmg,
            gmd: terms.gmd,
        })
    }

    /// Thermionic gate currents, shared with the historical scalar slopes.
    fn gatemod_law<T: Value>(
        &self,
        derived: &Derived,
        [vgs, vds]: [&T; 2],
        saturation: Option<&super::channel::Saturation<T>>,
        gmin: Real,
        junction: (T, T, Real),
        guard: &mut impl FnMut(usize, &T, Real, Ordering) -> Result<bool, T::Error>,
    ) -> Result<GateTerms<T>, T::Error> {
        let model = &self.model;
        let (cgd, cgs, ggs) = junction;
        if model.gatemod == 0. {
            return Ok(GateTerms {
                cgd,
                cgs,
                ggs,
                gmg: 0.,
                gmd: 0.,
            });
        }
        let scales = |vsate: &T, saturation_slope, gate_slope| {
            (
                vsate.scaled_add(model.ck1, &vgs.constant(model.ck2)),
                vsate.scaled_add(model.cm1, &vgs.constant(model.cm2)),
                saturation_slope,
                gate_slope,
            )
        };
        let (vkneet, vmax, delvsatevgt, delvgtvgs) = saturation.map_or_else(
            || scales(&vgs.constant(0.), 0., 0.),
            |sat| scales(&sat.vsate, sat.delvsatevgt, sat.delvgtvgs),
        );
        let vt = derived.channel.vt;
        let temp = derived.temp;
        // Preserve the established zero-channel limit; the C expressions
        // otherwise divide by zero when both saturation scales vanish.
        if vkneet.point() == 0. || vmax.point() == 0. {
            return Ok(GateTerms {
                cgd: vgs.constant(0.),
                cgs: vgs.constant(0.),
                ggs: 0.,
                gmg: 0.,
                gmd: 0.,
            });
        }
        let drain_power = vds.ratio(&vmax)?.power(model.mt2)?;
        let drain_scale = drain_power.offset(1.).power(model.mt2.recip())?;
        let vdse = vds.ratio(&drain_scale)?;
        let knee_power = vdse.ratio(&vkneet)?.power(model.mt1)?;
        let knee_scale = knee_power.offset(1.).power(model.mt1.recip())?;
        let td = vdse
            .scaled(model.talpha)
            .times(&vdse)
            .ratio(&knee_scale)?
            .offset(temp);
        let emission_voltage = td.scaled(K_OVER_Q).scaled(model.m2d);
        let barrier_ratio = vgs.constant(model.phib).ratio(&td.scaled(BOLTZMANN))?;
        let gate_ratio = vgs.minus(&vdse).ratio(&emission_voltage)?;
        let emission_current = td
            .scaled(derived.iso)
            .times(&td)
            .times(&barrier_ratio.scaled(-1.).exponential())
            .times(&gate_ratio.exponential());
        let csat = derived.iso * temp * temp * (-model.phib / (BOLTZMANN * temp)).exp();
        let cgd = emission_current.offset(-csat);
        let delcgdvgs = emission_current.point() / emission_voltage.point();
        let delcgdtd = emission_current.point() * (barrier_ratio.point() - gate_ratio.point() + 2.)
            / td.point();
        let deltdvdse =
            model.talpha * vdse.point() * (2. - knee_power.point() / (1. + knee_power.point()))
                / knee_scale.point();
        let deltdvkneet =
            (td.point() - temp) * knee_power.point() / ((1. + knee_power.point()) * vkneet.point());
        let delvdsevmax =
            vdse.point() * drain_power.point() / ((1. + drain_power.point()) * vmax.point());
        let delvdsevds = 1. / ((1. + drain_power.point()) * drain_scale.point());
        let temp2 = delvsatevgt * delvgtvgs;
        let effective_drain_gate_slope = delvdsevmax * model.cm1 * temp2;
        let thermal_gate_slope =
            (deltdvkneet * model.ck1).mul_add(temp2, deltdvdse * effective_drain_gate_slope);
        let gmg = delcgdtd.mul_add(thermal_gate_slope, delcgdvgs);
        let vgt0 = vgs.point() - derived.channel.tvto;
        let sigma = model.channel.sigma0
            / (1. + ((vgt0 - model.channel.vsigmat) / model.channel.vsigma).exp());
        let temp2 = delvsatevgt * sigma;
        let effective_drain_bias_slope = (delvdsevmax * model.cm1).mul_add(temp2, delvdsevds);
        let thermal_drain_slope =
            (deltdvkneet * model.ck1).mul_add(temp2, deltdvdse * effective_drain_bias_slope);
        let gmd = delcgdtd.mul_add(thermal_drain_slope, -delcgdvgs * effective_drain_bias_slope);
        let vtn = vt * model.m2s;
        let (cgs, ggs) = if guard(4, vgs, -5. * vt, Ordering::Greater)? {
            let (current, slope) = vgs.divided_by(vtn).exponential_current(csat);
            (vgs.scaled_add(gmin, &current), slope / vtn + gmin)
        } else {
            let ggs = -csat / vgs.point() + gmin;
            (vgs.scaled_add(gmin, &vgs.constant(-csat)), ggs)
        };
        Ok(GateTerms {
            cgd,
            cgs,
            ggs,
            gmg,
            gmd,
        })
    }
}

/// `HFETAload`'s evaluated device quantities at one bias.
#[derive(Debug, Clone, Copy)]
struct Point {
    vgs: Real,
    vgd: Real,
    vds: Real,
    cgs: Real,
    ggs: Real,
    cgd: Real,
    ggd: Real,
    cd: Real,
    cg: Real,
    gm: Real,
    gds: Real,
    capgs: Real,
    capgd: Real,
    gmg: Real,
    gmd: Real,
}

impl Point {
    /// Publish this model's evaluated bias and charge state in reference order.
    fn store_trial(
        &self,
        context: &mut StampContext<'_>,
        start: Start,
        gate: PrimePrimeLoad,
        [qgs, qgd, qds]: [Real; 3],
        cqds: Real,
    ) -> SpiceResult<()> {
        let point = self;
        start.report(
            &mut context.states,
            Linearization {
                voltage: [point.vgs, point.vgd],
                gate_current: point.cg,
                drain_current: point.cd,
                transconductance: point.gm,
                output_conductance: point.gds,
                source_conductance: point.ggs,
                drain_conductance: point.ggd,
            },
        )?;
        for (index, value) in [
            (slot::VGS, point.vgs),
            (slot::VGSPP, gate.voltage[0]),
            (slot::VGD, point.vgd),
            (slot::VGDPP, gate.voltage[1]),
            (slot::CG, point.cg),
            (slot::CD, point.cd),
            (slot::CGD, point.cgd),
            (slot::CGS, point.cgs),
            (slot::GM, point.gm),
            (slot::GDS, point.gds),
            (slot::GGS, point.ggs),
            (slot::GGD, point.ggd),
            (slot::GGSPP, gate.conductance[0]),
            (slot::GGDPP, gate.conductance[1]),
            (slot::GMG, point.gmg),
            (slot::GMD, point.gmd),
            (slot::QGS, qgs),
            (slot::CQGS, gate.derivative[0]),
            (slot::QGD, qgd),
            (slot::CQGD, gate.derivative[1]),
            (slot::QDS, qds),
            (slot::CQDS, cqds),
        ] {
            context.states.set(index, value)?;
        }
        crate::devices::nonlinear::charge::store_drive_histories(
            &mut context.states,
            context.integration,
            slot::DRIVE
                .into_iter()
                .zip([gate.voltage[0], gate.voltage[1]]),
        )?;
        Ok(())
    }
}

impl Hfet1 {
    /// `HFETAload`'s initialization and limiting. `raw` and `ic` are already
    /// type-normalized (`HFETAload` multiplies every node difference by the
    /// model type).
    fn select_junctions(
        &self,
        derived: &Derived,
        states: &DeviceState<'_>,
        raw: [Real; 2],
        ic: [Real; 2],
    ) -> ([Real; 2], Start) {
        Start::select(
            states,
            raw,
            ic,
            self.initial.off,
            [slot::VGS, slot::VGD],
            [
                slot::CG,
                slot::CD,
                slot::GM,
                slot::GDS,
                slot::GGS,
                slot::GGD,
                slot::GMG,
                slot::GMD,
                slot::GGSPP,
                slot::GGDPP,
            ],
            |[vgs, vgd],
             [vgs0, vgd0],
             [cg0, cd0, gm0, gds0, ggs0, ggd0, gmg0, gmd0, ggspp0, ggdpp0]| {
                let source_delta = vgs - vgs0;
                let drain_delta = vgd - vgd0;
                let channel_delta = source_delta - drain_delta;
                let source_storage_delta = raw[0] - vgs0;
                let drain_storage_delta = raw[1] - vgd0;
                let gate_prediction = f64::mul_add(
                    ggspp0,
                    source_storage_delta,
                    f64::mul_add(
                        ggdpp0,
                        drain_storage_delta,
                        f64::mul_add(
                            ggs0,
                            source_delta,
                            f64::mul_add(
                                ggd0,
                                drain_delta,
                                f64::mul_add(
                                    gmd0,
                                    -channel_delta,
                                    f64::mul_add(gmg0, source_delta, cg0),
                                ),
                            ),
                        ),
                    ),
                );
                let drain_prediction = f64::mul_add(
                    ggd0,
                    -drain_delta,
                    f64::mul_add(gds0, channel_delta, f64::mul_add(gm0, source_delta, cd0)),
                ) - f64::mul_add(gmd0, -channel_delta, gmg0 * source_delta);
                // `HFETAload` limits only through `DEVfetlim`.
                let vgs = limiting::fetlim(vgs, vgs0, derived.channel.tvto);
                let vgd = limiting::fetlim(vgd, vgd0, derived.channel.tvto);
                (
                    [vgs, vgd],
                    Start::Limited {
                        junction_limited: false,
                        currents: [gate_prediction, drain_prediction],
                    },
                )
            },
        )
    }

    /// `HFETAload`'s device evaluation: the gate junctions, the `hfeta`
    /// channel and the inverse-mode normalization.
    fn point(&self, derived: &Derived, vgs: Real, vgd: Real, gmin: Real) -> SpiceResult<Point> {
        let [(mut cgs, mut ggs), (mut cgd, ggd)] = match self.gate_leak_law(
            derived,
            [&vgs, &vgd],
            gmin,
            |_, value, boundary, direction| Ok(value.partial_cmp(&boundary) == Some(direction)),
        ) {
            Ok(junctions) => junctions,
            Err(never) => match never {},
        };
        let mut vds = vgs - vgd;
        let inverse = vds < 0.;
        if inverse {
            vds = -vds;
        }
        // C's argument is `vds > 0 ? vgs : vgd` *after* the normalization
        // above, so it is `vgs` in inverse mode too.
        let channel = self.hfeta(
            derived,
            if vds > 0. { vgs } else { vgd },
            vds,
            (cgd, cgs, ggs),
            gmin,
        )?;
        cgd = channel.cgd;
        cgs = channel.cgs;
        ggs = channel.ggs;
        let cg = cgs + cgd;
        let (cdrain, source_cap, drain_cap) = if inverse {
            (-channel.cdrain, channel.capgd, channel.capgs)
        } else {
            (channel.cdrain, channel.capgs, channel.capgd)
        };
        Ok(Point {
            vgs,
            vgd,
            vds: vgs - vgd,
            cgs,
            ggs,
            cgd,
            ggd,
            cd: cdrain - cgd,
            cg,
            gm: channel.gm,
            gds: channel.gds,
            capgs: source_cap,
            capgd: drain_cap,
            gmg: channel.gmg,
            gmd: channel.gmd,
        })
    }
}

impl Hfet1 {
    /// Assemble the ordered reference residual and Jacobian only after the
    /// charge companions and trial-state writes are complete.
    fn stamp_mna(
        &self,
        context: &mut StampContext<'_>,
        derived: &Derived,
        point: &Point,
        gate: PrimePrimeLoad,
    ) -> SpiceResult<()> {
        let pol = self.model.pol;
        let m = self.instance.m;
        let PrimePrimeLoad {
            voltage: [source_charge_bias, drain_charge_bias],
            conductance: [source_companion, drain_companion],
            derivative: [source_rate, drain_rate],
        } = gate;
        let n = self.nodes;
        let (ggs, ggd, gmg, gmd) = (point.ggs, point.ggd, point.gmg, point.gmd);
        let (gm, gds) = (point.gm, point.gds);
        let [drain_series, source_series, gate_series, tgi, tgf] = n.series(derived);
        let drain_equivalent = pol
            * f64::mul_add(
                drain_companion,
                -drain_charge_bias,
                f64::mul_add(
                    gmd,
                    -point.vds,
                    f64::mul_add(
                        gmg,
                        -point.vgs,
                        f64::mul_add(ggd, -point.vgd, point.cgd + drain_rate),
                    ),
                ),
            );
        let source_equivalent = pol
            * f64::mul_add(
                source_companion,
                -source_charge_bias,
                f64::mul_add(ggs, -point.vgs, point.cgs + source_rate),
            );
        let cdreq = pol
            * f64::mul_add(
                gm,
                -point.vgs,
                f64::mul_add(gds, -point.vds, point.cd + point.cgd + drain_rate),
            );
        context.stamp_rhs(n.gp, m * (-source_equivalent - drain_equivalent))?;
        context.stamp_rhs(
            n.dp,
            m * pol.mul_add(
                f64::mul_add(
                    gmd,
                    -point.vds,
                    f64::mul_add(gmg, -point.vgs, f64::mul_add(ggd, -point.vgd, point.cgd)),
                ),
                -cdreq,
            ),
        )?;
        context.stamp_rhs(
            n.dpp,
            m * pol * f64::mul_add(drain_companion, -drain_charge_bias, drain_rate),
        )?;
        context.stamp_rhs(
            n.sp,
            m * pol.mul_add(f64::mul_add(ggs, -point.vgs, point.cgs), cdreq),
        )?;
        context.stamp_rhs(
            n.spp,
            m * pol * f64::mul_add(source_companion, -source_charge_bias, source_rate),
        )?;
        for (row, col, value) in [
            (n.d, n.d, m * drain_series),
            (n.s, n.s, m * source_series),
            (
                n.gp,
                n.gp,
                m * (ggd + ggs + source_companion + drain_companion + gmg + gate_series),
            ),
            (n.dp, n.dp, m * (gds + ggd - gmd + drain_series + tgf)),
            (n.sp, n.sp, m * (gds + gm + ggs + source_series + tgi)),
            (n.spp, n.spp, m * (tgi + source_companion)),
            (n.dpp, n.dpp, m * (tgf + drain_companion)),
            (n.d, n.dp, -m * drain_series),
            (n.dp, n.d, -m * drain_series),
            (n.s, n.sp, -m * source_series),
            (n.sp, n.s, -m * source_series),
            (n.gp, n.dp, m * (-ggd + gmd)),
            (n.dp, n.gp, m * (gm - ggd - gmg)),
            (n.gp, n.sp, -m * (ggs + gmg + gmd)),
            (n.sp, n.gp, m * (-ggs - gm)),
            (n.dp, n.sp, m * (-gds - gm + gmg + gmd)),
            (n.sp, n.dp, -m * gds),
            (n.sp, n.spp, -m * tgi),
            (n.spp, n.sp, -m * tgi),
            (n.gp, n.spp, -m * source_companion),
            (n.spp, n.gp, -m * source_companion),
            (n.dp, n.dpp, -m * tgf),
            (n.dpp, n.dp, -m * tgf),
            (n.gp, n.dpp, -m * drain_companion),
            (n.dpp, n.gp, -m * drain_companion),
            (n.g, n.g, m * gate_series),
            (n.g, n.gp, -m * gate_series),
            (n.gp, n.g, -m * gate_series),
        ] {
            context.stamp(row, col, value)?;
        }
        Ok(())
    }
}

impl Device for Hfet1 {
    super::identity::heterostructure_identity!(hfet, slot::COUNT, [slot::QGS, slot::QGD]);
    /// `hfetask.c`'s bias quantities, `m`-scaled as C stores them.
    fn observation_operating(
        &self,
        key: &str,
        context: &ModelContext,
        voltage: &dyn Fn(NodeId) -> Real,
        transient: bool,
        _state: Option<crate::devices::traits::ObservationState<'_>>,
    ) -> SpiceResult<Option<Real>> {
        let keys = [
            "vgs", "vgd", "cg", "cd", "cgd", "gm", "gds", "ggs", "ggd", "cs", "p",
        ];
        // C reads `qgs`/`cqgs`/`qgd`/`cqgd` out of `CKTstate0`, accumulated
        // across accepted points; this hook sees only the converged solution.
        if matches!(key, "qgs" | "cqgs" | "qgd" | "cqgd") {
            return Err(SpiceError::not_yet_ported(
                format!("{}: HFET1 @{}[{key}]", self.name, self.name),
                "src/spicelib/devices/hfet1/hfetask.c (HFETAqgs reads CKTstate0)",
            ));
        }
        if !keys.contains(&key) {
            return Ok(None);
        }
        if transient {
            return Err(SpiceError::not_yet_ported(
                format!("{}: transient @{}[{key}]", self.name, self.name),
                "src/spicelib/devices/hfet1/hfetload.c (charge companion)",
            ));
        }
        let derived = self.derived(context.temperature)?;
        let pol = self.model.pol;
        let vgs = pol * (voltage(self.nodes.gp) - voltage(self.nodes.sp));
        let vgd = pol * (voltage(self.nodes.gp) - voltage(self.nodes.dp));
        let point = self.point(&derived, vgs, vgd, context.gmin)?;
        let m = self.instance.m;
        Ok(Some(match key {
            "vgs" => point.vgs,
            "vgd" => point.vgd,
            "cg" => m * point.cg,
            "cd" => m * point.cd,
            "cgd" => m * point.cgd,
            "gm" => m * point.gm,
            "gds" => m * point.gds,
            "ggs" => m * point.ggs,
            "ggd" => m * point.ggd,
            // `hfetask.c`'s `cs` is the sum of the two gate currents, in the
            // device's own polarity.
            "cs" => m * (-point.cd - point.cg),
            _ => {
                let v = |n: NodeId| voltage(n);
                m * f64::mul_add(
                    point.cd + point.cg,
                    -v(self.nodes.s),
                    f64::mul_add(point.cg, v(self.nodes.g), point.cd * v(self.nodes.d)),
                )
            }
        }))
    }
    fn instance_parameter(&self, keyword: &str) -> Option<&'static str> {
        Instance::sweep_parameter(keyword)
    }
    /// `HFETAparam` with the instance schema's domains: a swept temperature is
    /// re-derived by the next load.
    fn with_instance_parameter(
        &self,
        parameter: &str,
        value: Real,
        context: &ModelContext,
    ) -> SpiceResult<Box<dyn Device>> {
        let instance = self.instance.swept(&self.name, parameter, value)?;
        let device = Self {
            name: self.name.clone(),
            model_name: self.model_name.clone(),
            terminals: self.terminals.clone(),
            nodes: self.nodes,
            model: self.model,
            instance,
            initial: self.initial.clone(),
            temperature_cache: TemperatureCache::new(),
        };
        device.derived(context.temperature)?;
        Ok(Box::new(device))
    }

    /// `HFETAload` without bypass or production. The equations and their order
    /// are C's, including the type factor on every node difference and on the
    /// loaded residual.
    fn physical_rate_histories(
        &self,
        visit: &mut dyn FnMut(crate::devices::traits::PhysicalRateHistory) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        for ((slot, drive_slot), terminal) in [slot::QGS, slot::QGD]
            .into_iter()
            .zip(slot::DRIVE)
            .zip([self.nodes.spp, self.nodes.dpp])
        {
            visit(crate::devices::traits::PhysicalRateHistory {
                slot,
                drive_slot,
                drive: [self.nodes.gp, terminal],
                polarity: self.model.pol,
            })?;
        }
        Ok(())
    }

    fn physical_charge_histories(
        &self,
        visit: &mut dyn FnMut(crate::devices::traits::PhysicalChargeHistory) -> SpiceResult<()>,
    ) -> SpiceResult<()> {
        if self.model.cds != 0. {
            visit(crate::devices::traits::PhysicalChargeHistory {
                slot: slot::QDS,
                electrical: Some((
                    [self.nodes.dp, self.nodes.sp],
                    self.model.pol * self.instance.m,
                )),
            })?;
        }
        Ok(())
    }

    fn supports_physical_time_law(&self) -> bool {
        true
    }

    fn assemble_nonlinear_taylor(
        &self,
        context: &mut crate::devices::physical_dae::TaylorContext<'_>,
    ) -> SpiceResult<()> {
        self.stamp_taylor(context)
    }

    fn stamp(&self, context: &mut StampContext<'_>) -> SpiceResult<()> {
        if context.mode.is_ac() {
            return Err(SpiceError::circuit(format!(
                "{}: HFET1 AC needs small-signal assembly",
                self.name
            )));
        }
        let derived = self.derived(context.temperature)?;
        let gmin = context.gmin;
        let pol = self.model.pol;
        let voltage = |n: NodeId| context.node_voltage(n);
        let raw = [
            pol * (voltage(self.nodes.gp) - voltage(self.nodes.sp)),
            pol * (voltage(self.nodes.gp) - voltage(self.nodes.dp)),
        ];
        // `hfetgetic.c`: unset initial conditions come from the external
        // nodes, and `HFETAload` scales them by the type.
        let ic = [
            self.initial.values[0].unwrap_or_else(|| voltage(self.nodes.d) - voltage(self.nodes.s)),
            self.initial.values[1].unwrap_or_else(|| voltage(self.nodes.g) - voltage(self.nodes.s)),
        ];
        let ([vgs, vgd], start) = self.select_junctions(&derived, &context.states, raw, ic);
        // `HFETAload` reads the prime-prime pair from the solution like the
        // prime pair (MESA's rule, with HFET1's predictor slots).
        let source_charge_bias = prime_prime(
            &context.states,
            self.nodes.spp == self.nodes.sp,
            vgs,
            slot::VGSPP,
            || pol * (voltage(self.nodes.gp) - voltage(self.nodes.spp)),
        );
        let drain_charge_bias = prime_prime(
            &context.states,
            self.nodes.dpp == self.nodes.dp,
            vgd,
            slot::VGDPP,
            || pol * (voltage(self.nodes.gp) - voltage(self.nodes.dpp)),
        );
        let mut point = self.point(&derived, vgs, vgd, gmin)?;
        // `HFETAload`'s charge storage, which C runs before its convergence
        // test. `qgs`/`qgd` accumulate from the accepted charges and the
        // prime-prime voltages; `qds` is the fixed `cds` across the channel.
        let mut cg = point.cg;
        let mut cd = point.cd;
        let mut gds = point.gds;
        let (mut source_companion, mut drain_companion, mut source_rate, mut drain_rate) =
            (0., 0., 0., 0.);
        // `HFETAcqds`: stored beside its charge because trapezoidal order 2
        // reads the accepted derivative (`state1[ccap]` in `NIintegrate`).
        let mut cqds = 0.;
        let step = charge_step(
            &mut context.states,
            context.mode,
            context.integration,
            context.forcing.is_some(),
            "HFET1",
            [
                ChargeInput::new(slot::QGS, source_charge_bias, point.capgs),
                ChargeInput::new(slot::QGD, drain_charge_bias, point.capgd),
                ChargeInput::new(slot::QDS, point.vds, self.model.cds),
            ],
            |states| {
                [
                    accepted(states, slot::VGSPP, source_charge_bias),
                    accepted(states, slot::VGDPP, drain_charge_bias),
                    accepted(states, slot::VGS, vgs) - accepted(states, slot::VGD, vgd),
                ]
            },
        )?;
        let [qgs, qgd, qds] = step.charges;
        if let Some([gs, gd, ds]) = step.companions {
            source_companion = gs.conductance;
            source_rate = gs.derivative;
            cg += gs.derivative;
            drain_companion = gd.conductance;
            drain_rate = gd.derivative;
            cg += gd.derivative;
            cd -= gd.derivative;
            gds += ds.conductance;
            cqds = ds.derivative;
            cd += cqds;
        }
        point = Point {
            cd,
            cg,
            gds,
            ..point
        };
        let gate = PrimePrimeLoad {
            voltage: [source_charge_bias, drain_charge_bias],
            conductance: [source_companion, drain_companion],
            derivative: [source_rate, drain_rate],
        };
        point.store_trial(context, start, gate, [qgs, qgd, qds], cqds)?;
        self.stamp_mna(context, &derived, &point, gate)
    }

    fn sensitivity(
        &self,
        context: &ModelContext,
    ) -> SpiceResult<Box<dyn crate::devices::sensitivity::DeviceSensitivity + '_>> {
        Ok(Box::new(Hfet1Sensitivity::new(self, context)))
    }

    /// `hfetacl.c`: the bias conductances plus `j omega` times the gate
    /// capacitances and the fixed drain-source `CDS`, with C's
    /// `kappa`/`fgds`/`delf` correction on `gds`.
    fn small_signal_depends_on_frequency(&self) -> bool {
        self.model.kappa != 0. && self.model.delf != 0.
    }

    fn assemble_small_signal(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        let derived = self.derived(context.model_context.temperature)?;
        let row = |node: NodeId| context.unknowns.node_row(node);
        let voltage = |node: NodeId| row(node).and_then(|r| bias.get(r)).unwrap_or(0.);
        let pol = self.model.pol;
        let vgs = pol * (voltage(self.nodes.gp) - voltage(self.nodes.sp));
        let vgd = pol * (voltage(self.nodes.gp) - voltage(self.nodes.dp));
        let m = self.instance.m;
        let point = self.point(&derived, vgs, vgd, context.model_context.gmin)?;
        let (gm, ggs, ggd, source_companion, drain_companion) =
            (point.gm, point.ggs, point.ggd, 0., 0.);
        let mut gds = point.gds;
        if self.model.kappa != 0. && derived.delf != 0. {
            let f = context.model_context.frequency;
            gds *= (0.5 * self.model.kappa)
                .mul_add(1. + ((f - derived.fgds) / derived.delf).tanh(), 1.);
        }
        let n = self.nodes;
        let [drain_series, source_series, gate_series, tgi, tgf] = n.series(&derived);
        for (a, b, value) in [
            (n.d, n.d, m * drain_series),
            (n.s, n.s, m * source_series),
            (
                n.gp,
                n.gp,
                m * (ggd + ggs + source_companion + drain_companion + gate_series),
            ),
            (n.dp, n.dp, m * (gds + ggd + drain_series + tgf)),
            (n.sp, n.sp, m * (gds + gm + ggs + source_series + tgi)),
            (n.spp, n.spp, m * (tgi + source_companion)),
            (n.dpp, n.dpp, m * (tgf + drain_companion)),
            (n.d, n.dp, -m * drain_series),
            (n.dp, n.d, -m * drain_series),
            (n.s, n.sp, -m * source_series),
            (n.sp, n.s, -m * source_series),
            (n.gp, n.dp, m * -ggd),
            (n.dp, n.gp, m * (gm - ggd)),
            (n.gp, n.sp, m * -ggs),
            (n.sp, n.gp, m * (-ggs - gm)),
            (n.dp, n.sp, m * (-gds - gm)),
            (n.sp, n.dp, m * -gds),
            (n.sp, n.spp, -m * tgi),
            (n.spp, n.sp, -m * tgi),
            (n.gp, n.spp, -m * source_companion),
            (n.spp, n.gp, -m * source_companion),
            (n.dp, n.dpp, -m * tgf),
            (n.dpp, n.dp, -m * tgf),
            (n.gp, n.dpp, -m * drain_companion),
            (n.dpp, n.gp, -m * drain_companion),
            (n.g, n.g, m * gate_series),
            (n.g, n.gp, -m * gate_series),
            (n.gp, n.g, -m * gate_series),
        ] {
            if let (Some(r), Some(c)) = (row(a), row(b)) {
                context.system.a.add(r, c, value)?;
            }
        }
        // C's `Ptr + 1` entries: `xgs = qgs omega` and `xgd = qgd omega`,
        // where a small-signal load stores the capacitances in those slots.
        context.nodal([n.gp, n.spp], m * point.capgs, true)?;
        context.nodal([n.gp, n.dpp], m * point.capgd, true)?;
        // `xds = CDS * CKTomega` across the channel, `m * (xds)`.
        self.cds_stamps(context)
    }
    /// `hfetpzl.c` is `hfetacl.c` with `s` in place of `j omega`, except
    /// that it multiplies `CDS` by the `CKTomega` the last AC analysis left
    /// (zero in a fresh run) as well as by `s`: a nonzero `CDS` is refused.
    fn assemble_pole_zero(
        &self,
        context: &mut LinearContext<'_>,
        bias: &Vector,
    ) -> SpiceResult<()> {
        if self.model.cds != 0. {
            return Err(SpiceError::not_yet_ported(
                format!(
                    "pole-zero analysis of HFET1 {} with CDS: hfetpzl.c scales it by a stale \
                     CKTomega",
                    self.name
                ),
                "src/spicelib/devices/hfet1/hfetpzl.c",
            ));
        }
        self.assemble_small_signal(context, bias)
    }
}

impl Hfet1 {
    /// `hfetacl.c`'s `m * (xds)` stamps, `xds = CDS * CKTomega`.
    fn cds_stamps(&self, context: &mut LinearContext<'_>) -> SpiceResult<()> {
        let (n, m) = (self.nodes, self.instance.m);
        let cds = self.model.cds;
        if cds == 0. {
            return Ok(());
        }
        for (a, b, value) in [
            (n.dp, n.dp, cds),
            (n.sp, n.sp, cds),
            (n.dp, n.sp, -cds),
            (n.sp, n.dp, -cds),
        ] {
            context.scaled_dynamic_sum(a, b, &[value], m)?;
        }
        Ok(())
    }
}

// ---- `.sens` (#164) -------------------------------------------------------

/// `hfet.c`'s `HFETAmPTable`, in C's order, filtered the way `set_param()`
/// (`cktsgen.c`) and `sens_getp()` filter it.
///
/// `vto` is the `IOPR` alias of `vt0`, `gatemod` is `IF_INTEGER` and
/// `nhfet`/`phfet` are `IF_FLAG`, so `(IF_SET|IF_ASK|IF_REAL)` drops all four.
/// `hfettemp.c` multiplies the *stored* threshold by the type on every call, so
/// a p-channel card's `vt0` (and everything derived from it) alternates sign
/// across the walk exactly as C's does.
const MODEL_PARAMETERS: &[SensitivityParameter] = &[
    SensitivityParameter::dc("vt0"),
    SensitivityParameter::dc("lambda"),
    SensitivityParameter::dc("rd"),
    SensitivityParameter::dc("rs"),
    SensitivityParameter::dc("rg"),
    SensitivityParameter::dc("rdi"),
    SensitivityParameter::dc("rsi"),
    SensitivityParameter::dc("rgs"),
    SensitivityParameter::dc("rgd"),
    SensitivityParameter::dc("ri"),
    SensitivityParameter::dc("rf"),
    SensitivityParameter::dc("eta"),
    SensitivityParameter::dc("m"),
    SensitivityParameter::dc("mc"),
    SensitivityParameter::dc("gamma"),
    SensitivityParameter::dc("sigma0"),
    SensitivityParameter::dc("vsigmat"),
    SensitivityParameter::dc("vsigma"),
    SensitivityParameter::dc("mu"),
    SensitivityParameter::dc("di"),
    SensitivityParameter::dc("delta"),
    SensitivityParameter::dc("vs"),
    SensitivityParameter::dc("nmax"),
    SensitivityParameter::dc("deltad"),
    SensitivityParameter::dc("js1d"),
    SensitivityParameter::dc("js2d"),
    SensitivityParameter::dc("js1s"),
    SensitivityParameter::dc("js2s"),
    SensitivityParameter::dc("m1d"),
    SensitivityParameter::dc("m2d"),
    SensitivityParameter::dc("m1s"),
    SensitivityParameter::dc("m2s"),
    SensitivityParameter::dc("epsi"),
    SensitivityParameter::dc("p"),
    SensitivityParameter::dc("cm3"),
    SensitivityParameter::dc("a1"),
    SensitivityParameter::dc("a2"),
    SensitivityParameter::dc("mv1"),
    SensitivityParameter::dc("kappa"),
    SensitivityParameter::dc("delf"),
    SensitivityParameter::dc("fgds"),
    SensitivityParameter::dc("tf"),
    SensitivityParameter::dc("cds"),
    SensitivityParameter::dc("phib"),
    SensitivityParameter::dc("talpha"),
    SensitivityParameter::dc("mt1"),
    SensitivityParameter::dc("mt2"),
    SensitivityParameter::dc("ck1"),
    SensitivityParameter::dc("ck2"),
    SensitivityParameter::dc("cm1"),
    SensitivityParameter::dc("cm2"),
    SensitivityParameter::dc("astar"),
    SensitivityParameter::dc("eta1"),
    SensitivityParameter::dc("d1"),
    SensitivityParameter::dc("vt1"),
    SensitivityParameter::dc("eta2"),
    SensitivityParameter::dc("d2"),
    SensitivityParameter::dc("vt2"),
    SensitivityParameter::dc("ggr"),
    SensitivityParameter::dc("del"),
    SensitivityParameter::dc("klambda"),
    SensitivityParameter::dc("kmu"),
    SensitivityParameter::dc("kvto"),
];

/// `hfet.c`'s `HFETApTable` under the same filter: `off` is `IF_FLAG`, the
/// probe parameters are `OP` (ask only) and `temp`/`dtemp` are the instance
/// temperatures.
const INSTANCE_PARAMETERS: &[SensitivityParameter] = &[
    SensitivityParameter::dc("l"),
    SensitivityParameter::dc("w"),
    SensitivityParameter::dc("m"),
    SensitivityParameter::dc("icvds"),
    SensitivityParameter::dc("icvgs"),
    SensitivityParameter::dc("temp"),
    SensitivityParameter::dc("dtemp"),
];

/// `hfettemp.c`/`hfetmpar.c`/`hfetsetup.c` replayed on C's records, with the
/// load being the port's own [`Hfet1`] rebuilt from them.
#[derive(Debug)]
pub(super) struct Hfet1Sensitivity<'a> {
    device: &'a Hfet1,
    circuit_kelvin: Real,
}

impl<'a> Hfet1Sensitivity<'a> {
    pub(super) fn new(device: &'a Hfet1, context: &ModelContext) -> Self {
        Self {
            device,
            circuit_kelvin: context.temperature + CELSIUS_TO_KELVIN,
        }
    }
}

impl SensitivityKernel for Hfet1Sensitivity<'_> {
    fn family(&self) -> SensitivityFamily {
        SensitivityFamily::Hfet1
    }

    fn model(&self) -> Option<&str> {
        Some(&self.device.model_name)
    }

    fn model_parameters(&self) -> &'static [SensitivityParameter] {
        MODEL_PARAMETERS
    }

    fn instance_parameters(&self) -> &'static [SensitivityParameter] {
        INSTANCE_PARAMETERS
    }

    fn records(&self) -> SpiceResult<(SensitivityRecord, SensitivityRecord)> {
        let m = &self.device.model;
        let pol = m.pol;
        let mut model = SensitivityRecord::new(self.family(), ParameterScope::Model);
        for (keyword, value, given) in [
            // The raw card value: `hfettemp.c` multiplies the stored field by
            // the type, and `temperature` below replays that.
            ("vt0", m.threshold / pol, true),
            ("lambda", m.lambda, true),
            ("rd", m.rd, true),
            ("rs", m.rs, true),
            ("rg", m.rg, true),
            ("rdi", m.channel.rdi, true),
            ("rsi", m.channel.rsi, true),
            ("rgs", m.rgs, true),
            ("rgd", m.rgd, true),
            ("ri", m.ri, true),
            ("rf", m.rf, true),
            ("eta", m.channel.eta, true),
            ("m", m.channel.m, true),
            ("mc", m.channel.mc, true),
            ("gamma", m.channel.gamma, true),
            ("sigma0", m.channel.sigma0, true),
            ("vsigmat", m.channel.vsigmat, true),
            ("vsigma", m.channel.vsigma, true),
            ("mu", m.mu, true),
            ("di", m.di, true),
            ("delta", m.delta, true),
            ("vs", m.channel.vs, true),
            ("nmax", m.nmax, true),
            ("deltad", m.deltad, true),
            ("js1d", m.js1d, true),
            ("js2d", m.js2d, true),
            ("js1s", m.js1s, true),
            ("js2s", m.js2s, true),
            ("m1d", m.m1d, true),
            ("m2d", m.m2d, true),
            ("m1s", m.m1s, true),
            ("m2s", m.m2s, true),
            ("epsi", m.channel.epsi, true),
            ("p", m.channel.pm, true),
            ("cm3", m.cm3, true),
            ("a1", m.a1, true),
            ("a2", m.a2, true),
            ("mv1", m.mv1, true),
            ("kappa", m.kappa, true),
            ("delf", m.delf, true),
            ("fgds", m.fgds, true),
            ("tf", m.tf.unwrap_or(self.circuit_kelvin), m.tf.is_some()),
            ("cds", m.cds, true),
            ("phib", m.phib, true),
            ("talpha", m.talpha, true),
            ("mt1", m.mt1, true),
            ("mt2", m.mt2, true),
            ("ck1", m.ck1, true),
            ("ck2", m.ck2, true),
            ("cm1", m.cm1, true),
            ("cm2", m.cm2, true),
            ("astar", m.astar, true),
            ("eta1", m.channel.eta1, true),
            ("d1", m.channel.d1, true),
            (
                "vt1",
                m.vt1
                    .unwrap_or(m.threshold + CHARGE * m.nmax * m.di / m.channel.epsi),
                m.vt1.is_some(),
            ),
            ("eta2", m.channel.eta2, m.eta2_given),
            ("d2", m.d2, m.d2_given),
            ("vt2", m.vt2.unwrap_or(m.threshold), m.vt2.is_some()),
            ("ggr", m.ggr, true),
            ("del", m.del, true),
            ("klambda", m.klambda, true),
            ("kmu", m.kmu, true),
            ("kvto", m.kvto, true),
        ] {
            model = model.with(keyword, value, given)?;
        }
        let mut instance = self.device.instance.sensitivity_record(
            self.family(),
            &self.device.initial,
            self.circuit_kelvin,
        )?;
        self.setup(&mut model, &mut instance)?;
        self.temperature(&mut model, &mut instance)?;
        Ok((model, instance))
    }

    fn ask(
        &self,
        scope: ParameterScope,
        keyword: &str,
        records: RecordPair<'_>,
    ) -> SpiceResult<Real> {
        ask_hfet(scope, keyword, records)
    }

    fn set(
        &self,
        scope: ParameterScope,
        keyword: &str,
        value: Real,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        // HFET1's model TF setter also reapplies the C-to-K offset.
        if scope == ParameterScope::Model && keyword == "tf" {
            return model.set(keyword, value + CELSIUS_TO_KELVIN);
        }
        set_hfet(scope, keyword, value, model, instance)
    }

    /// `hfetsetup.c`: `tf` defaults to `CKTtemp` and the instance temperature to
    /// `CKTtemp + DTEMP`.
    fn setup(
        &self,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        if !model.given("tf") {
            model.store("tf", self.circuit_kelvin)?;
        }
        if !instance.given("dtemp") {
            instance.store("dtemp", 0.)?;
        }
        if !instance.given("temp") {
            let dtemp = instance.value("dtemp")?;
            instance.store("temp", self.circuit_kelvin + dtemp)?;
        }
        Ok(())
    }

    /// `hfettemp.c`'s model-side arithmetic, which is the part that persists.
    ///
    /// The record's `vt0` *is* C's `HFETAthreshold`, the running product: every
    /// call multiplies it by the model type, and `vt2`/`vt1` follow it while
    /// they are not given. Nothing else is stored - the rest of `HFETAtemp`
    /// lands in per-instance fields, which the rebuilt device derives per load.
    fn temperature(
        &self,
        model: &mut SensitivityRecord,
        instance: &mut SensitivityRecord,
    ) -> SpiceResult<()> {
        let pol = self.device.model.pol;
        let threshold = model.value("vt0")? * pol;
        model.store("vt0", threshold)?;
        if !model.given("vt2") {
            model.store("vt2", threshold)?;
        }
        if !model.given("vt1") {
            let added = CHARGE * model.value("nmax")? * model.value("di")? / model.value("epsi")?;
            model.store("vt1", threshold + added)?;
        }
        let _ = instance;
        Ok(())
    }

    reconstructed_loads!(
        reset,
        /// `HFETAacLoad` after `cktsens.c`'s reset load: `gm`, `gds`, `ggs`,
        /// `ggd`, `ggspp`, `ggdpp` are the `CKTstate0` values `hfetload.c` stored
        /// at zero gate voltages with the reset records, the charge slots
        /// `qgs`/`qgd` are zero, and the model conductances, `CDS`, the
        /// frequency-dependent output conductance (`kappa`, `fgds`, `delf`) and
        /// `m` come from `current`.
        hfet1
    );
}

impl Hfet1Sensitivity<'_> {
    /// The port's HFET1 with the records' parameters.
    fn hfet1(&self, current: RecordPair<'_>) -> SpiceResult<Hfet1> {
        let (m, i) = (current.model, current.instance);
        let r = |keyword: &str| m.value(keyword);
        let model = Model {
            channel: ChannelModel {
                eta: r("eta")?,
                vs: r("vs")?,
                rsi: r("rsi")?,
                rdi: r("rdi")?,
                vsigmat: r("vsigmat")?,
                vsigma: r("vsigma")?,
                sigma0: r("sigma0")?,
                eta2: r("eta2")?,
                gamma: r("gamma")?,
                m: r("m")?,
                eta1: r("eta1")?,
                d1: r("d1")?,
                epsi: r("epsi")?,
                mc: r("mc")?,
                pm: r("p")?,
            },
            pol: self.device.model.pol,
            threshold: r("vt0")?,
            lambda: r("lambda")?,
            rd: r("rd")?,
            rs: r("rs")?,
            rg: r("rg")?,
            rgs: r("rgs")?,
            rgd: r("rgd")?,
            ri: r("ri")?,
            rf: r("rf")?,
            mu: r("mu")?,
            di: r("di")?,
            delta: r("delta")?,
            nmax: r("nmax")?,
            deltad: r("deltad")?,
            js1d: r("js1d")?,
            js2d: r("js2d")?,
            js1s: r("js1s")?,
            js2s: r("js2s")?,
            m1d: r("m1d")?,
            m2d: r("m2d")?,
            m1s: r("m1s")?,
            m2s: r("m2s")?,
            cm3: r("cm3")?,
            a1: r("a1")?,
            a2: r("a2")?,
            mv1: r("mv1")?,
            kappa: r("kappa")?,
            delf: r("delf")?,
            fgds: r("fgds")?,
            eta2_given: m.given("eta2"),
            d2_given: m.given("d2"),
            tf: Some(r("tf")?),
            cds: r("cds")?,
            phib: r("phib")?,
            talpha: r("talpha")?,
            mt1: r("mt1")?,
            mt2: r("mt2")?,
            ck1: r("ck1")?,
            ck2: r("ck2")?,
            cm1: r("cm1")?,
            cm2: r("cm2")?,
            astar: r("astar")?,
            vt1: Some(r("vt1")?),
            d2: r("d2")?,
            vt2: Some(r("vt2")?),
            ggr: r("ggr")?,
            del: r("del")?,
            gatemod: self.device.model.gatemod,
            klambda: r("klambda")?,
            kmu: r("kmu")?,
            kvto: r("kvto")?,
        };
        let instance = Instance::from_record(i)?;
        Ok(Hfet1 {
            name: self.device.name.clone(),
            model_name: self.device.model_name.clone(),
            terminals: self.device.terminals.clone(),
            nodes: self.device.nodes,
            model,
            instance,
            initial: self.device.initial.clone(),
            temperature_cache: TemperatureCache::new(),
        })
    }
}

impl ResetAcDevice for Hfet1 {
    /// `hfetacl.c`'s stamps in its order: the real parts, then the
    /// imaginary ones (`xgs`/`xgd` zero, `xds = CDS * CKTomega`).
    fn stamp_reset_ac(
        state: &Self,
        current: &Self,
        omega: Real,
        context: &mut LinearContext<'_>,
    ) -> SpiceResult<()> {
        let temperature = context.model_context.temperature;
        // `type * (0 - 0)`: a signed zero, as C's at zero node voltages.
        let zero = state.model.pol * 0.;
        let point = state.point(
            &state.derived(temperature)?,
            zero,
            zero,
            context.model_context.gmin,
        )?;
        let (gm, ggs, ggd) = (point.gm, point.ggs, point.ggd);
        // Only the transient companion writes `ggspp`/`ggdpp`.
        let (source_companion, drain_companion) = (0., 0.);
        let derived = current.derived(temperature)?;
        let xds = current.model.cds * omega;
        let (xgs, xgd) = (0. * omega, 0. * omega);
        let mut gds = point.gds;
        if current.model.kappa != 0. && derived.delf != 0. {
            let f = omega / 2. / std::f64::consts::PI;
            gds *= (0.5 * current.model.kappa)
                .mul_add(1. + ((f - derived.fgds) / derived.delf).tanh(), 1.);
        }
        let m = current.instance.m;
        let n = current.nodes;
        let [drain_series, source_series, gate_series, tgi, tgf] = n.series(&derived);
        let real = [
            (n.d, n.d, m * drain_series),
            (n.s, n.s, m * source_series),
            (
                n.gp,
                n.gp,
                m * (ggd + ggs + source_companion + drain_companion + gate_series),
            ),
            (n.dp, n.dp, m * (gds + ggd + drain_series + tgf)),
            (n.sp, n.sp, m * (gds + gm + ggs + source_series + tgi)),
            (n.spp, n.spp, m * (tgi + source_companion)),
            (n.dpp, n.dpp, m * (tgf + drain_companion)),
            (n.d, n.dp, -(m * drain_series)),
            (n.dp, n.d, -(m * drain_series)),
            (n.s, n.sp, -(m * source_series)),
            (n.sp, n.s, -(m * source_series)),
            (n.gp, n.dp, -(m * ggd)),
            (n.dp, n.gp, m * (gm - ggd)),
            (n.gp, n.sp, -(m * ggs)),
            (n.sp, n.gp, m * (-ggs - gm)),
            (n.dp, n.sp, m * (-gds - gm)),
            (n.sp, n.dp, -(m * gds)),
            (n.sp, n.spp, -(m * tgi)),
            (n.spp, n.sp, -(m * tgi)),
            (n.gp, n.spp, -(m * source_companion)),
            (n.spp, n.gp, -(m * source_companion)),
            (n.dp, n.dpp, -(m * tgf)),
            (n.dpp, n.dp, -(m * tgf)),
            (n.gp, n.dpp, -(m * drain_companion)),
            (n.dpp, n.gp, -(m * drain_companion)),
            (n.g, n.g, m * gate_series),
            (n.g, n.gp, -(m * gate_series)),
            (n.gp, n.g, -(m * gate_series)),
        ];
        let imaginary = [
            (n.gp, n.gp, m * (xgd + xgs)),
            (n.dpp, n.dpp, m * xgd),
            (n.spp, n.spp, m * xgs),
            (n.gp, n.dpp, -(m * xgd)),
            (n.gp, n.spp, -(m * xgs)),
            (n.dpp, n.gp, -(m * xgd)),
            (n.spp, n.gp, -(m * xgs)),
            (n.dp, n.dp, m * xds),
            (n.sp, n.sp, m * xds),
            (n.dp, n.sp, -(m * xds)),
            (n.sp, n.dp, -(m * xds)),
        ];
        stamp_reset(
            &current.name,
            node_stamps(&real, StampPart::Real)
                .chain(node_stamps(&imaginary, StampPart::Imaginary)),
            context,
        )
    }
}

static MODEL_SCHEMA: ScalarSchema<'static> = ScalarSchema::new(MODEL);
