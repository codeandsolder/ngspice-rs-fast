//! #140: bound optimization value sites and transactional dirty evaluation.
use std::fmt::Write as _;
use std::path::Path;
use std::sync::Arc;
use std::time::Instant;

use ngspice_rs::analysis::optimization::parameters::{CandidateTopology, CircuitParameterPlan};
use ngspice_rs::netlist::Parser;
use ngspice_rs::netlist::ast::Netlist;
use ngspice_rs::netlist::elaborate::SiteKind;
use ngspice_rs::netlist::eval::{
    EvalBudget, EvalLimits, FunctionScope, ParameterPlan, ParameterScopeSpec,
};
use ngspice_rs::netlist::source::parse_deck_text;

fn deck(body: &str) -> Netlist {
    Parser::new()
        .parse_deck(&parse_deck_text(
            Path::new("optimization-value-sites.cir"),
            &format!("Bound values\n{body}\n.end\n"),
        ))
        .unwrap()
}

#[test]
fn typed_sites_keep_original_provenance_and_independent_inputs() {
    let source = deck(
        ".param x=2 y=3\nv1 in 0 {x}\nr1 in 0 {x+y}\n.tran {x*1e-9} {y*1e-8}\n.ic v(in)={x}\n.nodeset v(in)={y}\n.model dm d(is={y})\nd1 in 0 dm",
    );
    let plan = CircuitParameterPlan::new(source, &["x", "y"]).unwrap();
    let sites = plan.sites();
    assert!(
        sites
            .iter()
            .any(|site| matches!(site.kind, SiteKind::DeviceParameter { .. }))
    );
    assert!(
        sites
            .iter()
            .any(|site| matches!(site.kind, SiteKind::AnalysisArgument { .. }))
    );
    assert!(
        sites
            .iter()
            .any(|site| matches!(site.kind, SiteKind::InitialCondition { .. }))
    );
    assert!(
        sites
            .iter()
            .any(|site| matches!(site.kind, SiteKind::Nodeset { .. }))
    );
    assert!(
        sites
            .iter()
            .any(|site| matches!(site.kind, SiteKind::ModelParameter { .. }))
    );
    assert!(sites.iter().all(|site| !site.inputs().is_empty()));
    assert!(
        sites
            .iter()
            .all(|site| !site.location.to_string().is_empty())
    );
    let mut session = plan.session().unwrap();
    for (index, site) in sites.iter().enumerate() {
        assert_eq!(session.site_value(index), Some(site.baseline));
    }
    assert_eq!(session.site_value(sites.len()), None);
    session
        .update(&[5., 3.], &mut EvalBudget::default())
        .unwrap();
    assert!(session.last_site_evaluations() > 0);
    assert_eq!(session.site_value(sites.len()), None);
}

#[test]
fn exact_dependency_dirty_and_raw_equal_skip_rounding() {
    let source = deck(
        ".param x=2 y=3 flat={x-x}\nv1 in 0 2\nr1 in 0 {1000+flat}\nr2 in 0 {2000+(x-x)}\nr3 in 0 {3000+y}",
    );
    let plan = CircuitParameterPlan::new(source, &["x", "y"]).unwrap();
    let mut session = plan.session().unwrap();
    assert_eq!(plan.sites().len(), 3);
    session
        .update(&[8., 3.], &mut EvalBudget::default())
        .unwrap();
    assert_eq!(session.last_site_evaluations(), 1);
    assert_eq!(session.last_site_roundings(), 0);
    assert_eq!(session.topology(), CandidateTopology::Reused);
    for (index, expected) in [1000., 2000., 3003.].into_iter().enumerate() {
        assert_eq!(session.site_value(index), Some(expected));
    }
    session
        .update(&[8., 4.], &mut EvalBudget::default())
        .unwrap();
    assert_eq!(session.last_site_evaluations(), 1);
    assert_eq!(session.last_site_roundings(), 1);
    session
        .update(&[8., 4.], &mut EvalBudget::default())
        .unwrap();
    assert_eq!(session.last_site_evaluations(), 0);
    assert_eq!(session.last_site_roundings(), 0);
    session
        .update(&[2., 3.], &mut EvalBudget::default())
        .unwrap();
    assert_eq!(session.last_site_roundings(), 1);
    assert_eq!(session.site_value(2), Some(3003.));
}

#[test]
fn bound_function_names_shadowing_and_scalar_evaluator_agree() {
    let root = deck(".param x=2 y=3 sum={x+y}\n.func f(z)={2*z+sum}");
    let child = deck(".param y=7 sum={x+y}");
    let functions = FunctionScope::for_netlist(&root, &EvalBudget::default()).unwrap();
    let mut plan = ParameterPlan::new();
    let top = plan
        .add_scope(
            ParameterScopeSpec {
                parent: None,
                instance: None,
                functions: Some(Arc::clone(&functions)),
                bindings: &[],
                cards: &root.params,
                instance_overrides: false,
                tunables: &["x", "y"],
            },
            &mut EvalBudget::default(),
        )
        .unwrap();
    let sub = plan
        .add_scope(
            ParameterScopeSpec {
                parent: Some(top),
                instance: Some("xchild"),
                functions: Some(functions),
                bindings: &[],
                cards: &child.params,
                instance_overrides: false,
                tunables: &[],
            },
            &mut EvalBudget::default(),
        )
        .unwrap();
    let probe = deck("r1 in 0 {f(x)+sum}");
    let expr = match &probe.devices[0].parameters[0].kind {
        ngspice_rs::netlist::ast::ParameterKind::Expression(expr) => expr,
        other => panic!("expected expression: {other:?}"),
    };
    let bound = plan
        .bind_expression(sub, expr, &mut EvalBudget::default())
        .unwrap();
    assert_eq!(bound.inputs(), &[0]); // the nested scope shadows the outer y
    let mut state = plan.session();
    for input in [[4., 5.], [8., 2.], [4., 5.]] {
        state.update(&input, &mut EvalBudget::default()).unwrap();
        let direct = state
            .evaluate(sub, expr, &mut EvalBudget::default())
            .unwrap();
        let indexed = state
            .evaluate_bound(expr, &bound, &mut EvalBudget::default())
            .unwrap();
        assert_eq!(indexed.to_bits(), direct.to_bits());
    }
}

#[test]
fn rollback_preserves_cached_values_after_invalid_and_budget_failure() {
    let source = deck(".param x=2 reciprocal={1/x}\nv1 in 0 {x}\nr1 in 0 {1000+reciprocal}");
    let plan = CircuitParameterPlan::new(source, &["x"]).unwrap();
    let mut session = plan.session().unwrap();
    session.update(&[4.], &mut EvalBudget::default()).unwrap();
    let saved = plan
        .sites()
        .iter()
        .enumerate()
        .map(|(i, _)| session.site_value(i).unwrap())
        .collect::<Vec<_>>();
    let previous = session.last_site_evaluations();
    assert!(session.update(&[0.], &mut EvalBudget::default()).is_err());
    assert_eq!(session.last_site_evaluations(), previous);
    for (i, value) in saved.iter().enumerate() {
        assert_eq!(session.site_value(i).unwrap().to_bits(), value.to_bits());
    }
    let mut tight = EvalBudget::new(EvalLimits {
        nodes: 1,
        ..EvalLimits::default()
    });
    assert!(session.update(&[5.], &mut tight).is_err());
    session.update(&[4.], &mut EvalBudget::default()).unwrap();
    assert_eq!(session.last_site_evaluations(), 0);
    session.update(&[2.], &mut EvalBudget::default()).unwrap();
    assert_eq!(session.topology(), CandidateTopology::Reused);
}

#[test]
fn independent_sessions_keep_separate_site_caches() {
    let plan = Arc::new(
        CircuitParameterPlan::new(
            deck(".param x=2 y=3\nv1 in 0 {x}\nr1 in 0 {1000+y}"),
            &["x", "y"],
        )
        .unwrap(),
    );
    std::thread::scope(|threads| {
        for (x, y) in [(4., 5.), (8., 3.), (2., 7.), (12., 6.)] {
            let plan = Arc::clone(&plan);
            threads.spawn(move || {
                let mut session = plan.session().unwrap();
                session.update(&[x, y], &mut EvalBudget::default()).unwrap();
                assert_eq!(session.topology(), CandidateTopology::Reused);
                let values = plan
                    .sites()
                    .iter()
                    .enumerate()
                    .map(|(index, _)| session.site_value(index).unwrap())
                    .collect::<Vec<_>>();
                assert!(values.contains(&x));
                assert!(values.contains(&(1000. + y)));
            });
        }
    });
}

fn workload(sites: usize) -> Result<String, std::fmt::Error> {
    let mut input = String::from(".param x=1 y=2\nv1 in 0 1\n");
    for i in 0..sites {
        let variable = if i == 0 { "x" } else { "y" };
        writeln!(input, "r{} in 0 {{{}+{variable}}}", i + 1, 1000 + i)?;
    }
    Ok(input)
}

#[test]
#[ignore = "run manually; use Valgrind DHAT externally for allocation counts"]
fn benchmark_ten_thousand_candidates_and_one_hundred_twenty_eight_sites() {
    let plan = CircuitParameterPlan::new(deck(&workload(128).unwrap()), &["x", "y"]).unwrap();
    let mut session = plan.session().unwrap();
    assert_eq!(plan.sites().len(), 128);
    let start = Instant::now();
    let mut evaluated = 0;
    let mut rounded = 0;
    for i in 0..10_000 {
        session
            .update(&[f64::from(i) + 2., 2.], &mut EvalBudget::default())
            .unwrap();
        evaluated += session.last_site_evaluations();
        rounded += session.last_site_roundings();
    }
    let elapsed = start.elapsed();
    assert_eq!(evaluated, 10_000);
    assert_eq!(rounded, 10_000);
    eprintln!(
        "10k candidate updates: {elapsed:?}; 128 sites/candidate; evaluated {evaluated}; rounded {rounded}; naive evaluations {}",
        10_000 * 128
    );
}

#[test]
fn candidate_values_keep_numparam_decimal_rounding() {
    let plan =
        CircuitParameterPlan::new(deck(".param x=1\nv1 in 0 {x}\nr1 in 0 1k"), &["x"]).unwrap();
    let mut session = plan.session().unwrap();
    for value in [
        1.0_f64.next_up(),
        -1.0_f64.next_up(),
        9.999_999_999_999_998,
        0.25,
    ] {
        session
            .update(&[value], &mut EvalBudget::default())
            .unwrap();
        let text = ngspice_rs::netlist::elaborate::format_literal(value);
        let expected = ngspice_rs::primitives::parse_spice_number(&text).unwrap();
        assert_eq!(session.site_value(0).unwrap().to_bits(), expected.to_bits());
        assert_eq!(session.last_site_roundings(), 1);
    }
}

#[test]
#[ignore = "manual changed-site throughput and allocation benchmark"]
fn benchmark_changed_numeric_sites() {
    let plan = CircuitParameterPlan::new(deck(&workload(32).unwrap()), &["x", "y"]).unwrap();
    let mut session = plan.session().unwrap();
    for count in [1_000_u32, 10_000, 100_000] {
        let start = Instant::now();
        let mut rounded = 0;
        for index in 0..count {
            let value = f64::from(index) + 2.123_456_789_012_345;
            session
                .update(&[value, value + 1.], &mut EvalBudget::default())
                .unwrap();
            rounded += session.last_site_roundings();
        }
        assert_eq!(rounded, count as usize * 32);
        eprintln!(
            "changed-sites candidates={count} rounded={rounded} elapsed={:?}",
            start.elapsed()
        );
    }
}

#[test]
fn waveform_candidate_sites_rebuild_and_restore_immutable_forcing() {
    use ngspice_rs::devices::{Limit, TransientTiming};
    let source =
        deck(".param a=2 period=.5\nv1 in 0 pwl(0 0 {period/2} {a} {period} 0) r=0\nr1 in 0 1k");
    let plan = CircuitParameterPlan::new(source, &["a", "period"]).unwrap();
    let entries = plan
        .sites()
        .iter()
        .map(|site| match site.kind {
            SiteKind::DeviceVectorEntry {
                device: 0,
                parameter: 0,
                entry,
            } => entry,
            other => panic!("unexpected site {other:?}"),
        })
        .collect::<Vec<_>>();
    assert_eq!(entries, [2, 3, 4]);
    let mut session = plan.session().unwrap();
    for (coords, value) in [
        ([2., 0.5], 2.),
        ([4., 1.], 2.),
        ([6., 0.5], 6.),
        ([2., 0.5], 2.),
    ] {
        session.update(&coords, &mut EvalBudget::default()).unwrap();
        let mut system = session.circuit_mut().linear_system().unwrap();
        system
            .bind_transient_timing(&TransientTiming::new(0.015_625, 2., 0.015_625).unwrap())
            .unwrap();
        let actual = system.sources[0]
            .waveform
            .value_at(0.25, Limit::Right)
            .unwrap();
        assert_eq!(actual, value);
    }
    assert_eq!(session.topology(), CandidateTopology::Reused);
    assert!(
        session
            .update(&[2., 0.], &mut EvalBudget::default())
            .is_err()
    );
    let mut system = session.circuit_mut().linear_system().unwrap();
    system
        .bind_transient_timing(&TransientTiming::new(0.015_625, 2., 0.015_625).unwrap())
        .unwrap();
    assert_eq!(
        system.sources[0]
            .waveform
            .value_at(0.25, Limit::Right)
            .unwrap(),
        2.
    );
}

#[test]
fn conditional_macro_parameter_sites_restore_after_branch_switch() {
    let source = deck(
        ".param x=1 y=3 z=5\n.func pick(c,a,b) {ternary_fcn(c,a,b)}\n\
         v1 in 0 1\nr1 in 0 {1000+pick(x,y,z)}",
    );
    let plan = CircuitParameterPlan::new(source, &["x", "y", "z"]).unwrap();
    let mut session = plan.session().unwrap();
    assert_eq!(plan.sites().len(), 1);
    assert_eq!(plan.sites()[0].inputs(), &[0, 1, 2]);
    for (values, expected) in [
        ([1., 3., 5.], 1003.),
        ([0., 7., 11.], 1011.),
        ([1., 3., 5.], 1003.),
    ] {
        session.update(&values, &mut EvalBudget::default()).unwrap();
        assert_eq!(session.site_value(0), Some(expected));
    }
}

#[test]
fn prepared_occurrence_readback_matches_fresh_scalar_and_candidate_rebinding() {
    use model_normalize_ngspice::ltspice::substitute_parameter;
    let source = deck(
        ".param p=0.3\nv1 in 0 {ltspice_substitute(p)}\nr1 in 0 {p+1}\nr2 in 0 {ltspice_phase_select(ltspice_substitute(p),ltspice_runtime_value(p))}",
    );
    let plan = CircuitParameterPlan::new(source, &["p"]).unwrap();
    let mut session = plan.session().unwrap();
    assert_eq!(plan.sites().len(), 3);
    for p in [0.3_f64, 0.7, 0.3] {
        session.update(&[p], &mut EvalBudget::default()).unwrap();
        let expected = substitute_parameter(p).unwrap();
        assert_eq!(session.site_value(0).unwrap().to_bits(), expected.to_bits());
        assert_eq!(session.site_value(2).unwrap().to_bits(), expected.to_bits());
        let fresh = ngspice_rs::netlist::elaborate::literalize(&deck(&format!(
            ".param p={p}\nv1 in 0 {{ltspice_substitute(p)}}\nr1 in 0 {{p+1}}\nr2 in 0 {{ltspice_phase_select(ltspice_substitute(p),ltspice_runtime_value(p))}}",
        ))).unwrap();
        for (index, site) in fresh.sites.iter().enumerate() {
            assert_eq!(
                session.site_value(index).unwrap().to_bits(),
                site.read_back.to_bits()
            );
        }
    }
}

#[test]
fn candidate_prepared_law_depends_on_selected_phase_and_lexical_values() {
    use ngspice_rs::analysis::AnalysisInput;
    use ngspice_rs::primitives::AnalysisKind;
    let source = deck(
        ".param p=0.3\n.func discard(x) {0}\nv1 in 0 0\nB1 a 0 v=ltspice_phase_select(ltspice_substitute(p+discard(v(nonexistent))),ltspice_runtime_value(p)+discard(v(nonexistent)))\nB2 b 0 v=v(in)+ltspice_runtime_value(p)",
    );
    let plan = CircuitParameterPlan::new(source, &["p"]).unwrap();
    let mut session = plan.session().unwrap();
    let op = AnalysisInput::new(AnalysisKind::OperatingPoint)
        .resolve()
        .unwrap();
    for p in [0.3_f64, 0.7, 0.3] {
        session.update(&[p], &mut EvalBudget::default()).unwrap();
        let context = session.analysis_context();
        let plot = op.run(session.circuit_mut(), &context).unwrap();
        let expected = model_normalize_ngspice::ltspice::substitute_parameter(p).unwrap();
        for name in ["v(a)", "v(b)"] {
            assert_eq!(
                plot.value(name, 0).unwrap().re.to_bits(),
                expected.to_bits(),
                "{name}"
            );
        }
    }
}

#[test]
fn inactive_model_expressions_do_not_participate_in_candidate_rebuilds() {
    let source = deck(
        ".param x=2 y=3\nv1 in 0 1\nr1 in 0 mdl\n.model mdl r(r={1000*x})\n.model unused d(is={1/(y-3)})",
    );
    let plan = CircuitParameterPlan::new(source, &["x", "y"]).unwrap();
    assert_eq!(plan.sites().len(), 1);
    let mut session = plan.session().unwrap();
    session
        .update(&[2., 4.], &mut EvalBudget::default())
        .unwrap();
    assert_eq!(session.last_site_evaluations(), 0);
    assert_eq!(session.topology(), CandidateTopology::Reused);
    session
        .update(&[4., 4.], &mut EvalBudget::default())
        .unwrap();
    assert_eq!(session.site_value(0), Some(4000.));
}

#[test]
fn retained_duplicate_expressions_are_candidate_validation_sites() {
    use ngspice_rs::analysis::AnalysisInput;
    use ngspice_rs::primitives::AnalysisKind;
    let source =
        deck(".param y=4\nv1 in 0 1\nr1 in 0 dm\n.model dm r(r=1k)\n.model dm r(r={1000/(y-3)})");
    let plan = CircuitParameterPlan::new(source, &["y"]).unwrap();
    assert_eq!(plan.sites().len(), 1);
    let mut session = plan.session().unwrap();
    assert!(session.update(&[3.], &mut EvalBudget::default()).is_err());
    assert_eq!(session.site_value(0), Some(1000.));
    session.update(&[5.], &mut EvalBudget::default()).unwrap();
    assert_eq!(session.site_value(0), Some(500.));
    assert_eq!(session.topology(), CandidateTopology::Reused);
    assert_eq!(session.last_site_evaluations(), 1);
    let context = session.analysis_context();
    let plot = AnalysisInput::new(AnalysisKind::OperatingPoint)
        .resolve()
        .unwrap()
        .run(session.circuit_mut(), &context)
        .unwrap();
    assert_eq!(plot.value("i(v1)", 0).unwrap().re, -0.001);
}
