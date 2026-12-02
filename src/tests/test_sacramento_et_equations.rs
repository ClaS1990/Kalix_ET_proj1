//! The Sacramento evaporation equations (`et_equation`): the five MARRMoT
//! flux functions ranked highest by Burns et al. (2026), applied to the upper
//! (E1) and lower (E3) zone tension water stores.

use crate::hydrology::rainfall_runoff::sacramento::{EtEquation, Sacramento};
use crate::io::ini_model_io::IniModelIO;
use crate::nodes::sacramento_node::SacramentoNode;
use crate::nodes::NodeEnum;
use crate::numerical::opt::optimisable_component::OptimisableComponent;

// ---------------------------------------------------------------------------
// The MARRMoT functions, transcribed from the .m files with dt = 1
// ---------------------------------------------------------------------------

fn marrmot_evap_3(p1: f64, s: f64, smax: f64, ep: f64) -> f64 {
    (s / (p1 * smax) * ep).min(ep).min(s)
}

fn marrmot_evap_4(ep: f64, p1: f64, s: f64, p2: f64, smax: f64) -> f64 {
    (ep * (p1 * (s - p2 * smax) / (smax - p2 * smax)).max(0.0)).min(s)
}

/// With one store, S1 / (S1 + S2) = 1.
fn marrmot_evap_8(s1: f64, p1: f64, p2: f64, ep: f64) -> f64 {
    (p1 * ep).min(s1 / p2 * p1 * ep).min(s1).max(0.0)
}

fn marrmot_evap_19(p1: f64, p2: f64, s: f64, smax: f64, ep: f64) -> f64 {
    s.min(ep).min(p1 * (s / smax).max(0.0).powf(p2) * ep)
}

fn marrmot_evap_21(p1: f64, p2: f64, s: f64, ep: f64) -> f64 {
    (p2.max((s / p1).min(1.0)) * ep).min(s)
}

/// A model with no impervious area, so E1 over the catchment equals E1 over
/// the pervious area, and with UZTWM = 50 mm.
fn model(equation: EtEquation, p1: f64, p2: f64) -> Sacramento {
    let mut sac = Sacramento::new();
    sac.set_params(0.0, 40.0, 23.0, 0.009, 0.043, 130.0, 0.0, 0.063,
                   1.0, 0.0, 0.0, 0.0, 40.0, 0.245, 50.0, 40.0, 0.1);
    sac.et_equation = equation;
    sac.et_p1 = p1;
    sac.et_p2 = p2;
    sac.initialize_state_empty();
    sac
}

/// E1 for one dry step from the given upper zone tension water.
fn e1(equation: EtEquation, p1: f64, p2: f64, uztwc: f64, pet: f64) -> f64 {
    let mut sac = model(equation, p1, p2);
    sac.set_uz_state_for_test(uztwc, 0.0, 0.0);
    sac.run_step(0.0, pet);
    sac.et_uztw
}

const STORES: [f64; 6] = [0.0, 0.5, 5.0, 20.0, 37.5, 50.0];
const PETS: [f64; 3] = [0.3, 4.0, 12.0];
const SMAX: f64 = 50.0;

fn assert_close(actual: f64, expected: f64, what: &str) {
    assert!((actual - expected).abs() < 1e-12, "{}: got {}, MARRMoT gives {}", what, actual, expected);
}

#[test]
fn evap_3_matches_marrmot() {
    for p1 in [0.2, 0.7, 1.0] {
        for s in STORES {
            for ep in PETS {
                let expected = if s == 0.0 { 0.0 } else { marrmot_evap_3(p1, s, SMAX, ep) };
                assert_close(e1(EtEquation::Evap3, p1, 0.0, s, ep), expected, &format!("evap_3 p1={} S={} Ep={}", p1, s, ep));
            }
        }
    }
}

#[test]
fn evap_4_matches_marrmot() {
    for (p1, p2) in [(0.5, 0.1), (1.0, 0.0), (0.8, 0.6)] {
        for s in STORES {
            for ep in PETS {
                assert_close(e1(EtEquation::Evap4, p1, p2, s, ep), marrmot_evap_4(ep, p1, s, p2, SMAX),
                             &format!("evap_4 p1={} p2={} S={} Ep={}", p1, p2, s, ep));
            }
        }
    }
}

#[test]
fn evap_8_matches_marrmot() {
    for (p1, p2) in [(0.5, 10.0), (1.0, 30.0), (0.9, 80.0)] {
        for s in STORES {
            for ep in PETS {
                let expected = if s == 0.0 { 0.0 } else { marrmot_evap_8(s, p1, p2, ep) };
                assert_close(e1(EtEquation::Evap8, p1, p2, s, ep), expected,
                             &format!("evap_8 p1={} p2={} S={} Ep={}", p1, p2, s, ep));
            }
        }
    }
}

#[test]
fn evap_19_matches_marrmot() {
    for (p1, p2) in [(0.3, 0.2), (1.0, 1.0), (0.7, 0.5)] {
        for s in STORES {
            for ep in PETS {
                assert_close(e1(EtEquation::Evap19, p1, p2, s, ep), marrmot_evap_19(p1, p2, s, SMAX, ep),
                             &format!("evap_19 p1={} p2={} S={} Ep={}", p1, p2, s, ep));
            }
        }
    }
}

#[test]
fn evap_21_matches_marrmot() {
    for (p1, p2) in [(10.0, 0.1), (40.0, 0.0), (80.0, 0.5)] {
        for s in STORES {
            for ep in PETS {
                assert_close(e1(EtEquation::Evap21, p1, p2, s, ep), marrmot_evap_21(p1, p2, s, ep),
                             &format!("evap_21 p1={} p2={} S={} Ep={}", p1, p2, s, ep));
            }
        }
    }
}

/// When the tension water cannot meet the demand, the free water supplies
/// the rest of PET, whichever equation set the demand.
#[test]
fn unmet_demand_falls_to_upper_zone_free_water() {
    let mut sac = model(EtEquation::Evap21, 10.0, 0.5);
    sac.set_uz_state_for_test(1.0, 20.0, 0.0);
    sac.run_step(0.0, 6.0);
    assert_close(sac.et_uztw, 1.0, "E1");
    assert_close(sac.et_uzfw, 5.0, "E2");
}

/// E3 for one dry step from the given lower zone tension water, with the
/// upper zone empty, so the PET left for the lower zone is all of it.
fn e3(equation: EtEquation, p1: f64, p2: f64, lztwc: f64, pet: f64) -> f64 {
    let mut sac = model(equation, p1, p2);
    sac.set_lztw_for_test(lztwc);
    sac.run_step(0.0, pet);
    assert_eq!(sac.et_uztw + sac.et_uzfw, 0.0);
    sac.et_lztw
}

const LZ_STORES: [f64; 5] = [0.0, 3.0, 40.0, 100.0, 130.0];
/// The lower zone scales on LZTWC / (UZTWM + LZTWM), as native Sacramento does.
const LZ_SMAX: f64 = 50.0 + 130.0;

/// The same equation, with the same p1 and p2, sets E3 from the lower zone's
/// content over the combined tension water capacity.
#[test]
fn lower_zone_matches_marrmot() {
    let cases: [(EtEquation, f64, f64, fn(f64, f64, f64, f64) -> f64); 5] = [
        (EtEquation::Evap3, 0.7, 0.0, |p1, _, s, ep| if s == 0.0 { 0.0 } else { marrmot_evap_3(p1, s, LZ_SMAX, ep) }),
        (EtEquation::Evap4, 0.8, 0.3, |p1, p2, s, ep| marrmot_evap_4(ep, p1, s, p2, LZ_SMAX)),
        (EtEquation::Evap8, 0.9, 60.0, |p1, p2, s, ep| if s == 0.0 { 0.0 } else { marrmot_evap_8(s, p1, p2, ep) }),
        (EtEquation::Evap19, 0.6, 0.4, |p1, p2, s, ep| marrmot_evap_19(p1, p2, s, LZ_SMAX, ep)),
        (EtEquation::Evap21, 50.0, 0.2, |p1, p2, s, ep| marrmot_evap_21(p1, p2, s, ep)),
    ];
    for (equation, p1, p2, reference) in cases {
        for s in LZ_STORES {
            for ep in PETS {
                assert_close(e3(equation, p1, p2, s, ep), reference(p1, p2, s, ep),
                             &format!("{:?} lower zone p1={} p2={} S={} Ep={}", equation, p1, p2, s, ep));
            }
        }
    }
}

/// The lower zone is offered only the PET the upper zone leaves.
#[test]
fn lower_zone_is_offered_the_residual() {
    let (p1, p2, pet) = (0.6, 0.4, 5.0);
    let mut sac = model(EtEquation::Evap19, p1, p2);
    sac.set_uz_state_for_test(25.0, 0.0, 0.0);
    sac.set_lztw_for_test(65.0);
    sac.run_step(0.0, pet);
    let e1 = marrmot_evap_19(p1, p2, 25.0, SMAX, pet);
    assert_close(sac.et_uztw, e1, "E1");
    assert_close(sac.et_lztw, marrmot_evap_19(p1, p2, 65.0, LZ_SMAX, pet - e1), "E3");
}

/// The native equation is untouched: E3 = residual * LZTWC / (UZTWM + LZTWM).
#[test]
fn native_lower_zone_is_unchanged() {
    let mut sac = model(EtEquation::Sacramento, 0.0, 0.0);
    sac.set_uz_state_for_test(25.0, 0.0, 0.0);
    sac.set_lztw_for_test(65.0);
    sac.run_step(0.0, 5.0);
    let e1 = 5.0 * 25.0 / 50.0;
    assert_close(sac.et_uztw, e1, "E1");
    assert_close(sac.et_lztw, (5.0 - e1) * 65.0 / (50.0 + 130.0), "E3");
}

/// Parameters that reduce each equation to linear scaling give the native
/// result over a long run, E1 and E3 both.
#[test]
fn equations_reduce_to_native_sacramento() {
    use crate::io::csv_io::read_ts;
    let rain = read_ts("./src/tests/example_data/fors/rain_infilled.csv").unwrap()[0].clone();
    let pet = read_ts("./src/tests/example_data/fors/mpot_rolled.csv").unwrap()[0].clone();
    let n = rain.len().min(pet.len());

    let run = |mut sac: Sacramento| -> (f64, f64, f64) {
        let (mut q, mut e1, mut e3) = (0.0, 0.0, 0.0);
        for i in 0..n {
            q += sac.run_step(rain.values[i], pet.values[i]);
            e1 += sac.et_uztw;
            e3 += sac.et_lztw;
        }
        (q, e1, e3)
    };
    let native = run(model(EtEquation::Sacramento, 0.0, 0.0));
    assert!(native.2 > 0.0);
    for (equation, p1, p2) in [(EtEquation::Evap3, 1.0, 0.0), (EtEquation::Evap4, 1.0, 0.0), (EtEquation::Evap19, 1.0, 1.0)] {
        let r = run(model(equation, p1, p2));
        for (what, got, want) in [("runoff", r.0, native.0), ("E1", r.1, native.1), ("E3", r.2, native.2)] {
            assert!((got - want).abs() < 1e-6 * want, "{:?} {} {} vs native {}", equation, what, got, want);
        }
    }
    // And a non-linear equation changes the answer
    let (q, _, _) = run(model(EtEquation::Evap19, 0.5, 0.3));
    assert!((q - native.0).abs() > 1e-3 * native.0);
}

// ---------------------------------------------------------------------------
// Model file
// ---------------------------------------------------------------------------

fn model_text(extra: &str) -> String {
    format!("[kalix]\n\n[node.sac]\nloc = 0, 0\ntype = sacramento\narea = 10\nevap = 4\nrain = 2\n\
             params = 0, 45, 60, 0.01, 0.01, 150, 0, 0.11, 1.5, 0, 0.2, 0.01, 25, 0.2, 47, 15, 0.1\n{}", extra)
}

fn sac_node(model: &crate::model::Model) -> &SacramentoNode {
    match model.get_node("sac") {
        Some(NodeEnum::SacramentoNode(n)) => n,
        _ => panic!("sac is not a Sacramento node"),
    }
}

#[test]
fn ini_reads_equation_and_params() {
    for (name, equation) in [("evap_19", EtEquation::Evap19), ("21", EtEquation::Evap21), ("EVAP_3", EtEquation::Evap3)] {
        let m = IniModelIO::read_model_string(&model_text(&format!("et_equation = {}\net_params = 0.6, 0.25\n", name))).unwrap();
        let sac = &sac_node(&m).sacramento_model;
        assert_eq!(sac.et_equation, equation);
        assert_eq!((sac.et_p1, sac.et_p2), (0.6, 0.25));
    }
    // et_params may come first
    let m = IniModelIO::read_model_string(&model_text("et_params = 0.6, 0.25\net_equation = evap_8\n")).unwrap();
    assert_eq!(sac_node(&m).sacramento_model.et_equation, EtEquation::Evap8);
    // Absent means native
    let m = IniModelIO::read_model_string(&model_text("")).unwrap();
    assert_eq!(sac_node(&m).sacramento_model.et_equation, EtEquation::Sacramento);
}

#[test]
fn ini_refuses_incomplete_equation_settings() {
    let refused = |extra: &str| IniModelIO::read_model_string(&model_text(extra)).err()
        .unwrap_or_else(|| panic!("accepted: {}", extra)).to_string();
    assert!(refused("et_equation = evap_19\n").contains("needs et_params"));
    assert!(refused("et_params = 0.5, 0.5\n").contains("no et_equation"));
    assert!(refused("et_equation = evap_19\net_params = 0.5\n").contains("2 values"));
    assert!(refused("et_equation = evap_7\net_params = 0.5, 0.5\n").contains("Unknown Sacramento et_equation"));
}

#[test]
fn ini_round_trips_equation() {
    // A model read from a file keeps the file's own spelling
    let m = IniModelIO::read_model_string(&model_text("et_equation = 19\net_params = 0.6, 0.25\n")).unwrap();
    let again = IniModelIO::read_model_string(&IniModelIO::model_to_string(&m)).unwrap();
    let sac = &sac_node(&again).sacramento_model;
    assert_eq!((sac.et_equation, sac.et_p1, sac.et_p2), (EtEquation::Evap19, 0.6, 0.25));

    // A model built in code writes both lines
    let mut built = crate::model::Model::new();
    let mut n = node_with(EtEquation::Evap21);
    n.sacramento_model.et_p1 = 30.0;
    n.sacramento_model.et_p2 = 0.1;
    built.add_node(NodeEnum::SacramentoNode(n));
    let text = IniModelIO::model_to_string(&built);
    assert!(text.contains("et_equation = evap_21"), "{}", text);
    assert!(text.contains("et_params = 30, 0.1"), "{}", text);

    // A native model writes neither line
    let native = IniModelIO::model_to_string(&IniModelIO::read_model_string(&model_text("")).unwrap());
    assert!(!native.contains("et_equation") && !native.contains("et_params"), "{}", native);
}

// ---------------------------------------------------------------------------
// Optimisable parameters
// ---------------------------------------------------------------------------

fn node_with(equation: EtEquation) -> SacramentoNode {
    let mut n = SacramentoNode::new();
    n.name = "sac".to_string();
    n.sacramento_model.et_equation = equation;
    n
}

#[test]
fn equation_parameters_are_listed_only_when_used() {
    let listed = |e| node_with(e).list_params();
    assert!(!listed(EtEquation::Sacramento).iter().any(|p| p.starts_with("et_")));
    let evap_3 = listed(EtEquation::Evap3);
    assert!(evap_3.contains(&"et_p1".to_string()) && !evap_3.contains(&"et_p2".to_string()));
    for e in [EtEquation::Evap4, EtEquation::Evap8, EtEquation::Evap19, EtEquation::Evap21] {
        let l = listed(e);
        assert!(l.contains(&"et_p1".to_string()) && l.contains(&"et_p2".to_string()), "{:?}", e);
        assert_eq!(l.len(), 19, "{:?}", e);
    }
}

#[test]
fn unused_equation_parameters_are_refused() {
    let mut n = node_with(EtEquation::Sacramento);
    assert!(n.set_param("et_p1", 0.5).is_err());
    let mut n = node_with(EtEquation::Evap3);
    assert!(n.set_param("et_p1", 0.5).is_ok());
    assert!(n.set_param("et_p2", 0.5).unwrap_err().contains("not used by et_equation = evap_3"));
    let mut n = node_with(EtEquation::Evap19);
    n.set_param("et_p1", 0.4).unwrap();
    n.set_param("et_p2", 0.3).unwrap();
    assert_eq!((n.get_param("et_p1").unwrap(), n.get_param("et_p2").unwrap()), (0.4, 0.3));
}

/// et_p1 and et_p2 calibrate alongside the 17 Sacramento parameters.
#[test]
fn equation_parameters_reach_the_model_through_optimisation() {
    use crate::numerical::opt::objectives::{ObjectiveFunction, SdebObjective};
    use crate::numerical::opt::optimisable::Optimisable;
    use crate::numerical::opt::{OptimisationProblem, ParameterMappingConfig};

    let text = std::fs::read_to_string("./src/tests/example_models/8/picnic_sacr.ini").unwrap()
        .replace("type = sacramento\n", "type = sacramento\net_equation = evap_19\net_params = 1, 1\n");
    let model = IniModelIO::read_model_string_with_working_directory(
        &text, Some(std::path::PathBuf::from("./src/tests/example_models/8"))).unwrap();
    let observed = crate::io::csv_io::read_ts("./src/tests/example_models/8/formatted_11000A.csv").unwrap()[0].clone();
    let mut problem = OptimisationProblem::single_comparison(
        model,
        ParameterMappingConfig::from_strings(vec![
            "node.my_sac.uztwm = lin_range(g(1), 10, 100)",
            "node.my_sac.et_p1 = lin_range(g(2), 0, 1)",
            "node.my_sac.et_p2 = lin_range(g(3), 0, 1)",
        ]).unwrap(),
        observed,
        "node.my_sac.ds_1".to_string(),
        ObjectiveFunction::SDEB(SdebObjective::new()),
    );
    problem.set_params(&[0.5, 0.3, 0.8]).unwrap();
    match problem.model.get_node("my_sac") {
        Some(NodeEnum::SacramentoNode(n)) => {
            let sac = &n.sacramento_model;
            assert!((sac.uztwm - 55.0).abs() < 1e-12);
            assert!((sac.et_p1 - 0.3).abs() < 1e-12);
            assert!((sac.et_p2 - 0.8).abs() < 1e-12);
        }
        _ => panic!("my_sac is not a Sacramento node"),
    }
}
