//! BSIM4 options that are not ported must stop the run with a message, not change the result.

use spice_rs::parser::parse_netlist;
use spice_rs::runner::run_netlist;

fn deck(model: &str, instance: &str, cards: &str) -> String {
    format!(
        "* BSIM4 options\nVD d 0 1\nVG g 0 1\nM1 d g 0 0 {model} W=1u L=0.1u {instance}\n{cards}\n.op\n.end\n"
    )
}

fn parse(netlist: &str) -> Result<(), String> {
    parse_netlist(netlist).map(|_| ())
}

fn error_for(params: &str, instance: &str) -> String {
    let card = format!(".model NM NMOS (LEVEL=14 VERSION=4.8 TOXE=3n {params})");
    parse(&deck("NM", instance, &card)).expect_err(params)
}

fn accepts(params: &str, instance: &str) {
    let card = format!(".model NM NMOS (LEVEL=14 VERSION=4.8 TOXE=3n {params})");
    parse(&deck("NM", instance, &card)).unwrap();
}

#[test]
fn unsupported_selectors_are_named_together() {
    for selector in ["RDSMOD", "RGATEMOD", "RBODYMOD", "IGCMOD", "IGBMOD", "MTRLMOD", "GIDLMOD"] {
        let message = error_for(&format!("{selector}=1"), "");
        assert!(message.contains("M1") && message.contains(&format!("{selector}=1")), "{message}");
    }
    let message = error_for("RDSMOD=1 IGCMOD=2", "");
    assert!(message.contains("RDSMOD=1, IGCMOD=2"), "{message}");
}

#[test]
fn instance_selector_replaces_the_card_value() {
    assert!(error_for("", "RGATEMOD=2").contains("RGATEMOD=2"));
    let card = ".model NM NMOS (LEVEL=14 VERSION=4.8 TOXE=3n RBODYMOD=1)";
    parse(&deck("NM", "RBODYMOD=0", card)).unwrap();
}

#[test]
fn nonzero_size_scaling_is_an_error() {
    let message = error_for("LVTH0=1e-9 WU0=0 PVSAT=2e-9 LL=1e-15", "");
    assert!(message.contains("(LVTH0, PVSAT, LL)"), "{message}");
}

#[test]
fn plain_parameters_are_not_mistaken_for_size_scaling() {
    let card = ".model NM NMOS (LEVEL=14 VERSION=4.8 TOXE=3n LPE0=1e-7 LINT=1n WINT=1n LC=5n WR=1 PCLM=1.2 PRT=1 LLN=1)";
    parse(&deck("NM", "", card)).unwrap();
}

#[test]
fn binned_card_is_not_replaced_by_a_default_model() {
    let card = ".model NCH.1 NMOS (LEVEL=14 VERSION=4.8 TOXE=3n LMIN=0.05u LMAX=1u)";
    let message = parse(&deck("NCH", "", card)).unwrap_err();
    assert!(message.contains("NCH") && message.contains("bin"), "{message}");
}

#[test]
fn unused_card_does_not_stop_the_run() {
    let cards = ".model NM NMOS (LEVEL=14 VERSION=4.8 TOXE=3n)\n.model OTHER NMOS (LEVEL=14 RDSMOD=1 LVTH0=1n)";
    parse(&deck("NM", "", cards)).unwrap();
}

#[test]
fn bad_instance_values_are_errors() {
    assert!(error_for("", "NF=0").contains("NF"));
    assert!(error_for("", "AD=abc").contains("AD"));
}

#[test]
fn stress_is_an_error_only_where_it_acts() {
    let stress = "KU0=-2e-8 KVTH0=2e-8";
    let message = error_for(stress, "SA=0.3u SB=0.3u");
    assert!(message.contains("M1") && message.contains("(KU0, KVTH0)"), "{message}");
    error_for("STK2=1e-8", "SA=0.3u SB=0.3u SD=0.2u NF=2");
    // ngspice 45.2 gives the unstressed current for each of these.
    for (params, instance) in [
        (stress, ""), (stress, "SA=0.3u"), (stress, "SA=0.3u SB=0.3u NF=2"),
        ("KU0=0 KVSAT=0.5 TKU0=1", "SA=0.3u SB=0.3u"),
    ] {
        accepts(params, instance);
    }
}

#[test]
fn well_proximity_is_an_error_only_where_it_acts() {
    let proximity = "WPEMOD=1 KVTH0WE=0.01 LK2WE=0.01";
    for instance in ["SC=0.5u", "SCA=2"] {
        let message = error_for(proximity, instance);
        assert!(message.contains("(KVTH0WE, LK2WE)"), "{message}");
    }
    accepts(proximity, "");
    accepts(proximity, "SCA=0 SC=0.5u");
    accepts("WPEMOD=0 KVTH0WE=0.01", "SC=0.5u");
}

#[test]
fn instance_variations_are_errors() {
    for variation in ["DELVTO=0.05", "MULU0=0.8", "MULT_I=2", "MULT_Q=2"] {
        assert!(error_for("", variation).contains(variation));
    }
    accepts("", "DELVTO=0 MULU0=1 MULT_I=1 MULT_Q=1");
}

#[test]
fn trnqsmod_stops_only_transient() {
    let dc = deck("NM", "", ".model NM NMOS (LEVEL=14 VERSION=4.8 TOXE=3n TRNQSMOD=1)");
    run_netlist(&dc).unwrap();
    let message = run_netlist(&dc.replace(".op", ".tran 1n 10n")).unwrap_err();
    assert!(message.contains("TRNQSMOD=1"), "{message}");
}

#[test]
fn temperature_option_yields_to_temp_card() {
    let temp = |cards: &str| {
        parse_netlist(&format!("* temperature\nV1 a 0 1\nR1 a 0 1k\n{cards}\n.op\n.end\n")).unwrap().temp
    };
    assert_eq!(temp(""), None);
    assert_eq!(temp(".options temp=85"), Some(85.0));
    assert_eq!(temp(".option reltol = 1e-4 TEMP = 0"), Some(0.0));
    assert_eq!(temp(".temp 50\n.options temp=85"), Some(50.0));
    assert_eq!(temp(".options temp=85\n.temp 50"), Some(50.0));
}

#[test]
fn u0_must_be_positive() {
    assert!(error_for("U0=0", "").contains("U0=0"));
}

#[test]
fn transient_names_the_unsupported_charge_model() {
    for analysis in [".tran 1n 10n", ".tran 1n 10n uic"] {
        let netlist = deck("NM", "", ".model NM NMOS (LEVEL=14 VERSION=4.8 TOXE=3n CAPMOD=0)").replace(".op", analysis);
        let message = run_netlist(&netlist).unwrap_err();
        assert!(message.contains("M1") && message.contains("CAPMOD=0"), "{message}");
    }
}
