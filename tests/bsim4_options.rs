//! BSIM4 options that are not ported must stop the run with a message, not change the result.

use spice_rs::parser::parse_netlist;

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
