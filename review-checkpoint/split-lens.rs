#[test]
fn batch75_a_lens_with_one_split_arc_keeps_its_exact_measure() {
    let imp = step_import(include_str!("../../../../tests/step-regressions/batch75_split_lens.step")).unwrap();
    assert_eq!(imp.bodies.len(), 1, "{:?}", imp.warnings);
    let m = measure(&imp.bodies[0].body).unwrap();
    eprintln!("split lens: faces {}, volume {}, area {}, notes {:?}", m.faces, m.volume, m.area, imp.warnings);
    assert!(!imp.warnings.iter().any(|w| w.contains("left out") || w.contains("as surfaces")), "{:?}", imp.warnings);
    assert_eq!(m.faces, 8);
    assert!((m.volume - (800. - 0.25 * std::f64::consts::PI)).abs() < 1e-6);
    assert!((m.area - 960.2).abs() < 1e-4);
}
