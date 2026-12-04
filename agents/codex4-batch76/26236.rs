// Append to solidcore-step/src/topology_tests.rs on detached review merge.
#[test]
fn review76_straight_spline_positive_weights_and_bounded_projection() {
    let mut rejected = Vec::new();
    for (label, y0, span, rational, as_line) in [
        ("positive weights", 0.0, 25.0, true, false),
        ("shortened interior", 3.0, 19.0, false, false),
        ("outside both vertices", 30.0, 10.0, false, false),
        ("outside both vertices, LINE control", 30.0, 10.0, false, true),
        ("outside rational far end", -15.0, 10.0, true, false),
        ("outside rational start", 30.0, 10.0, true, false),
        ("one exactly on endpoint", 25.0, 10.0, false, false),
        ("one just inside endpoint, 2 nm", 24.999_998, 10.0, false, false),
        ("one just inside endpoint, 2 pm", 24.999_999_998, 10.0, false, false),
        ("one just inside endpoint, 2 pm, opposite end", -9.999_999_998, 10.0, false, false),
    ] {
        let mut w = W::default();
        let style = BoxStyle { spline_edge: Some((0.75, 0.0)), ..BoxStyle::default() };
        let faces = box_faces(&mut w, [0.0; 3], [40.0, 25.0, 12.0], style, &mut |_, _| Vec::new());
        let (curve_id, original) = w.s.lines()
            .find(|l| l.contains("=B_SPLINE_CURVE_WITH_KNOTS("))
            .unwrap().split_once('=').unwrap();
        let original = format!("{curve_id}={original}");
        let curve_id = curve_id.to_owned();
        let poles: Vec<u64> = (0..4).map(|k| w.pt([-0.75, y0 + span * f64::from(k) / 3.0, 12.0])).collect();
        let replacement = if as_line {
            let d = w.dir([0.0, 1.0, 0.0]);
            let v = w.add(format!("VECTOR('',#{d},1.)"));
            format!("{curve_id}=LINE('',#{},#{v});", poles[0])
        } else if rational {
            format!("{curve_id}=(BOUNDED_CURVE()B_SPLINE_CURVE(3,({}),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((4,4),(0.,1.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,2.,3.,4.))REPRESENTATION_ITEM(''));", list(&poles))
        } else {
            format!("{curve_id}=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);", list(&poles))
        };
        // Place the replacement after its new references. Entity IDs and face uses stay fixed.
        w.s = w.s.replace(&original, "");
        w.s.push_str(&format!("{replacement}\n"));
        let shell = closed_shell(&mut w, &faces);
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('block',#{shell})"));
        let result = read_solids(&w.file_with_uncertainty(&[solid], 1e-5));
        let Some(s) = result.solids.first().filter(|s| !s.sheet && s.brep.faces.len() == 6) else {
            let notes = result.solids.iter().flat_map(|s| &s.notes).collect::<Vec<_>>();
            eprintln!("{label}: {notes:?}, {:?}", result.failures);
            rejected.push(label);
            continue;
        };
        solidcore_ops::record_check::agreement(&s.brep).unwrap();
        let (body, _) = solidcore_ops::body::Body::from_record(&s.brep, false).unwrap();
        assert!(body.is_manifold_solid().unwrap(), "{label}");
        let volume = body.mass_properties(1e-8).unwrap().volume;
        assert!((volume - 40.0 * 25.0 * 12.0).abs() < 0.012, "{label}: {volume}");
        eprintln!("{label}: closed, {volume}");
    }
    assert!(rejected.is_empty(), "refused {rejected:?}");
}
