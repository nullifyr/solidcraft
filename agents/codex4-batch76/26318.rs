/// Append to crates/kernel/src/step_in/tests.rs. Vary only the floor support, including the
/// mirror above the rim. The four projected UV trims keep their same 20 by 10 footprint.
#[test]
fn review76_pocket_floor_near_the_record_tolerance() {
    let raw = include_str!("../../../../tests/step-regressions/cr_edgetol_0001.step");
    let mut failures = Vec::new();
    for delta in [-0.333_3_f64, -0.32, -0.251, -0.249, -0.15, 0.15, 0.249, 0.251, 0.32, 0.333_3] {
        let text = raw.replace("#188=CARTESIAN_POINT('',(10.0,10.0,9.7));",
            &format!("#188=CARTESIAN_POINT('',(10.0,10.0,{:.12}));", 10.0 + delta));
        assert_ne!(text, raw);
        let expected = 12_000.0 + 200.0 * delta;
        let check = || -> std::result::Result<(), String> {
            let import = step_import(&text).map_err(|e| e.to_string())?;
            let [part] = &import.bodies[..] else {
                return Err(format!("{} bodies {:?}", import.bodies.len(), import.warnings));
            };
            if !part.closed || part.refused.is_some() || part.body.face_count() != 7 {
                return Err(format!("closed={} faces={} {:?}", part.closed, part.body.face_count(), import.warnings));
            }
            let mut tolerances: Vec<_> = part.body.record().edges.iter().map(|edge| edge.tolerance).collect();
            tolerances.sort_by(f64::total_cmp);
            let biggest = &tolerances[tolerances.len() - 4..];
            let p = measure(&part.body).map_err(|e| format!("{e}; rims={biggest:?}"))?;
            eprintln!("offset {delta:+}: {:.9} mm3, area {:.9} mm2, rims {biggest:?}", p.volume, p.area);
            let rim_tolerance = 3.0 * delta.abs();
            if (p.volume - expected).abs() > 1e-6
                || (p.area - 3800.0).abs() > 1e-6
                || biggest.iter().any(|tol| (*tol - rim_tolerance).abs() > 1e-9)
            {
                return Err(format!("volume {} against {expected}; area {}; rims {biggest:?}", p.volume, p.area));
            }
            Ok(())
        };
        if let Err(e) = check() {
            failures.push(format!("{delta:+}: {e}"));
        }
    }
    for failure in &failures {
        eprintln!("POCKET_FAILURE {failure}");
    }
    assert!(failures.is_empty(), "{}", failures.len());
}

#[test]
fn review76_pocket_floor_past_the_record_tolerance() {
    let raw = include_str!("../../../../tests/step-regressions/cr_edgetol_0001.step");
    let text = raw.replace("#188=CARTESIAN_POINT('',(10.0,10.0,9.7));",
        "#188=CARTESIAN_POINT('',(10.0,10.0,9.666));");
    assert_ne!(text, raw);
    let import = match step_import(&text) {
        Ok(import) => import,
        Err(e) => {
            let why = e.to_string();
            assert!(why.contains("tolerance") || why.contains("face"), "{why}");
            eprintln!("out-of-limit 0.334 mm pocket: {why}");
            return;
        }
    };
    assert!(!import.bodies.iter().any(|b| b.closed && b.body.face_count() == 7), "{:?}", import.warnings);
    assert!(import.warnings.iter().any(|w| w.contains("tolerance") || w.contains("left out")), "{:?}", import.warnings);
    eprintln!("out-of-limit 0.334 mm pocket: {:?}", import.warnings);
}
