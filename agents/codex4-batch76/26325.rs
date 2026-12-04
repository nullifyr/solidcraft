/// Append to crates/kernel/src/step_in/tests.rs. All variants have the same 3D boundary
/// except for the line dividing the wall. Equal endpoints put it on an exact ruling.
#[test]
fn review76_seam_drift_and_parameter_axes() {
    let expected = seam_split_tube_volume();
    let mut failures = Vec::new();
    let check = |bottom, top, mode| -> std::result::Result<String, String> {
        let raw = seam_split_tube_file(bottom, top);
        let step = match mode {
            "offset" => raw.replace(
                "(0.0,0.25,0.5,0.75,1.0),(0.0,1.0),.UNSPECIFIED.",
                "(-12.0,-10.0,-8.0,-6.0,-4.0),(0.0,1.0),.UNSPECIFIED.",
            ),
            "transpose" => review76_transpose_tube(&raw),
            _ => raw,
        };
        let imported = step_import(&step).map_err(|e| e.to_string())?;
        let [body] = &imported.bodies[..] else {
            return Err(format!("{} bodies: {:?}", imported.bodies.len(), imported.warnings));
        };
        if !body.closed || body.refused.is_some() || !(4..=5).contains(&body.face_origin.len()) {
            return Err(format!("closed={} faces={} {:?}", body.closed, body.face_origin.len(), imported.warnings));
        }
        let volume = measure(&body.body).map_err(|e| e.to_string())?.volume;
        if rel(volume, expected) >= 1e-6 || imported.warnings.iter().any(|w| w.contains("left out")) {
            return Err(format!("volume={volume:.9} expected={expected:.9} {:?}", imported.warnings));
        }
        assert_face_domains_hold_their_trims(&body.body);
        use solidcore_record::brep::{Curve2, Loop};
        for (i, face) in body.body.record().faces.iter().enumerate() {
            let domain = solidcraft_geom::brep::eval::SurfaceEval::new(face.nurbs.as_ref().unwrap_or(&face.surface))
                .map_err(|e| e.to_string())?.domain();
            for l in &face.loops {
                let Loop::Edges { edges } = l else { continue };
                for edge in edges {
                    let points = match &edge.pcurve {
                        Curve2::Spline { points, .. } => points.clone(),
                        Curve2::RationalSpline { homogeneous, .. } =>
                            homogeneous.iter().map(|h| [h[0] / h[2], h[1] / h[2]]).collect(),
                    };
                    for p in points {
                        for (d, range) in domain.range.iter().enumerate() {
                            if let Some((lo, hi)) = range {
                                let round = 1e-9 * (hi - lo).abs().max(1.0);
                                if !(p[d] >= lo - round && p[d] <= hi + round) {
                                    return Err(format!("volume={volume:.9}, face {i} edge {} trim {p:?} lives outside axis {d} [{lo}, {hi}]", edge.edge));
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(format!("{volume:.9}; {}", imported.warnings.iter().filter(|w| w.contains("started elsewhere")).count()))
    };
    for mode in ["native", "offset", "transpose"] {
        for drift in [1e-8, 5e-7, 3e-6, 2e-5, 2e-4] {
            for sign in [-1.0, 1.0] {
                let d = drift * sign;
                for (bottom, top) in [(0.0, d), (d, 0.0), (d, d), (-d, d)] {
                    match check(bottom, top, mode) {
                        Ok(msg) => eprintln!("{mode} {bottom:+.1e} {top:+.1e}: OK {msg}"),
                        Err(msg) => failures.push(format!("{mode} {bottom:+.1e} {top:+.1e}: {msg}")),
                    }
                }
            }
        }
        for d in [-0.125, -0.015625, 0.015625, 0.125] {
            match check(d, d, mode) {
                Ok(msg) => eprintln!("{mode} {d:+.6} {d:+.6}: OK {msg}"),
                Err(msg) => failures.push(format!("{mode} {d:+.6} {d:+.6}: {msg}")),
            }
        }
    }
    for f in &failures {
        eprintln!("SEAM_FAILURE {f}");
    }
    assert!(failures.is_empty(), "{} of 132 valid variants failed", failures.len());
}

fn review76_transpose_tube(step: &str) -> String {
    let mut surfaces = Vec::new();
    let mut output = String::new();
    for line in step.lines() {
        if let Some((id, after)) = line.split_once("=B_SPLINE_SURFACE_WITH_KNOTS('',3,1,((") {
            let (grid, _) = after.split_once(")),.UNSPECIFIED.").unwrap();
            let (mut bottom, mut top) = (Vec::new(), Vec::new());
            for row in grid.split("),(") {
                let (b, t) = row.split_once(',').unwrap();
                bottom.push(b);
                top.push(t);
            }
            surfaces.push(id.to_owned());
            output.push_str(&format!(
                "{id}=B_SPLINE_SURFACE_WITH_KNOTS('',1,3,(({}),({})),.UNSPECIFIED.,.F.,.T.,.F.,(2,2),(4,3,3,3,4),(0.0,1.0),(0.0,0.25,0.5,0.75,1.0),.UNSPECIFIED.);\n",
                bottom.join(","),
                top.join(",")
            ));
        } else if line.contains("=ADVANCED_FACE(")
            && let Some(id) = surfaces.iter().find(|id| line.ends_with(&format!(",{id},.T.);")))
        {
            output.push_str(&line.replace(&format!(",{id},.T.);"), &format!(",{id},.F.);")));
            output.push('\n');
        } else {
            output.push_str(line);
            output.push('\n');
        }
    }
    assert_eq!(surfaces.len(), 2);
    output
}
