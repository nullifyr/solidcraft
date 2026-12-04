#[test]
fn batch75_pdf_outline_sheet_can_still_hit_the_dxf_byte_ceiling() {
    use crate::paper::{PdfOptions, paper_pdf};
    use solidcraft_geom::paper::text::{Cluster, Embed, Font, FontFlags, FontGlyph, FontMetrics, PlacedGlyph, TextRun};

    // A concentric 8-loop target, four cubic quarters per loop, with alternating winding.
    let outline = (1..=8)
        .map(|ring| {
            let radius = 32.0 * f64::from(ring);
            let turn = if ring % 2 == 0 { 1. } else { -1. };
            let center = p(300., 350.);
            let point = |a: f64| center + p(a.cos(), turn * a.sin()) * radius;
            let handle = |a: f64| p(-a.sin(), turn * a.cos()) * (radius * 0.552_284_749_830_793_6);
            let quarter = std::f64::consts::FRAC_PI_2;
            Loop2 {
                segs: (0..4)
                    .map(|i| {
                        let (a, b) = (f64::from(i) * quarter, f64::from(i + 1) * quarter);
                        Seg2::Cubic { p0: point(a), p1: point(a) + handle(a), p2: point(b) - handle(b), p3: point(b) }
                    })
                    .collect(),
            }
        })
        .collect();
    let metrics = FontMetrics {
        ascent: 900, descent: -200, cap_height: 700, bbox: [0, 0, 600, 700],
        italic_angle: 0., flags: FontFlags::default(), stem_v: 80,
    };
    let font = Font {
        id: [7; 32], bytes: std::sync::Arc::from([1u8]), face: 0, postscript_name: "Targets".into(),
        family: "Targets".into(), embed: Embed::Outlines, num_glyphs: 2, units_per_em: 1000,
        metrics, glyphs: [(1, FontGlyph { advance: 600, outline })].into(),
    };
    const COLUMNS: u32 = 128;
    const ROWS: u32 = 128;
    let items = (0..ROWS)
        .map(|row| Item::Text(TextRun {
            font: [7; 32], scale: 0.003, origin: p(10., 10. + 2. * f64::from(row)),
            angle: 0., slant: 0.,
            glyphs: (0..COLUMNS).map(|col| PlacedGlyph { id: 1, x: 2. * f64::from(col), rise: 0., advance: 1.8 }).collect(),
            text: "O".repeat(COLUMNS as usize),
            clusters: (0..COLUMNS).map(|i| Cluster { glyphs: i..i + 1, text: i..i + 1 }).collect(),
            rtl: false,
        }))
        .collect();
    let mut scene = Scene::new(p(300., 300.), vec![Group { object: 1, kind: ObjectKind::Note, items }]);
    scene.fonts.push(font);
    let prepared = scene.prepare().unwrap();
    let (pdf, _) = paper_pdf(&prepared, &PdfOptions::default()).unwrap();
    assert!(pdf.starts_with(b"%PDF-"));
    let dx = paper_dxf(&prepared, &|_| 0.5);
    eprintln!("records {}, PDF {} bytes, DXF {:?}", scene.groups[0].records(), pdf.len(), dx.as_ref().map(|(out, _)| out.len()));
    let err = dx.unwrap_err().to_string();
    assert!(err.contains("drawing-byte limit"), "{err}");
}
