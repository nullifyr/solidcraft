#[cfg(test)]
#[test]
fn batch75_doubly_periodic_trim_keeps_both_legs_and_shallow_slope() {
    use std::f64::consts::TAU;
    let r = [6., 6.];
    let slope = 1. / 1024.;
    let top = |u: f64| 6.5 + slope * (u - 5.5);
    let corners = [[5.5, 5.5], [6.5, 5.5], [6.5, top(6.5)], [5.5, top(5.5)]];
    let segs: Vec<_> = corners.into_iter().zip(corners.into_iter().cycle().skip(1)).collect();
    let period = [Some(TAU); 2];
    let ix = index(&segs, period, r);
    let zero = Vec3::new(0., 0., 0.);
    let trim = Trim {
        segs, period, inside: Some(r), chords: Vec::new(), chord_error: 0.,
        lo: zero, hi: zero, unsupported: None, index: Some(ix), grid: None,
    };
    let mut count = 0;
    for u in [5.25, 5.75, 6., 6.25, 6.75] {
        for v in [5.25, 5.75, 6.25, top(u) - 1. / 8192., top(u) + 1. / 8192., 6.75] {
            let expected = 5.5 < u && u < 6.5 && 5.5 < v && v < top(u);
            for turns_u in -2..=2 {
                for turns_v in -2..=2 {
                    let q = [u + f64::from(turns_u) * TAU, v + f64::from(turns_v) * TAU];
                    assert_eq!(trim.contains(q), Some(expected), "q={q:?}, u={u}, v={v}");
                    count += 1;
                }
            }
        }
    }
    eprintln!("checked {count} shifted trapezoid classifications");
}
