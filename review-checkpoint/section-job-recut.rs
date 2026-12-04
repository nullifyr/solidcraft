#[test]
fn batch75_inflight_section_cache_cannot_restore_a_superseded_cut() {
    let (mut s, sheet, [front, _]) = front_and_top();
    with_the_model(&mut s, |s| {
        run(s, "solid.box", json!({
            "length": 18, "width": 11, "height": 7,
            "corner": [31, 15, 21], "body_name": "Shoulder", "operation": "new"
        }))
    });
    let make_section = |s: &mut Session, x: f64, centre: [f64; 2]| {
        let line = json!({"kind": "full", "points": [[x, -10.0], [x, 30.0]], "arrows": "right"});
        let made = run(s, "drawing.view.section", json!({"parent": ids::encode(front), "line": line, "place": {"at": centre}}));
        ids::decode(made["view"].as_str().unwrap()).unwrap()
    };
    let left = make_section(&mut s, 25.0, [230.0, 100.0]);
    let right = make_section(&mut s, 75.0, [320.0, 100.0]);
    let initial = settled(&mut s, sheet);
    let warm = bytes(&initial.scene);
    for id in [left, right] {
        let stats = initial.views.iter().find(|v| v.view == id).unwrap().stats.unwrap();
        assert!(stats.prepared >= 1 && stats.scenes == 1);
    }
    assert_eq!(s.drawing_scenes.section_prepared.len(), 2);

    run(&mut s, "drawing.view.edit", json!({"view": ids::encode(left), "set": {"scale": "1:3"}}));
    let section_lines = |scene: &Scene| {
        let group = scene.groups.iter().find(|group| group.object == left && group.kind == ObjectKind::View).unwrap();
        serde_json::to_string(&group.items).unwrap()
    };
    let before_recut = built(&s, sheet).scene;
    assert!(bytes(&before_recut) != warm, "scale edit should change the scene");
    extract(&mut s, sheet).unwrap();
    let job = begin(&mut s).unwrap();
    assert_eq!(job.view(), Some(left));
    let old = job.run();
    let mut d = (**s.drawing("test").unwrap()).clone();
    let left_record = d.views.iter_mut().find(|v| v.id == left).unwrap();
    let ViewKind::Section { line, .. } = &mut Arc::make_mut(left_record).kind else { panic!("section view") };
    *line = solidcraft_doc::drawing::cutting_line::CuttingLine::new(
        solidcraft_doc::drawing::cutting_line::SectionKind::Full,
        vec![Vec2::new(40.0, -10.0), Vec2::new(40.0, 30.0)],
        solidcraft_doc::drawing::cutting_line::ArrowSide::Right,
    )
    .unwrap();
    s.doc_mut().put_drawing(Arc::new(d));

    let d = s.drawing("test").unwrap().clone();
    let shown = as_shown(&mut s, &d, sheet).unwrap().scene;
    assert!(section_lines(&shown) != section_lines(&before_recut), "moving across the shoulder should change the section lines at the same scale");
    let current = bytes(&shown);
    assert!(current == bytes(&built(&s, sheet).scene), "direct scene differs from fresh build");
    assert!(!finish(&mut s, old));
    assert_eq!(s.drawing_scenes.section_prepared.len(), 2);
    assert!(s.drawing_scenes.section_prepared.contains_key(&right));
    assert!(current == bytes(&settled(&mut s, sheet).scene), "window scene differs after stale job");
    eprintln!("Two section caches retained. Superseded job rejected. Fresh and cached scenes agree.");
}
