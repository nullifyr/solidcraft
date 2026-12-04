/// Append to crates/engine/src/drawing_scene_tests.rs.
#[test]
fn review76_note_length_at_the_single_run_boundary() {
    let mut disagreements = Vec::new();
    for (label, text) in [
        ("max run", "A".repeat(4000)),
        ("run + 1", "A".repeat(4001)),
        ("max note", "A".repeat(4096)),
        ("max note split", format!("{}\n{}", "A".repeat(2047), "B".repeat(2048))),
        ("UTF-8 at note byte limit", "Ø".repeat(2048)),
    ] {
        let (mut s, sheet, [front, _]) = front_and_top();
        let sheet_id = sheet_note(&mut s, sheet, [20.0, 260.0], json!(text));
        let view_id = view_note(&mut s, front, Some([50.0, 0.0, 0.0]), [60.0, -40.0], json!(text));
        let scene = built(&s, sheet);
        let reply = run(&mut s, CMD, json!({"sheet": ids::encode(sheet)}));
        for id in [sheet_id, view_id] {
            let state = scene.notes.iter().find(|note| note.note == id).unwrap();
            let group = scene.scene.groups.iter().find(|group| group.object == id);
            let encoded = ids::encode(id);
            let reported = reply["notes"].as_array().unwrap().iter().find(|note| note["note"] == json!(encoded)).unwrap();
            let expected = text.split('\n').collect::<Vec<_>>();
            let drawn = group.map(text_and_tips).map(|(runs, _)| runs);
            eprintln!("{label} id {id}: drawn={}, group={}, runs={:?}, why={:?}", state.drawn, group.is_some(),
                drawn.as_ref().map(|runs| runs.iter().map(String::len).collect::<Vec<_>>()), state.why);
            assert_eq!(reported["drawn"], json!(state.drawn));
            if !state.drawn || !drawn.is_some_and(|runs| runs == expected) {
                assert!(state.why.is_some(), "{label}: missing explanation");
                assert!(group.is_none(), "{label}: refused note retained its group or leader");
                disagreements.push(format!("{label}: {:?}", state.why));
            }
        }
    }
    assert!(disagreements.is_empty(), "{disagreements:?}");
}

#[test]
fn review76_notes_with_refused_resolved_text_are_absent() {
    let (mut s, sheet, [front, _]) = front_and_top();
    let content = json!([
        {"text": format!("{}\n", "A".repeat(63)).repeat(64)},
        {"field": {"source": "sheet", "key": "count"}}
    ]);
    let on_sheet = sheet_note(&mut s, sheet, [20.0, 260.0], content.clone());
    let on_view = view_note(&mut s, front, Some([50.0, 0.0, 0.0]), [60.0, -40.0], content);
    let scene = built(&s, sheet);
    let reply = run(&mut s, CMD, json!({"sheet": ids::encode(sheet)}));
    for id in [on_sheet, on_view] {
        let state = scene.notes.iter().find(|note| note.note == id).unwrap();
        let encoded = ids::encode(id);
        let reported = reply["notes"].as_array().unwrap().iter().find(|note| note["note"] == json!(encoded)).unwrap();
        assert!(!state.drawn, "{state:?}");
        assert_eq!(reported["drawn"], json!(false));
        assert!(state.why.as_deref().is_some_and(|why| why.contains("at most 4096 characters")), "{state:?}");
        assert!(!scene.scene.groups.iter().any(|group| group.object == id));
        eprintln!("resolved text refused for note {id}: {:?}", state.why);
    }
}
