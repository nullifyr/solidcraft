//! Axial Extrude From Object can now follow the cone. Mark saved From Object picks
//! with `from_cone_level` so cone starts keep their original level. Other faces are
//! unaffected. The last release warns about the newer format, ignores this field
//! (keeping its level start on cones), and preserves unknown data when saving.
use serde_json::Value;

pub const EACH_FEATURE: &[&str] = &["extrude"];

pub fn step(v: &mut Value) -> crate::Result<()> {
    let Some(Value::Array(features)) = v.get_mut("features") else {
        return Ok(());
    };
    for feature in features {
        if feature.get("type").and_then(Value::as_str) != Some("extrude") {
            continue;
        }
        let Some(extent) = feature.get_mut("extent").and_then(Value::as_object_mut) else { continue };
        // The existing curved-level marker already includes cones.
        if extent.get("from").is_some_and(|p| !p.is_null()) && extent.get("from_curved_level") != Some(&Value::Bool(true)) {
            extent.insert("from_cone_level".into(), Value::Bool(true));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    #[test]
    fn saved_from_picks_without_an_earlier_curved_level_get_the_cone_marker() {
        let mut file = json!({"features": [
            {"type": "extrude", "extent": {"from": [1, 2, 3]}},
            {"type": "extrude", "extent": {"from": [1, 2, 3], "from_curved_level": true}},
            {"type": "extrude", "extent": {"from": null}},
            {"type": "extrude", "extent": {"to": [1, 2, 3]}},
            {"type": "revolve", "extent": {"from": [1, 2, 3]}}
        ]});
        super::step(&mut file).unwrap();
        let flags: Vec<_> = file["features"].as_array().unwrap().iter().map(|f| f["extent"]["from_cone_level"] == json!(true)).collect();
        assert_eq!(flags, [true, false, false, false, false]);
        let once = file.clone();
        super::step(&mut file).unwrap();
        assert_eq!(file, once);
    }
}
