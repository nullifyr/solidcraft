//! New first-angle ISO drawings and drawings explicitly set to ISO use a decimal comma.
//! Older drawings without their own profile keep their implicit decimal point until a standard
//! is chosen again. A paper change can also save this choice. The last release warns about
//! the newer drawing format, opens the drawing and preserves the flag it cannot read.
use serde_json::Value;

pub fn step(v: &mut Value) -> crate::Result<()> {
    let Some(drawing) = v.as_object_mut() else { return Ok(()) };
    if drawing.get("drafting_profile").is_some_and(|profile| !profile.is_null()) {
        return Ok(());
    }
    let standard = drawing.get("gdt_standard").and_then(Value::as_str);
    // The paper can imply ISO in either projection. A later projection change isn't a standard choice.
    if standard.is_none() || standard == Some("iso1101_2017_iso5459_2024") {
        drawing.insert("keep_iso_point".into(), Value::Bool(true));
    }
    Ok(())
}
