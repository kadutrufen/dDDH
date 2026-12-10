use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

pub const EMBEDDED_GGDC3_MODEL_JSON: &str =
    include_str!("../assets/ggdc3_calibrated_n56.json");

#[derive(Clone, Debug, PartialEq)]
enum JsonValue {
    Null,
    Bool(bool),
    Number(f64),
    Text(String),
    Array(Vec<JsonValue>),
    Object(BTreeMap<String, JsonValue>),
}

impl JsonValue {
    fn as_object(&self) -> Option<&BTreeMap<String, JsonValue>> {
        match self {
            JsonValue::Object(object_map) => Some(object_map),
            _ => None,
        }
    }

    fn as_f64(&self) -> Option<f64> {
        match self {
            JsonValue::Number(numeric_value) if numeric_value.is_finite() => Some(*numeric_value),
            _ => None,
        }
    }

    fn as_str(&self) -> Option<&str> {
        match self {
            JsonValue::Text(text_value) => Some(text_value.as_str()),
            _ => None,
        }
    }
}

struct JsonParser<'input> {
    input_bytes: &'input [u8],
    cursor_index: usize,
}

impl<'input> JsonParser<'input> {
    fn new(raw_json: &'input str) -> Self {
        Self {
            input_bytes: raw_json.as_bytes(),
            cursor_index: 0,
        }
    }

    fn skip_whitespace(&mut self) {
        while self.cursor_index < self.input_bytes.len() {
            match self.input_bytes[self.cursor_index] {
                b' ' | b'\n' | b'\r' | b'\t' => self.cursor_index += 1,
                _ => break,
            }
        }
    }

    fn peek_byte(&mut self) -> Option<u8> {
        self.skip_whitespace();
        self.input_bytes.get(self.cursor_index).copied()
    }

    fn parse_root(&mut self) -> Result<JsonValue, String> {
        let parsed_value = self.parse_value()?;
        self.skip_whitespace();
        if self.cursor_index != self.input_bytes.len() {
            return Err(format!(
                "Trailing JSON data at byte offset {}",
                self.cursor_index
            ));
        }
        Ok(parsed_value)
    }

    fn parse_value(&mut self) -> Result<JsonValue, String> {
        let next_byte = self
            .peek_byte()
            .ok_or_else(|| "Unexpected end of JSON input".to_string())?;
        match next_byte {
            b'{' => self.parse_object(),
            b'[' => self.parse_array(),
            b'"' => self.parse_string().map(JsonValue::Text),
            b't' => {
                self.expect_literal(b"true")?;
                Ok(JsonValue::Bool(true))
            }
            b'f' => {
                self.expect_literal(b"false")?;
                Ok(JsonValue::Bool(false))
            }
            b'n' => {
                self.expect_literal(b"null")?;
                Ok(JsonValue::Null)
            }
            b'-' | b'0'..=b'9' => self.parse_number().map(JsonValue::Number),
            other_byte => Err(format!(
                "Unexpected JSON character '{}' at offset {}",
                other_byte as char, self.cursor_index
            )),
        }
    }

    fn expect_literal(&mut self, literal_bytes: &[u8]) -> Result<(), String> {
        if self.input_bytes[self.cursor_index..].starts_with(literal_bytes) {
            self.cursor_index += literal_bytes.len();
            Ok(())
        } else {
            Err(format!(
                "Invalid JSON literal at byte offset {}",
                self.cursor_index
            ))
        }
    }

    fn parse_string(&mut self) -> Result<String, String> {
        if self.input_bytes.get(self.cursor_index).copied() != Some(b'"') {
            return Err(format!(
                "Expected opening quote at offset {}",
                self.cursor_index
            ));
        }
        self.cursor_index += 1;
        let mut decoded_bytes: Vec<u8> = Vec::new();
        while self.cursor_index < self.input_bytes.len() {
            let current_byte = self.input_bytes[self.cursor_index];
            self.cursor_index += 1;
            if current_byte == b'"' {
                return String::from_utf8(decoded_bytes).map_err(|utf8_error| {
                    format!("Invalid UTF-8 sequence in JSON string: {}", utf8_error)
                });
            }
            if current_byte == b'\\' {
                let escape_byte = *self
                    .input_bytes
                    .get(self.cursor_index)
                    .ok_or_else(|| "Unterminated JSON escape sequence".to_string())?;
                self.cursor_index += 1;
                match escape_byte {
                    b'"' => decoded_bytes.push(b'"'),
                    b'\\' => decoded_bytes.push(b'\\'),
                    b'/' => decoded_bytes.push(b'/'),
                    b'b' => decoded_bytes.push(0x08),
                    b'f' => decoded_bytes.push(0x0c),
                    b'n' => decoded_bytes.push(b'\n'),
                    b'r' => decoded_bytes.push(b'\r'),
                    b't' => decoded_bytes.push(b'\t'),
                    b'u' => {
                        if self.cursor_index + 4 > self.input_bytes.len() {
                            return Err("Incomplete \\uXXXX escape in JSON string".to_string());
                        }
                        let hex_slice = std::str::from_utf8(
                            &self.input_bytes[self.cursor_index..self.cursor_index + 4],
                        )
                        .map_err(|utf8_error| format!("Invalid unicode escape: {}", utf8_error))?;
                        let code_unit = u32::from_str_radix(hex_slice, 16)
                            .map_err(|hex_error| format!("Invalid hex escape: {}", hex_error))?;
                        self.cursor_index += 4;
                        let decoded_char = char::from_u32(code_unit).ok_or_else(|| {
                            format!("Unsupported unicode code point {:x}", code_unit)
                        })?;
                        let mut char_buffer = [0u8; 4];
                        decoded_bytes
                            .extend_from_slice(decoded_char.encode_utf8(&mut char_buffer).as_bytes());
                    }
                    unknown_escape => {
                        return Err(format!(
                            "Unsupported JSON escape '\\{}' at offset {}",
                            unknown_escape as char, self.cursor_index
                        ));
                    }
                }
            } else {
                decoded_bytes.push(current_byte);
            }
        }
        Err("Unterminated JSON string literal".to_string())
    }

    fn parse_number(&mut self) -> Result<f64, String> {
        let start_offset = self.cursor_index;
        while self.cursor_index < self.input_bytes.len() {
            match self.input_bytes[self.cursor_index] {
                b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9' => self.cursor_index += 1,
                _ => break,
            }
        }
        let number_text = std::str::from_utf8(&self.input_bytes[start_offset..self.cursor_index])
            .map_err(|utf8_error| format!("Invalid UTF-8 in JSON number: {}", utf8_error))?;
        number_text
            .parse::<f64>()
            .map_err(|parse_error| format!("Invalid JSON number '{}': {}", number_text, parse_error))
    }

    fn parse_array(&mut self) -> Result<JsonValue, String> {
        self.cursor_index += 1;
        let mut array_items = Vec::new();
        if self.peek_byte() == Some(b']') {
            self.cursor_index += 1;
            return Ok(JsonValue::Array(array_items));
        }
        loop {
            let item_value = self.parse_value()?;
            array_items.push(item_value);
            match self.peek_byte() {
                Some(b',') => self.cursor_index += 1,
                Some(b']') => {
                    self.cursor_index += 1;
                    break;
                }
                other_token => {
                    return Err(format!(
                        "Expected ',' or ']' in JSON array, found {:?} at offset {}",
                        other_token.map(|byte_val| byte_val as char),
                        self.cursor_index
                    ));
                }
            }
        }
        Ok(JsonValue::Array(array_items))
    }

    fn parse_object(&mut self) -> Result<JsonValue, String> {
        self.cursor_index += 1;
        let mut object_entries = BTreeMap::new();
        if self.peek_byte() == Some(b'}') {
            self.cursor_index += 1;
            return Ok(JsonValue::Object(object_entries));
        }
        loop {
            self.skip_whitespace();
            let entry_key = self.parse_string()?;
            match self.peek_byte() {
                Some(b':') => self.cursor_index += 1,
                _ => {
                    return Err(format!(
                        "Expected ':' after key '{}' at offset {}",
                        entry_key, self.cursor_index
                    ));
                }
            }
            let entry_value = self.parse_value()?;
            object_entries.insert(entry_key, entry_value);
            match self.peek_byte() {
                Some(b',') => self.cursor_index += 1,
                Some(b'}') => {
                    self.cursor_index += 1;
                    break;
                }
                other_token => {
                    return Err(format!(
                        "Expected ',' or '}}' in JSON object, found {:?} at offset {}",
                        other_token.map(|byte_val| byte_val as char),
                        self.cursor_index
                    ));
                }
            }
        }
        Ok(JsonValue::Object(object_entries))
    }
}

#[derive(Clone, Debug)]
pub struct ConfidenceEnvelope {
    pub coeff_v0: f64,
    pub coeff_v1: f64,
    pub coeff_v2: f64,
}

#[derive(Clone, Debug)]
pub struct FormulaCalibration {
    pub transform_mode: String,
    pub intercept: f64,
    pub slope: f64,
    pub ci_envelope: Option<ConfidenceEnvelope>,
}

#[derive(Clone, Debug)]
pub struct CalibrationModel {
    pub calibration_status: String,
    #[cfg_attr(not(test), allow(dead_code))]
    pub default_transform_mode: String,
    pub log_epsilon: f64,
    #[cfg_attr(not(test), allow(dead_code))]
    pub expected_trim_mode: Option<String>,
    pub formula_one: Option<FormulaCalibration>,
    pub formula_two: Option<FormulaCalibration>,
    pub formula_three: Option<FormulaCalibration>,
    pub prob70_formula_one: Option<FormulaCalibration>,
    pub prob70_formula_two: Option<FormulaCalibration>,
    pub prob70_formula_three: Option<FormulaCalibration>,
}

#[derive(Clone, Debug)]
pub struct CalibratedRowMetrics {
    pub dddh_f1_pct: Option<f64>,
    pub dddh_f1_ci_low: Option<f64>,
    pub dddh_f1_ci_high: Option<f64>,
    pub prob_dddh_ge_70_f1: Option<f64>,
    pub dddh_f2_pct: Option<f64>,
    pub dddh_f2_ci_low: Option<f64>,
    pub dddh_f2_ci_high: Option<f64>,
    pub prob_dddh_ge_70_f2: Option<f64>,
    pub dddh_f3_pct: Option<f64>,
    pub dddh_f3_ci_low: Option<f64>,
    pub dddh_f3_ci_high: Option<f64>,
    pub prob_dddh_ge_70_f3: Option<f64>,
    pub species_same_70: Option<bool>,
    pub subspecies_same_79: Option<bool>,
    pub borderline_70_flag: Option<bool>,
    pub delta_gc_gt1pct_flag: bool,
    pub low_cov_d4_unreliable_flag: bool,
    pub skani_high_ani_low_af_flag: bool,
    pub calibration_status: String,
}

fn parse_formula_entry(
    formula_object: &BTreeMap<String, JsonValue>,
    default_transform_mode: &str,
    formula_label: &str,
) -> Result<FormulaCalibration, String> {
    let transform_mode = formula_object
        .get("transform_mode")
        .and_then(|field_value| field_value.as_str())
        .unwrap_or(default_transform_mode)
        .to_string();

    let coeff_map = formula_object
        .get("coefficients")
        .and_then(|field_value| field_value.as_object())
        .ok_or_else(|| format!("Calibration formula '{}' missing 'coefficients'", formula_label))?;

    let intercept = coeff_map
        .get("(Intercept)")
        .and_then(|field_value| field_value.as_f64())
        .ok_or_else(|| format!("Calibration formula '{}' missing '(Intercept)'", formula_label))?;

    let slope = coeff_map
        .get("predictor_distance")
        .and_then(|field_value| field_value.as_f64())
        .ok_or_else(|| {
            format!(
                "Calibration formula '{}' missing 'predictor_distance'",
                formula_label
            )
        })?;

    let ci_envelope = match formula_object.get("ci_envelope") {
        Some(JsonValue::Object(envelope_map)) => {
            let coeff_v0 = envelope_map
                .get("coeff_v0")
                .and_then(|field_value| field_value.as_f64());
            let coeff_v1 = envelope_map
                .get("coeff_v1")
                .and_then(|field_value| field_value.as_f64());
            let coeff_v2 = envelope_map
                .get("coeff_v2")
                .and_then(|field_value| field_value.as_f64());
            match (coeff_v0, coeff_v1, coeff_v2) {
                (Some(weight_zero), Some(weight_one), Some(weight_two)) => {
                    Some(ConfidenceEnvelope {
                        coeff_v0: weight_zero,
                        coeff_v1: weight_one,
                        coeff_v2: weight_two,
                    })
                }
                _ => None,
            }
        }
        _ => None,
    };

    Ok(FormulaCalibration {
        transform_mode,
        intercept,
        slope,
        ci_envelope,
    })
}

fn parse_optional_formula(
    parent_map: &BTreeMap<String, JsonValue>,
    formula_key: &str,
    default_transform_mode: &str,
) -> Result<Option<FormulaCalibration>, String> {
    match parent_map.get(formula_key) {
        None | Some(JsonValue::Null) => Ok(None),
        Some(JsonValue::Object(formula_map)) => Ok(Some(parse_formula_entry(
            formula_map,
            default_transform_mode,
            formula_key,
        )?)),
        Some(_) => Err(format!(
            "Calibration entry '{}' must be a JSON object or null",
            formula_key
        )),
    }
}

fn evaluate_logistic_percent(linear_eta: f64) -> f64 {
    if linear_eta >= 0.0 {
        100.0 / (1.0 + (-linear_eta).exp())
    } else {
        let positive_exp = linear_eta.exp();
        100.0 * positive_exp / (1.0 + positive_exp)
    }
}

fn predict_formula_with_ci(
    formula_params: Option<&FormulaCalibration>,
    distance_opt: Option<f64>,
    is_prefiltered_row: bool,
    log_epsilon: f64,
) -> (Option<f64>, Option<f64>, Option<f64>) {
    if is_prefiltered_row {
        return (None, None, None);
    }
    let Some(calibration_spec) = formula_params else {
        return (None, None, None);
    };
    let Some(raw_distance) = distance_opt else {
        return (None, None, None);
    };
    if !raw_distance.is_finite() {
        return (None, None, None);
    }
    if raw_distance <= 0.0 {
        return (Some(100.0), Some(100.0), Some(100.0));
    }
    if raw_distance >= 1.0 {
        return (Some(0.0), Some(0.0), Some(0.0));
    }

    let predictor_value = if calibration_spec.transform_mode == "log" {
        raw_distance.max(log_epsilon).ln()
    } else {
        raw_distance
    };
    let linear_eta = calibration_spec.intercept + calibration_spec.slope * predictor_value;
    let point_estimate = evaluate_logistic_percent(linear_eta);

    if let Some(envelope_spec) = &calibration_spec.ci_envelope {
        let predicted_variance = envelope_spec.coeff_v0
            + envelope_spec.coeff_v1 * predictor_value
            + envelope_spec.coeff_v2 * predictor_value * predictor_value;
        let half_width_eta = predicted_variance.max(1e-8).sqrt();
        let ci_low_pct = evaluate_logistic_percent(linear_eta - half_width_eta);
        let ci_high_pct = evaluate_logistic_percent(linear_eta + half_width_eta);
        (Some(point_estimate), Some(ci_low_pct), Some(ci_high_pct))
    } else {
        (
            Some(point_estimate),
            Some(point_estimate),
            Some(point_estimate),
        )
    }
}

fn predict_probability_ge_70(
    formula_params: Option<&FormulaCalibration>,
    distance_opt: Option<f64>,
    is_prefiltered_row: bool,
    log_epsilon: f64,
) -> Option<f64> {
    if is_prefiltered_row {
        return None;
    }
    let calibration_spec = formula_params?;
    let raw_distance = distance_opt?;
    if !raw_distance.is_finite() {
        return None;
    }
    if raw_distance <= 0.0 {
        return Some(100.0);
    }
    if raw_distance >= 1.0 {
        return Some(0.0);
    }
    let predictor_value = if calibration_spec.transform_mode == "log" {
        raw_distance.max(log_epsilon).ln()
    } else {
        raw_distance
    };
    let linear_eta = calibration_spec.intercept + calibration_spec.slope * predictor_value;
    Some(evaluate_logistic_percent(linear_eta))
}

impl CalibrationModel {
    pub fn load_embedded() -> Result<Self, String> {
        Self::parse_from_json_str(EMBEDDED_GGDC3_MODEL_JSON)
    }

    pub fn load_from_json_path(model_json_path: &Path) -> Result<Self, String> {
        let json_text = fs::read_to_string(model_json_path).map_err(|io_error| {
            format!(
                "Failed reading calibration JSON {}: {}",
                model_json_path.display(),
                io_error
            )
        })?;
        Self::parse_from_json_str(&json_text)
    }

    pub fn parse_from_json_str(raw_json: &str) -> Result<Self, String> {
        let mut json_parser = JsonParser::new(raw_json);
        let root_value = json_parser.parse_root()?;
        let root_map = root_value
            .as_object()
            .ok_or_else(|| "Calibration JSON root must be a JSON object".to_string())?;

        let calibration_status = root_map
            .get("calibration_status")
            .and_then(|field_value| field_value.as_str())
            .unwrap_or("CUSTOM_JSON_CALIBRATION")
            .to_string();

        let default_transform_mode = root_map
            .get("transform_mode")
            .and_then(|field_value| field_value.as_str())
            .unwrap_or("log")
            .to_string();

        let log_epsilon = root_map
            .get("log_epsilon")
            .and_then(|field_value| field_value.as_f64())
            .unwrap_or(1e-6);

        let expected_trim_mode = root_map
            .get("aligner_provenance")
            .and_then(|field_value| field_value.as_object())
            .and_then(|provenance_map| provenance_map.get("trim_mode"))
            .and_then(|field_value| field_value.as_str())
            .map(|trim_text| trim_text.to_string());

        let formulas_map = root_map
            .get("formulas")
            .and_then(|field_value| field_value.as_object())
            .ok_or_else(|| "Calibration JSON missing 'formulas' object".to_string())?;

        let formula_one =
            parse_optional_formula(formulas_map, "formula_one", &default_transform_mode)?;
        let formula_two =
            parse_optional_formula(formulas_map, "formula_two", &default_transform_mode)?;
        let formula_three =
            parse_optional_formula(formulas_map, "formula_three", &default_transform_mode)?;

        let mut prob70_formula_one = None;
        let mut prob70_formula_two = None;
        let mut prob70_formula_three = None;

        if let Some(prob70_map) = root_map
            .get("prob70_formulas")
            .and_then(|field_value| field_value.as_object())
        {
            prob70_formula_one = parse_optional_formula(prob70_map, "formula_one", "linear")?;
            prob70_formula_two = parse_optional_formula(prob70_map, "formula_two", "linear")?;
            prob70_formula_three = parse_optional_formula(prob70_map, "formula_three", "linear")?;
        }
        if prob70_formula_two.is_none() {
            prob70_formula_two =
                parse_optional_formula(root_map, "prob70_formula_two", "linear")?;
        }

        if formula_two.is_none() {
            return Err("Calibration JSON missing formulas.formula_two".to_string());
        }

        Ok(Self {
            calibration_status,
            default_transform_mode,
            log_epsilon,
            expected_trim_mode,
            formula_one,
            formula_two,
            formula_three,
            prob70_formula_one,
            prob70_formula_two,
            prob70_formula_three,
        })
    }

    pub fn calibrate_pair_row(
        &self,
        row_status: &str,
        distance_d0: Option<f64>,
        distance_d4: Option<f64>,
        distance_d6: Option<f64>,
        delta_gc: f64,
        qc_flags: &str,
    ) -> CalibratedRowMetrics {
        let is_prefiltered_row = row_status.starts_with("PREFILTERED_");

        let (dddh_f1_pct, dddh_f1_ci_low, dddh_f1_ci_high) = predict_formula_with_ci(
            self.formula_one.as_ref(),
            distance_d0,
            is_prefiltered_row,
            self.log_epsilon,
        );
        let (dddh_f2_pct, dddh_f2_ci_low, dddh_f2_ci_high) = predict_formula_with_ci(
            self.formula_two.as_ref(),
            distance_d4,
            is_prefiltered_row,
            self.log_epsilon,
        );
        let (dddh_f3_pct, dddh_f3_ci_low, dddh_f3_ci_high) = predict_formula_with_ci(
            self.formula_three.as_ref(),
            distance_d6,
            is_prefiltered_row,
            self.log_epsilon,
        );

        let prob_dddh_ge_70_f1 = predict_probability_ge_70(
            self.prob70_formula_one.as_ref(),
            distance_d0,
            is_prefiltered_row,
            self.log_epsilon,
        );
        let prob_dddh_ge_70_f2 = predict_probability_ge_70(
            self.prob70_formula_two.as_ref(),
            distance_d4,
            is_prefiltered_row,
            self.log_epsilon,
        );
        let prob_dddh_ge_70_f3 = predict_probability_ge_70(
            self.prob70_formula_three.as_ref(),
            distance_d6,
            is_prefiltered_row,
            self.log_epsilon,
        );

        let species_same_70 = dddh_f2_pct.map(|estimate_pct| estimate_pct >= 70.0);
        let subspecies_same_79 = dddh_f2_pct.map(|estimate_pct| estimate_pct >= 79.0);
        let borderline_70_flag = match (dddh_f2_ci_low, dddh_f2_ci_high) {
            (Some(ci_low_pct), Some(ci_high_pct)) => Some(ci_low_pct < 70.0 && ci_high_pct >= 70.0),
            _ => None,
        };

        let delta_gc_gt1pct_flag = delta_gc > 1.0;
        let low_cov_d4_unreliable_flag = qc_flags.contains("LOW_COVERAGE_D4_UNRELIABLE");
        let skani_high_ani_low_af_flag = qc_flags.contains("SKANI_HIGH_ANI_LOW_AF");

        let calibration_status = if is_prefiltered_row {
            row_status.to_string()
        } else if dddh_f2_pct.is_some() {
            self.calibration_status.clone()
        } else {
            "PREFILTERED_NA".to_string()
        };

        CalibratedRowMetrics {
            dddh_f1_pct,
            dddh_f1_ci_low,
            dddh_f1_ci_high,
            prob_dddh_ge_70_f1,
            dddh_f2_pct,
            dddh_f2_ci_low,
            dddh_f2_ci_high,
            prob_dddh_ge_70_f2,
            dddh_f3_pct,
            dddh_f3_ci_low,
            dddh_f3_ci_high,
            prob_dddh_ge_70_f3,
            species_same_70,
            subspecies_same_79,
            borderline_70_flag,
            delta_gc_gt1pct_flag,
            low_cov_d4_unreliable_flag,
            skani_high_ani_low_af_flag,
            calibration_status,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn test_embedded_model_parses_cleanly() {
        let model = CalibrationModel::load_embedded().expect("embedded GGDC3 JSON should parse");
        assert_eq!(model.calibration_status, "GGDC3_VALIDATED_N56");
        assert_eq!(model.default_transform_mode, "log");
        assert_eq!(
            model.expected_trim_mode.as_deref(),
            Some("btop_query_only")
        );
        assert!(model.formula_one.is_some());
        assert!(model.formula_two.is_some());
        assert!(model.formula_three.is_some());
        assert!(model.prob70_formula_one.is_some());
        assert!(model.prob70_formula_two.is_some());
        assert!(model.prob70_formula_three.is_some());
    }

    #[test]
    fn test_boundary_physics_zero_and_one() {
        let model = CalibrationModel::load_embedded().unwrap();
        let identical_row =
            model.calibrate_pair_row("OK", Some(0.0), Some(0.0), Some(0.0), 0.0, "NONE");
        assert_eq!(identical_row.dddh_f2_pct, Some(100.0));
        assert_eq!(identical_row.dddh_f2_ci_low, Some(100.0));
        assert_eq!(identical_row.dddh_f2_ci_high, Some(100.0));
        assert_eq!(identical_row.prob_dddh_ge_70_f2, Some(100.0));
        assert_eq!(identical_row.species_same_70, Some(true));
        assert_eq!(identical_row.subspecies_same_79, Some(true));
        assert_eq!(identical_row.borderline_70_flag, Some(false));
        assert_eq!(identical_row.calibration_status, "GGDC3_VALIDATED_N56");

        let zero_identity_row =
            model.calibrate_pair_row("OK", Some(1.0), Some(1.0), Some(1.0), 1.5, "DELTA_GC_GT_1PCT");
        assert_eq!(zero_identity_row.dddh_f2_pct, Some(0.0));
        assert_eq!(zero_identity_row.dddh_f2_ci_low, Some(0.0));
        assert_eq!(zero_identity_row.dddh_f2_ci_high, Some(0.0));
        assert_eq!(zero_identity_row.prob_dddh_ge_70_f2, Some(0.0));
        assert_eq!(zero_identity_row.species_same_70, Some(false));
        assert!(zero_identity_row.delta_gc_gt1pct_flag);
    }

    #[test]
    fn test_prefiltered_and_species_boundary_flags() {
        let model = CalibrationModel::load_embedded().unwrap();
        let prefiltered_row = model.calibrate_pair_row(
            "PREFILTERED_BELOW_AF_CUTOFF",
            None,
            None,
            None,
            2.49,
            "DELTA_GC_GT_1PCT;SKANI_HIGH_ANI_LOW_AF",
        );
        assert_eq!(prefiltered_row.dddh_f2_pct, None);
        assert_eq!(prefiltered_row.prob_dddh_ge_70_f2, None);
        assert_eq!(prefiltered_row.species_same_70, None);
        assert!(prefiltered_row.delta_gc_gt1pct_flag);
        assert!(prefiltered_row.skani_high_ani_low_af_flag);
        assert!(!prefiltered_row.low_cov_d4_unreliable_flag);
        assert_eq!(
            prefiltered_row.calibration_status,
            "PREFILTERED_BELOW_AF_CUTOFF"
        );

        let cliff_row = model.calibrate_pair_row(
            "OK",
            Some(0.20),
            Some(0.0364),
            Some(0.22),
            0.30,
            "LOW_COVERAGE_D4_UNRELIABLE",
        );
        let cliff_estimate = cliff_row.dddh_f2_pct.unwrap();
        let cliff_ci_low = cliff_row.dddh_f2_ci_low.unwrap();
        let cliff_ci_high = cliff_row.dddh_f2_ci_high.unwrap();
        assert!((cliff_estimate - 70.0).abs() < 0.5);
        assert!(cliff_ci_low < 70.0 && cliff_ci_high >= 70.0);
        assert_eq!(cliff_row.borderline_70_flag, Some(true));
        assert!(cliff_row.low_cov_d4_unreliable_flag);
    }

    #[test]
    fn test_external_calibrate_json_loading() {
        let custom_json = r#"{
          "calibration_status": "CUSTOM_UNIT_MODEL",
          "transform_mode": "log",
          "log_epsilon": 1e-6,
          "formulas": {
            "formula_one": { "transform_mode": "log", "coefficients": { "(Intercept)": -2.0, "predictor_distance": -1.5 } },
            "formula_two": {
              "transform_mode": "log",
              "coefficients": { "(Intercept)": -3.26, "predictor_distance": -1.24 },
              "ci_envelope": { "coeff_v0": 0.05, "coeff_v1": 0.04, "coeff_v2": 0.01 }
            },
            "formula_three": null
          },
          "prob70_formulas": {
            "formula_two": { "transform_mode": "linear", "coefficients": { "(Intercept)": 4.0, "predictor_distance": -76.0 } }
          }
        }"#;
        let nonce_nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let temp_path =
            std::env::temp_dir().join(format!("dddh_calibration_test_{}.json", nonce_nanos));
        fs::write(&temp_path, custom_json).unwrap();
        let loaded_model = CalibrationModel::load_from_json_path(&temp_path).unwrap();
        let _ = fs::remove_file(&temp_path);

        assert_eq!(loaded_model.calibration_status, "CUSTOM_UNIT_MODEL");
        assert!(loaded_model.formula_three.is_none());
        let predicted =
            loaded_model.calibrate_pair_row("OK", Some(0.1), Some(0.05), Some(0.1), 0.1, "NONE");
        assert!(predicted.dddh_f2_pct.is_some());
        assert_eq!(predicted.dddh_f3_pct, None);
        assert_eq!(predicted.calibration_status, "CUSTOM_UNIT_MODEL");
    }
}
