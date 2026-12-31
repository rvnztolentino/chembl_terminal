//! Small helpers with no dependencies of their own.

use std::borrow::Cow;
use std::time::{SystemTime, UNIX_EPOCH};

/// Seconds since the Unix epoch, clamped at 0 for clocks set before 1970.
pub fn now_unix() -> i64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0)
}

/// Format a Unix timestamp as `YYYY-MM-DD HH:MM:SS UTC`.
///
/// Written out by hand so the program needs no date-time dependency.
pub fn format_utc(timestamp: i64) -> String {
    let days = timestamp.div_euclid(86_400);
    let secs_of_day = timestamp.rem_euclid(86_400);
    let (year, month, day) = civil_from_days(days);
    let (hour, minute, second) = (
        secs_of_day / 3600,
        (secs_of_day % 3600) / 60,
        secs_of_day % 60,
    );
    format!("{year:04}-{month:02}-{day:02} {hour:02}:{minute:02}:{second:02} UTC")
}

/// Human-readable age, e.g. `3 days 4 h ago`.
pub fn format_age(seconds: i64) -> String {
    if seconds < 0 {
        return "in the future (check the system clock)".to_string();
    }
    let days = seconds / 86_400;
    let hours = (seconds % 86_400) / 3600;
    let minutes = (seconds % 3600) / 60;
    if days > 0 {
        format!("{days} day(s) {hours} h ago")
    } else if hours > 0 {
        format!("{hours} h {minutes} min ago")
    } else if minutes > 0 {
        format!("{minutes} min ago")
    } else {
        format!("{seconds} s ago")
    }
}

/// Howard Hinnant's `civil_from_days`: days since 1970-01-01 to (y, m, d).
fn civil_from_days(days: i64) -> (i64, u32, u32) {
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = (doy - (153 * mp + 2) / 5 + 1) as u32;
    let m = if mp < 10 { mp + 3 } else { mp - 9 } as u32;
    (if m <= 2 { y + 1 } else { y }, m, d)
}

/// Parse a duration such as `30m`, `12h`, `7d`, or a bare number of hours.
pub fn parse_duration(input: &str) -> Result<std::time::Duration, String> {
    let trimmed = input.trim().to_ascii_lowercase();
    if trimmed.is_empty() {
        return Err("empty duration".to_string());
    }
    let (digits, unit_secs) = match trimmed.chars().last() {
        Some('s') => (&trimmed[..trimmed.len() - 1], 1u64),
        Some('m') => (&trimmed[..trimmed.len() - 1], 60),
        Some('h') => (&trimmed[..trimmed.len() - 1], 3_600),
        Some('d') => (&trimmed[..trimmed.len() - 1], 86_400),
        Some('w') => (&trimmed[..trimmed.len() - 1], 604_800),
        _ => (trimmed.as_str(), 3_600),
    };
    let amount: u64 = digits
        .trim()
        .parse()
        .map_err(|_| format!("`{input}` is not a duration such as 30m, 12h or 7d"))?;
    Ok(std::time::Duration::from_secs(
        amount.saturating_mul(unit_secs),
    ))
}

/// Text from outside, safe to print on one line of a terminal: a control
/// character could move the cursor, change the title or start a new line.
/// Each becomes `\u{fffd}`, so it is seen and the width stays the same.
pub fn printable(text: &str) -> Cow<'_, str> {
    if text.contains(char::is_control) {
        Cow::Owned(text.replace(char::is_control, "\u{fffd}"))
    } else {
        Cow::Borrowed(text)
    }
}

/// Truncate to `width` display columns, ending with `…` when cut.
pub fn truncate(text: &str, width: usize) -> String {
    if text.chars().count() <= width {
        return text.to_string();
    }
    if width == 0 {
        return String::new();
    }
    let kept: String = text.chars().take(width.saturating_sub(1)).collect();
    format!("{kept}…")
}

/// Shorten by cutting the middle: ChEMBL target names often differ only at
/// the end, as in "Adenosine receptor A1" and "Adenosine receptor A2a".
pub fn truncate_middle(text: &str, width: usize) -> String {
    let length = text.chars().count();
    if length <= width {
        return text.to_string();
    }
    if width < 5 {
        return truncate(text, width);
    }
    let tail = (width - 1) / 2;
    let head = width - 1 - tail;
    let start: String = text.chars().take(head).collect();
    let end: String = text.chars().skip(length - tail).collect();
    format!("{start}…{end}")
}

/// Format a value with enough significant digits to stay honest about
/// magnitude, without pretending to precision ChEMBL did not report.
pub fn format_value(value: f64) -> String {
    if !value.is_finite() {
        return "n/a".to_string();
    }
    let magnitude = value.abs();
    if magnitude == 0.0 {
        "0".to_string()
    } else if magnitude >= 1_000_000.0 || magnitude < 0.001 {
        format!("{value:.3e}")
    } else if magnitude >= 100.0 {
        format!("{value:.0}")
    } else if magnitude >= 10.0 {
        format!("{value:.1}")
    } else if magnitude >= 1.0 {
        format!("{value:.2}")
    } else {
        format!("{value:.3}")
    }
}

/// Format a calculated property: up to two decimals, trailing zeros trimmed.
///
/// Molecular weights and logP values are reported by ChEMBL to two decimals,
/// and rounding them to whole numbers would throw away precision it gave.
pub fn format_property(value: f64) -> String {
    if !value.is_finite() {
        return "n/a".to_string();
    }
    let rendered = format!("{value:.2}");
    let trimmed = rendered.trim_end_matches('0').trim_end_matches('.');
    if trimmed.is_empty() || trimmed == "-" {
        "0".to_string()
    } else {
        trimmed.to_string()
    }
}

/// A measurement type for display: ChEMBL's spelling of the common ones, and
/// any other exactly as it is, so a typo can be seen.
pub fn canonical_activity_type(raw: &str) -> String {
    chembl_api::canonical_standard_type(raw).to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn utc_formatting_matches_known_instants() {
        assert_eq!(format_utc(0), "1970-01-01 00:00:00 UTC");
        assert_eq!(format_utc(1_000_000_000), "2001-09-09 01:46:40 UTC");
        assert_eq!(format_utc(1_798_545_600), "2026-12-29 12:00:00 UTC");
        // Leap days, in both a leap year and a century leap year.
        assert_eq!(format_utc(1_709_251_199), "2024-02-29 23:59:59 UTC");
        assert_eq!(format_utc(951_782_400), "2000-02-29 00:00:00 UTC");
    }

    #[test]
    fn durations_parse_with_and_without_units() {
        assert_eq!(parse_duration("30m").expect("parse").as_secs(), 1_800);
        assert_eq!(parse_duration("12h").expect("parse").as_secs(), 43_200);
        assert_eq!(parse_duration("7d").expect("parse").as_secs(), 604_800);
        assert_eq!(parse_duration("24").expect("parse").as_secs(), 86_400);
        assert!(parse_duration("soon").is_err());
        assert!(parse_duration("").is_err());
    }

    #[test]
    fn values_keep_their_magnitude() {
        assert_eq!(format_value(40.0), "40.0");
        assert_eq!(format_value(110.0), "110");
        assert_eq!(format_value(1.5), "1.50");
        assert_eq!(format_value(0.004), "0.004");
        assert_eq!(format_value(1.0e9), "1.000e9");
    }

    #[test]
    fn properties_keep_the_precision_chembl_reported() {
        assert_eq!(format_property(493.62), "493.62");
        assert_eq!(format_property(4.59), "4.59");
        assert_eq!(format_property(86.28), "86.28");
        assert_eq!(format_property(100.0), "100");
        assert_eq!(format_property(0.0), "0");
    }

    #[test]
    fn measurement_types_are_printed_the_way_chembl_spells_them() {
        assert_eq!(canonical_activity_type("KI"), "Ki");
        assert_eq!(canonical_activity_type("KD"), "Kd");
        assert_eq!(canonical_activity_type("IC50"), "IC50");
        assert_eq!(canonical_activity_type("ec50"), "EC50");
        assert_eq!(canonical_activity_type("potency"), "Potency");
        assert_eq!(
            canonical_activity_type("ratio"),
            "ratio",
            "a typo stays visible"
        );
    }

    #[test]
    fn truncation_marks_what_it_cut() {
        assert_eq!(truncate("short", 10), "short");
        assert_eq!(truncate("abcdefgh", 4), "abc…");
    }
}
