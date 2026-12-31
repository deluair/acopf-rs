//! Chronological hourly load shapes in fixed local standard time.
use chrono::NaiveDateTime;
use serde::Deserialize;

#[derive(Deserialize)]
#[serde(untagged)]
enum Demand {
    Number(f64),
    Text(String),
}

#[derive(Deserialize)]
struct Row {
    hour_idx: usize,
    lst_timestamp: String,
    demand_mw: Option<Demand>,
}

/// A complete hourly axis. Interior missing demand is interpolated explicitly.
pub struct Profile {
    pub timestamps: Vec<String>,
    pub demand_mw: Vec<f64>,
    pub interpolated: Vec<usize>,
}

impl Profile {
    /// Read a CSV with headers or a JSON array of hourly records.
    pub fn parse(text: &str) -> Result<Self, String> {
        let text = text.trim_start_matches('\u{feff}').trim();
        let rows: Vec<Row> = if text.starts_with('[') {
            serde_json::from_str(text).map_err(|e| e.to_string())?
        } else {
            csv::ReaderBuilder::new()
                .trim(csv::Trim::All)
                .from_reader(text.as_bytes())
                .deserialize()
                .collect::<Result<_, _>>()
                .map_err(|e| e.to_string())?
        };
        let mut timestamps = Vec::with_capacity(rows.len());
        let mut demand_mw = Vec::with_capacity(rows.len());
        let mut interpolated = Vec::new();
        let mut previous = None;
        for (i, row) in rows.into_iter().enumerate() {
            let time = NaiveDateTime::parse_from_str(&row.lst_timestamp, "%Y-%m-%d %H:%M")
                .map_err(|e| format!("hour {i}: {e}"))?;
            if row.hour_idx != i
                || previous
                    .is_some_and(|t| time.signed_duration_since(t) != chrono::Duration::hours(1))
            {
                return Err(format!("expected consecutive hourly records at index {i}"));
            }
            previous = Some(time);
            timestamps.push(row.lst_timestamp);
            let mw = match row.demand_mw {
                None => None,
                Some(Demand::Number(n)) if n.is_nan() => None,
                Some(Demand::Number(n)) => Some(n),
                Some(Demand::Text(s))
                    if ["", "na", "nan", "null"]
                        .iter()
                        .any(|k| s.trim().eq_ignore_ascii_case(k)) =>
                {
                    None
                }
                Some(Demand::Text(s)) => Some(
                    s.trim()
                        .parse::<f64>()
                        .map_err(|_| format!("bad demand at hour {i}"))?,
                ),
            };
            if let Some(value) = mw {
                if !value.is_finite() || value < 0. {
                    return Err(format!("invalid demand at hour {i}"));
                }
                if let Some(&last) = demand_mw.last() {
                    let start = demand_mw.len();
                    for k in start..i {
                        demand_mw.push(
                            last + (value - last)
                                * ((k - start + 1) as f64 / (i - start + 1) as f64),
                        );
                    }
                }
                demand_mw.push(value);
            } else if i == 0 {
                return Err("missing first demand".into());
            } else {
                interpolated.push(i);
            }
        }
        if demand_mw.len() != timestamps.len() || !demand_mw.iter().any(|&v| v > 0.) {
            return Err("missing last demand or no positive demand".into());
        }
        Ok(Self {
            timestamps,
            demand_mw,
            interpolated,
        })
    }

    pub fn peak_factors(&self) -> Vec<f64> {
        let peak = self.demand_mw.iter().copied().fold(0., f64::max);
        self.demand_mw.iter().map(|v| v / peak).collect()
    }
}
