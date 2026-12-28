//! Plain-text layout: numbers, clipped cells, tables and the size limit on
//! one Leaf snapshot.

/// Leaf takes 64 KiB for each JSON line. This leaves room for the wrapper.
pub const LIMIT: usize = 64 * 1024 - 256;

/// The longest value shown in full in the `raw` and `detail` views.
pub const LONG: usize = 3000;

/// How many bytes the text takes inside a JSON string.
pub fn encoded(text: &str) -> usize {
    text.chars()
        .map(|c| match c {
            '"' | '\\' | '\n' | '\t' => 2,
            c if c.is_control() => 6,
            c => c.len_utf8(),
        })
        .sum()
}

/// Replaces control characters, which Leaf rejects.
pub fn clean(text: &str) -> String {
    text.chars()
        .map(|c| {
            if c.is_control() && c != '\n' && c != '\t' {
                '·'
            } else {
                c
            }
        })
        .collect()
}

pub fn clip(text: &str, width: usize) -> String {
    if text.chars().count() <= width {
        return text.to_owned();
    }
    let mut out: String = text.chars().take(width.saturating_sub(1)).collect();
    out.push('…');
    out
}

/// Clips a long value and says how much is missing.
pub fn long(text: &str) -> String {
    let count = text.chars().count();
    if count <= LONG {
        return text.to_owned();
    }
    let kept: String = text.chars().take(LONG).collect();
    format!(
        "{kept}… ({} more characters)",
        commas((count - LONG) as u64)
    )
}

pub fn commas(n: u64) -> String {
    let digits = n.to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// `1 read`, `2 reads`.
pub fn count(n: u64, noun: &str) -> String {
    format!("{} {noun}{}", commas(n), if n == 1 { "" } else { "s" })
}

pub fn percent(part: u64, whole: u64) -> String {
    if whole == 0 {
        return "-".into();
    }
    format!("{:.1}%", part as f64 / whole as f64 * 100.0)
}

pub fn bytes(n: u64) -> String {
    let mut value = n as f64;
    for unit in ["B", "KiB", "MiB", "GiB"] {
        if value < 1024.0 {
            return if unit == "B" {
                format!("{n} B")
            } else {
                format!("{value:.1} {unit}")
            };
        }
        value /= 1024.0;
    }
    format!("{value:.1} TiB")
}

/// Quality scores as blocks, one step for every 5 points.
pub fn blocks(scores: impl IntoIterator<Item = u8>) -> String {
    const STEPS: [char; 8] = ['▁', '▂', '▃', '▄', '▅', '▆', '▇', '█'];
    scores
        .into_iter()
        .map(|q| STEPS[(q as usize / 5).min(7)])
        .collect()
}

pub const LEGEND: &str = "Quality: ▁ below Q5, one step per 5 points, █ Q35 or more.";

pub struct Table {
    heads: Vec<(String, bool)>,
    rows: Vec<Vec<String>>,
}

impl Table {
    /// A name that starts with `>` makes a right-aligned column.
    pub fn new<S: AsRef<str>>(heads: impl IntoIterator<Item = S>) -> Self {
        let heads = heads
            .into_iter()
            .map(|h| match h.as_ref().strip_prefix('>') {
                Some(name) => (clean(name), true),
                None => (clean(h.as_ref()), false),
            })
            .collect();
        Self {
            heads,
            rows: Vec::new(),
        }
    }

    pub fn row(&mut self, cells: Vec<String>) {
        self.rows.push(
            cells
                .iter()
                .map(|c| clean(c).replace(['\t', '\n'], " "))
                .collect(),
        );
    }

    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    /// The header line, then one line per row. When the table is too wide,
    /// the widest column gives way first.
    pub fn lines(&self, width: usize) -> Vec<String> {
        let size = |text: &str| text.chars().count();
        let mut widths: Vec<usize> = self.heads.iter().map(|(h, _)| size(h)).collect();
        for row in &self.rows {
            for (w, cell) in widths.iter_mut().zip(row) {
                *w = (*w).max(size(cell));
            }
        }
        let gaps = 2 * widths.len().saturating_sub(1);
        while widths.iter().sum::<usize>() + gaps > width {
            let Some(widest) = widths.iter_mut().max().filter(|w| **w > 4) else {
                break;
            };
            *widest -= 1;
        }
        let line = |cells: Vec<&str>| {
            let mut out = String::new();
            for ((cell, w), (_, right)) in cells.iter().zip(&widths).zip(&self.heads) {
                let cell = clip(cell, *w);
                let pad = " ".repeat(w - size(&cell));
                if *right {
                    out += &format!("{pad}{cell}  ");
                } else {
                    out += &format!("{cell}{pad}  ");
                }
            }
            out.trim_end().to_owned()
        };
        let mut lines = vec![line(self.heads.iter().map(|(h, _)| h.as_str()).collect())];
        lines.extend(
            self.rows
                .iter()
                .map(|row| line(row.iter().map(String::as_str).collect())),
        );
        lines
    }
}

/// Sequence rows in groups of ten, numbered from `start`.
pub fn sequence(bases: &[u8], start: u64, width: usize) -> Vec<String> {
    let digits = commas(start + bases.len() as u64).len();
    let groups = (width.saturating_sub(digits + 2) / 11).clamp(1, 10);
    bases
        .chunks(groups * 10)
        .enumerate()
        .map(|(i, row)| {
            let at = commas(start + (i * groups * 10) as u64);
            let row: Vec<_> = row.chunks(10).map(String::from_utf8_lossy).collect();
            clean(&format!("{at:>digits$}  {}", row.join(" ")))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_grouped_in_threes() {
        assert_eq!(commas(999), "999");
        assert_eq!(commas(1234567), "1,234,567");
    }

    #[test]
    fn a_wide_table_shrinks_its_widest_column_to_fit() {
        let mut table = Table::new(["a", ">n"]);
        table.row(vec!["x".repeat(50), "12".into()]);
        let lines = table.lines(20);
        assert!(lines.iter().all(|l| l.chars().count() <= 20), "{lines:?}");
        assert!(lines[1].ends_with("…  12"));
    }

    #[test]
    fn the_encoded_size_matches_json() {
        let text = "a\"b\\c\n\té█";
        assert_eq!(
            encoded(text) + 2,
            serde_json::to_string(text).unwrap().len()
        );
    }

    #[test]
    fn sequence_rows_are_numbered_from_the_start_position() {
        assert_eq!(
            sequence(b"ACGTACGTACGT", 101, 16),
            ["101  ACGTACGTAC", "111  GT"]
        );
    }
}
