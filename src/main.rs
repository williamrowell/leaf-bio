//! `leaf bio`: a Leaf extension that views FASTA, FASTQ, SAM, BAM, CRAM, VCF,
//! BCF, BED, GFF and GTF files. Leaf sends one JSON request on stdin, and each
//! line of JSON on stdout replaces the view.

mod bam;
mod caller;
mod cram;
mod format;
mod region;
mod source;
mod stats;
mod table;
mod text;
mod view;

use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use serde_json::{Value, json};

use format::Format;
use region::Region;
use source::{Record, Sink, Source};
use view::{Mode, View};

const USAGE: &str = "leaf bio FILE [REGION] [options]

  --view records|detail|raw|header|stats   what to show
  --region chr1:1,000-2,000                1-based, both ends included
  --records 100                            how many records to show
  --skip 100                               how many records to pass over first
  --columns POS,MAPQ,NM                    the table's columns, +NM adds and -TLEN drops
  --width 300                              the text width, such as for `| less -S`
  --reference ref.fa                       the FASTA a CRAM file was made with
  --format bam                             read the file as this format

Reads FASTA, FASTQ, SAM, BAM, CRAM, VCF, BCF, BED, GFF and GTF, plain or
compressed with gzip, BGZF, bzip2, xz or zstd.";

/// Leaf gives up after five seconds without a first snapshot.
const FIRST: Duration = Duration::from_millis(4000);
const EVERY: Duration = Duration::from_millis(500);

/// How many files a folder listing shows.
const LISTED: usize = 200;

struct Options {
    file: Option<String>,
    region: Option<String>,
    mode: Mode,
    records: usize,
    skip: u64,
    reference: Option<PathBuf>,
    format: Option<Format>,
    width: usize,
    columns: Option<String>,
    /// The command that gives the same view, without `--skip`.
    again: String,
}

impl Options {
    fn parse(request: &Value) -> Result<Self, String> {
        let settings = &request["settings"];
        let text = |key: &str| {
            settings[key]
                .as_str()
                .filter(|s| !s.is_empty())
                .map(str::to_owned)
        };
        let mut mode = text("view").unwrap_or_else(|| "records".into());
        let mut records = settings["records"].as_u64().unwrap_or(100);
        let mut reference = text("reference");
        let (mut file, mut region, mut format, mut skip) = (None, None, None, 0);
        let (mut columns, mut given_mode) = (None, false);
        let mut width = settings["width"].as_u64().filter(|w| *w > 0);
        let args: Vec<&str> = request["args"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(Value::as_str)
            .collect();
        let mut again = vec!["leaf bio".to_owned()];
        let mut rest = args.into_iter();
        let mut plain = false;
        while let Some(arg) = rest.next() {
            if plain || !arg.starts_with('-') || arg == "-" {
                match (&file, &region) {
                    (None, _) => file = Some(arg.to_owned()),
                    (_, None) => region = Some(arg.to_owned()),
                    _ => return Err(format!("Can't use {arg}. Give one file and one region.")),
                }
                again.push(quote(arg));
                continue;
            }
            if arg == "--" {
                plain = true;
                again.push(arg.into());
                continue;
            }
            let (flag, inline) = match arg.split_once('=') {
                Some((flag, value)) if arg.starts_with("--") => (flag, Some(value)),
                _ => (arg, None),
            };
            if let Some(name) = flag.strip_prefix("--").filter(|n| Mode::named(n).is_some())
                && inline.is_none()
                && name != "records"
            {
                mode = name.to_owned();
                given_mode = true;
                again.push(arg.into());
                continue;
            }
            let known = [
                "--file",
                "--view",
                "--region",
                "-r",
                "--records",
                "-n",
                "--skip",
                "--reference",
                "--format",
                "--columns",
                "--width",
            ];
            if !known.contains(&flag) {
                return Err(format!(
                    "There is no option {flag}. Run `leaf bio` to see the options."
                ));
            }
            let value = inline.or_else(|| rest.next());
            let value = value
                .ok_or_else(|| format!("{flag} needs a value."))?
                .to_owned();
            if flag != "--skip" {
                again.push(format!("{flag} {}", quote(&value)));
            }
            let number = |max: u64| {
                let n = value
                    .replace(',', "")
                    .parse::<u64>()
                    .ok()
                    .filter(|n| *n <= max);
                n.ok_or_else(|| format!("{flag} takes a whole number up to {max}, not {value}."))
            };
            match flag {
                "--file" => file = Some(value),
                "--view" => {
                    mode = value;
                    given_mode = true;
                }
                "--columns" => columns = Some(value),
                "--width" => width = Some(number(10_000)?).filter(|w| *w > 0),
                "--region" | "-r" => region = Some(value),
                "--records" | "-n" => records = number(1000)?.max(1),
                "--skip" => skip = number(u64::MAX)?,
                "--reference" => reference = Some(value),
                _ => {
                    let named = Format::named(&value);
                    format = Some(named.ok_or_else(|| {
                        format!("There is no format {value}. Use {}.", Format::NAMES)
                    })?);
                }
            }
        }
        // Only the table has columns, so asking for them asks for the table.
        if columns.is_some() && mode != "records" {
            if given_mode {
                return Err(format!("--columns works with --view records, not {mode}."));
            }
            mode = "records".into();
        }
        let width = width.map(|w| (w as usize).max(30));
        Ok(Self {
            file,
            region,
            mode: Mode::named(&mode).ok_or_else(|| {
                format!("There is no view {mode}. Use records, detail, raw, header or stats.")
            })?,
            records: records as usize,
            skip,
            reference: reference.map(|path| caller::resolve(&path)).transpose()?,
            format,
            width: width.or_else(caller::width).unwrap_or(120),
            columns,
            again: again.join(" "),
        })
    }
}

/// Quotes an argument for a shell when it needs it.
fn quote(text: &str) -> String {
    let safe = |c: char| c.is_alphanumeric() || "/._-:,+=@%".contains(c);
    if !text.is_empty() && text.chars().all(safe) {
        return text.to_owned();
    }
    format!("'{}'", text.replace('\'', "'\\''"))
}

/// Writes snapshots, and one placeholder if the first takes too long.
#[derive(Clone)]
struct Output {
    sent: Arc<Mutex<bool>>,
}

impl Output {
    fn new(waiting: String) -> Self {
        let output = Self {
            sent: Arc::default(),
        };
        let late = output.clone();
        std::thread::spawn(move || {
            std::thread::sleep(FIRST + Duration::from_millis(400));
            let mut sent = late.sent.lock().unwrap_or_else(|e| e.into_inner());
            if !*sent {
                *sent = write(&json!({ "text": waiting }));
            }
        });
        output
    }

    fn send(&self, line: &Value) {
        let mut sent = self.sent.lock().unwrap_or_else(|e| e.into_inner());
        *sent = write(line);
    }
}

/// Leaf closes the pipe with the view, and there is nothing left to do then.
fn write(line: &Value) -> bool {
    let mut out = std::io::stdout().lock();
    if writeln!(out, "{line}").and_then(|()| out.flush()).is_err() {
        std::process::exit(0);
    }
    true
}

/// Passes records to the view and sends the view while a long read goes on.
struct Live<'a> {
    view: View,
    output: &'a Output,
    again: &'a str,
    read: Arc<AtomicU64>,
    size: u64,
    next: Instant,
}

impl Live<'_> {
    fn tick(&mut self) {
        // Reading the clock for every record would slow down a long scan.
        if !self.view.seen.is_multiple_of(256) && self.view.seen > 256 || Instant::now() < self.next
        {
            return;
        }
        let read = self.read.load(Ordering::Relaxed).min(self.size);
        let progress = (read * 100 / self.size.max(1)).min(99);
        let text = format!(
            "{}\n\nReading, {progress}% of the file",
            self.view.page(false, self.again)
        );
        self.output
            .send(&json!({ "text": text, "progress": progress }));
        self.next = Instant::now() + EVERY;
    }
}

impl Sink for Live<'_> {
    fn header(&mut self, lines: Vec<String>, region: Option<&Region>, index: Option<&Path>) {
        self.view.start(lines, region, index);
    }

    fn record(&mut self, record: Record) -> bool {
        let more = self.view.take(record);
        if more {
            self.tick();
        }
        more
    }

    fn note(&mut self, note: String) {
        self.view.notes.push(note);
    }
}

fn show(
    options: &Options,
    settings: &Value,
    file: &str,
    output: &Output,
    started: Instant,
) -> Result<String, String> {
    let source = Source::open(caller::resolve(file)?, options.format)?;
    let mut facts = vec![source.format.title().to_owned()];
    facts.extend(source.compression.title().map(str::to_owned));
    facts.push(text::bytes(source.size));
    let title = vec![source::name(&source.path), facts.join(" · ")];
    let mut view = View::new(
        options.mode,
        source.format,
        options.width,
        options.skip,
        options.records,
        title,
    );
    match table::setting(source.format) {
        Some(key) => {
            let saved = settings[key].as_str().unwrap_or("");
            let columns = table::choose(std::mem::take(&mut view.columns), saved);
            view.columns = table::choose(columns, options.columns.as_deref().unwrap_or(""));
        }
        None if options.columns.is_some() => {
            let title = source.format.title();
            return Err(format!(
                "--columns doesn't work for {title}, which aren't shown as a table."
            ));
        }
        None => {}
    }
    let mut live = Live {
        view,
        output,
        again: &options.again,
        read: source.read.clone(),
        size: source.size,
        next: started + FIRST,
    };
    let result = source.stream(
        options.region.as_deref(),
        options.reference.as_deref(),
        &mut live,
    );
    if let Err(problem) = result {
        // Records read before the problem are still worth showing.
        if !live.view.started || live.view.seen == 0 && options.mode != Mode::Header {
            return Err(problem);
        }
        live.view.notes.push(problem);
    }
    Ok(live.view.page(true, &options.again))
}

/// What `leaf bio` shows without a file: the ones in this folder.
fn folder(width: usize) -> String {
    let Some(dir) = caller::directory() else {
        return USAGE.into();
    };
    let mut files: Vec<(String, Format, u64)> = std::fs::read_dir(&dir)
        .into_iter()
        .flatten()
        .flatten()
        .filter_map(|entry| {
            let info = std::fs::metadata(entry.path())
                .ok()
                .filter(|m| m.is_file())?;
            Some((
                source::name(&entry.path()),
                Format::of_path(&entry.path())?,
                info.len(),
            ))
        })
        .collect();
    files.sort_by(|a, b| a.0.cmp(&b.0));
    if files.is_empty() {
        return format!(
            "No sequence or annotation files in {}\n\n{USAGE}",
            text::clean(&dir.display().to_string())
        );
    }
    let mut table = text::Table::new(["File", "Format", ">Size"]);
    for (name, format, size) in files.iter().take(LISTED) {
        table.row(vec![
            name.clone(),
            format.title().into(),
            text::bytes(*size),
        ]);
    }
    let mut lines = vec![text::clean(&dir.display().to_string()), String::new()];
    lines.extend(table.lines(width));
    if files.len() > LISTED {
        lines.push(format!("{} more", files.len() - LISTED));
    }
    format!("{}\n\n{USAGE}", lines.join("\n"))
}

fn main() {
    let started = Instant::now();
    std::panic::set_hook(Box::new(|_| {}));
    let mut line = String::new();
    let _ = std::io::stdin().lock().read_line(&mut line);
    let request: Value = serde_json::from_str(&line).unwrap_or_default();
    if request["api"] != 1 {
        write(&json!({ "error": "bio needs Leaf extension API 1." }));
        return;
    }
    let args = request["args"].as_array().cloned().unwrap_or_default();
    if args.iter().any(|a| a == "--help" || a == "-h") {
        write(&json!({ "text": USAGE }));
        return;
    }
    let options = match Options::parse(&request) {
        Ok(options) => options,
        Err(problem) => {
            write(&json!({ "error": problem }));
            return;
        }
    };
    let Some(file) = &options.file else {
        write(&json!({ "text": folder(options.width) }));
        return;
    };
    let output = Output::new(format!("Reading {}", text::clean(file)));
    match show(&options, &request["settings"], file, &output, started) {
        Ok(text) => output.send(&json!({ "text": text })),
        Err(problem) => output.send(&json!({ "error": problem })),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(args: &[&str]) -> Result<Options, String> {
        Options::parse(
            &json!({ "api": 1, "args": args, "settings": { "records": 7, "width": 90 } }),
        )
    }

    #[test]
    fn flags_from_the_palette_and_plain_arguments_mean_the_same() {
        let palette = parse(&["--file", "/a.bam", "--region", "chr1", "--view", "stats"]).unwrap();
        let typed = parse(&["/a.bam", "chr1", "--stats"]).unwrap();
        for options in [palette, typed] {
            assert_eq!(options.file.as_deref(), Some("/a.bam"));
            assert_eq!(options.region.as_deref(), Some("chr1"));
            assert_eq!(options.mode, Mode::Stats);
            assert_eq!((options.records, options.width), (7, 90));
        }
    }

    #[test]
    fn the_next_page_command_quotes_names_and_drops_the_old_skip() {
        let options = parse(&["/my reads.fq", "--skip", "5", "-n", "9"]).unwrap();
        assert_eq!(options.again, "leaf bio '/my reads.fq' -n 9");
        assert_eq!((options.skip, options.records), (5, 9));
    }

    #[test]
    fn columns_and_width_carry_over_to_the_next_page() {
        let options = parse(&["/a", "--columns", "-TLEN,+NM", "--width", "300"]).unwrap();
        assert_eq!(options.columns.as_deref(), Some("-TLEN,+NM"));
        assert_eq!(options.width, 300);
        assert_eq!(options.again, "leaf bio /a --columns -TLEN,+NM --width 300");
    }

    #[test]
    fn mistakes_say_what_to_use_instead() {
        assert!(parse(&["/a", "--nope"]).err().unwrap().contains("--nope"));
        assert!(
            parse(&["/a", "--view", "x"])
                .err()
                .unwrap()
                .contains("detail")
        );
        assert!(
            parse(&["/a", "--skip"])
                .err()
                .unwrap()
                .contains("needs a value")
        );
    }
}
