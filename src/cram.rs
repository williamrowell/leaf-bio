//! What CRAM needs beyond its reader: a stand-in for a missing reference, so
//! a file still shows everything except the bases the reference holds.

use std::io::{self, Read, Seek, SeekFrom};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

use flate2::Crc;
use noodles::core::Position;
use noodles::core::region::Interval;
use noodles::cram::crai;
use noodles::fasta::repository::{Adapter, Sequence};
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::data::field::value::Array;

/// Answers every lookup with blank bases and remembers that it was asked.
pub struct Unknown {
    longest: usize,
    used: Arc<AtomicBool>,
    whole: Mutex<Option<Sequence>>,
}

impl Unknown {
    pub fn new(longest: usize, used: Arc<AtomicBool>) -> Self {
        Self {
            longest,
            used,
            whole: Mutex::new(None),
        }
    }
}

impl Adapter for Unknown {
    fn get(&self, _: &[u8]) -> io::Result<Option<Sequence>> {
        self.used.store(true, Ordering::Relaxed);
        let mut whole = self
            .whole
            .lock()
            .map_err(|e| io::Error::other(e.to_string()))?;
        // Zeroed pages cost no memory until something writes to them.
        Ok(Some(
            whole
                .get_or_insert_with(|| vec![0; self.longest].into())
                .clone(),
        ))
    }

    fn get_interval(&self, _: &[u8], interval: Interval) -> io::Result<Option<Sequence>> {
        self.used.store(true, Ordering::Relaxed);
        let start = interval.start().map_or(1, usize::from);
        let end = interval.end().map_or(self.longest, usize::from);
        Ok(Some(vec![0; (end + 1).saturating_sub(start)].into()))
    }
}

/// Writes a record as a SAM line. `hidden` leaves out the bases.
pub fn line(record: &RecordBuf, names: &[String], hidden: bool) -> String {
    let named = |id: Option<usize>| match id {
        None => "*",
        Some(id) => names.get(id).map_or("?", String::as_str),
    };
    let at = |position: Option<Position>| position.map_or(0, usize::from);
    let or_star = |text: String| if text.is_empty() { "*".into() } else { text };
    let kind = |op: Kind| match op {
        Kind::Match => 'M',
        Kind::Insertion => 'I',
        Kind::Deletion => 'D',
        Kind::Skip => 'N',
        Kind::SoftClip => 'S',
        Kind::HardClip => 'H',
        Kind::Pad => 'P',
        Kind::SequenceMatch => '=',
        Kind::SequenceMismatch => 'X',
    };
    let cigar = record
        .cigar()
        .as_ref()
        .iter()
        .map(|op| format!("{}{}", op.len(), kind(op.kind())));
    let (reference, mate) = (
        record.reference_sequence_id(),
        record.mate_reference_sequence_id(),
    );
    let sequence = match hidden {
        true => String::new(),
        false => String::from_utf8_lossy(record.sequence().as_ref()).into_owned(),
    };
    let scores = record.quality_scores().as_ref();
    let scores: String = scores
        .iter()
        .map(|q| char::from(q.saturating_add(33).min(126)))
        .collect();
    // CRAM stores no mapping quality for unmapped reads, and htslib gives 0.
    let unknown_quality = if record.flags().is_unmapped() { 0 } else { 255 };
    let mut out = [
        record.name().map_or("*".into(), ToString::to_string),
        u16::from(record.flags()).to_string(),
        named(reference).into(),
        at(record.alignment_start()).to_string(),
        record
            .mapping_quality()
            .map_or(unknown_quality, u8::from)
            .to_string(),
        or_star(cigar.collect()),
        if mate.is_some() && mate == reference {
            "="
        } else {
            named(mate)
        }
        .into(),
        at(record.mate_alignment_start()).to_string(),
        record.template_length().to_string(),
        or_star(sequence),
        or_star(scores),
    ]
    .join("\t");
    for (tag, value) in record.data().iter() {
        let tag: &[u8; 2] = tag.as_ref();
        out += &format!("\t{}:{}", String::from_utf8_lossy(tag), tag_value(value));
    }
    out
}

fn tag_value(value: &Value) -> String {
    fn list<T: ToString>(kind: char, values: &[T]) -> String {
        values
            .iter()
            .fold(format!("B:{kind}"), |out, v| out + "," + &v.to_string())
    }
    match value {
        Value::Character(c) => format!("A:{}", char::from(*c)),
        Value::Int8(n) => format!("i:{n}"),
        Value::UInt8(n) => format!("i:{n}"),
        Value::Int16(n) => format!("i:{n}"),
        Value::UInt16(n) => format!("i:{n}"),
        Value::Int32(n) => format!("i:{n}"),
        Value::UInt32(n) => format!("i:{n}"),
        Value::Float(n) => format!("f:{n}"),
        Value::String(s) => format!("Z:{s}"),
        Value::Hex(s) => format!("H:{s}"),
        Value::Array(Array::Int8(v)) => list('c', v),
        Value::Array(Array::UInt8(v)) => list('C', v),
        Value::Array(Array::Int16(v)) => list('s', v),
        Value::Array(Array::UInt16(v)) => list('S', v),
        Value::Array(Array::Int32(v)) => list('i', v),
        Value::Array(Array::UInt32(v)) => list('I', v),
        Value::Array(Array::Float(v)) => list('f', v),
    }
}

/// A CRAM stream with the reference checksum of each slice blanked. The
/// format defines all zeros as "don't check", which the stand-in needs.
/// Lengths don't change, so index offsets still hold.
pub struct Unchecked<R> {
    inner: R,
    buffer: Vec<u8>,
    at: usize,
    /// The next byte of `inner` is the start of the file, not of a container.
    start: bool,
}

impl<R: Read> Unchecked<R> {
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            buffer: Vec::new(),
            at: 0,
            start: true,
        }
    }

    fn fill(&mut self) -> io::Result<()> {
        self.at = 0;
        self.buffer.clear();
        if self.start {
            self.start = false;
            self.take(26)?;
            return Ok(());
        }
        if self.take(4)? < 4 {
            return Ok(());
        }
        let size = i32::from_le_bytes(self.buffer[..4].try_into().unwrap());
        let size = u64::try_from(size).map_err(|_| invalid("a negative container size"))?;
        for _ in 0..4 {
            self.itf8()?;
        }
        self.ltf8()?;
        self.ltf8()?;
        self.itf8()?;
        let count = self.itf8()?;
        let mut landmarks = Vec::new();
        for _ in 0..count {
            landmarks.push(self.itf8()? as usize);
        }
        self.take(4)?;
        let body = self.buffer.len();
        self.take(size)?;
        for landmark in landmarks {
            if let Some(slice) = self.buffer[body..].get_mut(landmark..) {
                blank_checksum(slice);
            }
        }
        Ok(())
    }

    fn take(&mut self, count: u64) -> io::Result<usize> {
        (&mut self.inner).take(count).read_to_end(&mut self.buffer)
    }

    fn byte(&mut self) -> io::Result<u8> {
        match self.take(1)? {
            0 => Err(io::ErrorKind::UnexpectedEof.into()),
            _ => Ok(self.buffer[self.buffer.len() - 1]),
        }
    }

    fn itf8(&mut self) -> io::Result<u32> {
        let mut bytes = [self.byte()?, 0, 0, 0, 0];
        let extra = itf8_extra(bytes[0]);
        for byte in &mut bytes[1..=extra] {
            *byte = self.byte()?;
        }
        Ok(itf8(&bytes).expect("all the bytes were read").0)
    }

    fn ltf8(&mut self) -> io::Result<()> {
        for _ in 0..self.byte()?.leading_ones() {
            self.byte()?;
        }
        Ok(())
    }
}

fn invalid(what: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("{what} in the CRAM file"),
    )
}

fn itf8_extra(first: u8) -> usize {
    first.leading_ones().min(4) as usize
}

/// Decodes one integer and gives its size in bytes.
fn itf8(src: &[u8]) -> Option<(u32, usize)> {
    let extra = itf8_extra(*src.first()?);
    let rest = src.get(1..=extra)?.iter().map(|b| u32::from(*b));
    let first = u32::from(src[0]);
    let value = match extra {
        4 => {
            let b: Vec<u32> = rest.collect();
            (first & 15) << 28 | b[0] << 20 | b[1] << 12 | b[2] << 4 | b[3] & 15
        }
        _ => rest.fold(first & (0x7f >> extra), |value, b| value << 8 | b),
    };
    Some((value, extra + 1))
}

/// Zeroes the reference MD5 in an uncompressed slice header block and makes
/// the checksum of the block match. Leaves anything else alone.
fn blank_checksum(block: &mut [u8]) -> Option<()> {
    if block.get(..2)? != [0, 2] {
        return None;
    }
    let mut at = 2;
    let next = |at: &mut usize| {
        let (value, size) = itf8(block.get(*at..)?)?;
        *at += size;
        Some(value as usize)
    };
    next(&mut at)?;
    let size = next(&mut at)?;
    next(&mut at)?;
    let end = at + size;
    for _ in 0..4 {
        next(&mut at)?;
    }
    at += 1 + block.get(at)?.leading_ones() as usize;
    next(&mut at)?;
    for _ in 0..next(&mut at)? {
        next(&mut at)?;
    }
    next(&mut at)?;
    if at + 16 > end || end + 4 > block.len() {
        return None;
    }
    block[at..at + 16].fill(0);
    let mut crc = Crc::new();
    crc.update(&block[..end]);
    block[end..end + 4].copy_from_slice(&crc.sum().to_le_bytes());
    Some(())
}

impl<R: Read> Read for Unchecked<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if self.at == self.buffer.len() {
            self.fill()?;
        }
        let count = (&self.buffer[self.at..]).read(out)?;
        self.at += count;
        Ok(count)
    }
}

impl<R: Read + Seek> Seek for Unchecked<R> {
    /// Only the start of a container is a valid target.
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        self.buffer.clear();
        self.at = 0;
        let at = self.inner.seek(to)?;
        self.start = at == 0;
        Ok(at)
    }
}

/// Keeps the entries for one sequence and merges those that share a container.
/// The reader decodes a whole container for each entry, so without this a
/// container with several slices gives its records several times.
pub fn containers(index: crai::Index, sequence: usize) -> crai::Index {
    let mut merged: crai::Index = Vec::new();
    for entry in index {
        let Some(start) = entry.alignment_start() else {
            continue;
        };
        if entry.reference_sequence_id() != Some(sequence) {
            continue;
        }
        match merged
            .iter_mut()
            .rev()
            .find(|m| m.offset() == entry.offset())
        {
            Some(last) => {
                let first = last.alignment_start().map_or(start, |s| s.min(start));
                let end = |r: &crai::Record| {
                    r.alignment_start().map_or(0, usize::from) + r.alignment_span()
                };
                let span = end(last).max(end(&entry)) - usize::from(first);
                *last = crai::Record::new(
                    Some(sequence),
                    Some(first),
                    span,
                    entry.offset(),
                    entry.landmark(),
                    entry.slice_length(),
                );
            }
            None => merged.push(entry),
        }
    }
    merged
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_reads_every_length() {
        assert_eq!(itf8(&[0x7f]), Some((127, 1)));
        assert_eq!(itf8(&[0x80, 0x80]), Some((128, 2)));
        assert_eq!(itf8(&[0xc1, 0x02, 0x03]), Some((0x10203, 3)));
        assert_eq!(itf8(&[0xff, 0xff, 0xff, 0xff, 0x0f]), Some((u32::MAX, 5)));
        assert_eq!(itf8(&[0x80]), None);
    }

    #[test]
    fn slices_of_one_container_become_one_entry() {
        let entry = |id, start, span, offset| {
            crai::Record::new(Some(id), Position::new(start), span, offset, 0, 0)
        };
        let index = vec![
            entry(0, 5, 10, 100),
            entry(0, 12, 20, 100),
            entry(1, 1, 5, 200),
        ];
        let merged = containers(index, 0);
        assert_eq!(merged.len(), 1);
        assert_eq!(merged[0].alignment_start(), Position::new(5));
        assert_eq!(merged[0].alignment_span(), 27);
    }
}
