//! Decodes BAM into SAM text. It accepts odd names, tags and flags that a
//! strict parser refuses, since a viewer is where people look for those.

use std::io::{self, Read};

/// No real record comes near this size, so a larger one means damaged data.
const LARGEST: usize = 1 << 30;

pub struct Header {
    pub lines: Vec<String>,
    pub names: Vec<String>,
}

fn invalid(what: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("{what} in the BAM data"),
    )
}

fn number(input: &mut impl Read) -> io::Result<i32> {
    let mut bytes = [0; 4];
    input.read_exact(&mut bytes)?;
    Ok(i32::from_le_bytes(bytes))
}

/// Reads bytes without trusting the size enough to allocate it up front.
fn block(input: &mut impl Read, size: i32, out: &mut Vec<u8>) -> io::Result<()> {
    let size = usize::try_from(size).ok().filter(|s| *s <= LARGEST);
    let size = size.ok_or_else(|| invalid("an impossible size"))?;
    out.clear();
    if input.take(size as u64).read_to_end(out)? < size {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    Ok(())
}

fn text(bytes: &[u8]) -> String {
    let end = bytes.iter().position(|b| *b == 0).unwrap_or(bytes.len());
    String::from_utf8_lossy(&bytes[..end]).into_owned()
}

impl Header {
    pub fn read(input: &mut impl Read) -> io::Result<Self> {
        let mut magic = [0; 4];
        input.read_exact(&mut magic)?;
        if magic != *b"BAM\x01" {
            return Err(invalid("no BAM signature"));
        }
        let mut bytes = Vec::new();
        let size = number(input)?;
        block(input, size, &mut bytes)?;
        let mut lines: Vec<String> = text(&bytes).lines().map(str::to_owned).collect();
        let listed = lines.iter().any(|l| l.starts_with("@SQ\t"));
        let mut names = Vec::new();
        for _ in 0..number(input)? {
            let size = number(input)?;
            block(input, size, &mut bytes)?;
            let name = text(&bytes);
            let length = number(input)?;
            // The text part of a header is optional.
            if !listed {
                lines.push(format!("@SQ\tSN:{name}\tLN:{length}"));
            }
            names.push(name);
        }
        Ok(Self { lines, names })
    }
}

/// Reads fields from the front of a record.
struct Fields<'a>(&'a [u8]);

impl<'a> Fields<'a> {
    fn bytes(&mut self, count: usize) -> io::Result<&'a [u8]> {
        self.0
            .split_off(..count)
            .ok_or_else(|| invalid("a record that ends too soon"))
    }

    fn array<const N: usize>(&mut self) -> io::Result<[u8; N]> {
        Ok(self.bytes(N)?.try_into().expect("the size matches"))
    }

    fn u8(&mut self) -> io::Result<u8> {
        Ok(self.array::<1>()?[0])
    }

    fn u16(&mut self) -> io::Result<u16> {
        self.array().map(u16::from_le_bytes)
    }

    fn u32(&mut self) -> io::Result<u32> {
        self.array().map(u32::from_le_bytes)
    }

    fn i32(&mut self) -> io::Result<i32> {
        self.array().map(i32::from_le_bytes)
    }

    fn string(&mut self) -> io::Result<&'a [u8]> {
        let end = self
            .0
            .iter()
            .position(|b| *b == 0)
            .ok_or_else(|| invalid("an endless tag"))?;
        Ok(&self.bytes(end + 1)?[..end])
    }

    fn value(&mut self, kind: u8) -> io::Result<String> {
        Ok(match kind {
            b'c' => i8::from_le_bytes(self.array()?).to_string(),
            b'C' => self.u8()?.to_string(),
            b's' => i16::from_le_bytes(self.array()?).to_string(),
            b'S' => self.u16()?.to_string(),
            b'i' => self.i32()?.to_string(),
            b'I' => self.u32()?.to_string(),
            b'f' => f32::from_le_bytes(self.array()?).to_string(),
            _ => return Err(invalid("an unknown tag type")),
        })
    }
}

fn cigar(ops: &[u8]) -> String {
    if ops.is_empty() {
        return "*".into();
    }
    let op = |bytes: &[u8; 4]| {
        let op = u32::from_le_bytes(*bytes);
        let kind = b"MIDNSHP=X".get(op as usize & 15).copied().unwrap_or(b'?');
        format!("{}{}", op >> 4, char::from(kind))
    };
    ops.as_chunks::<4>().0.iter().map(op).collect()
}

/// Reads one record into `buffer` and gives its SAM line, or `None` at the end.
pub fn line(
    input: &mut impl Read,
    names: &[String],
    buffer: &mut Vec<u8>,
) -> io::Result<Option<String>> {
    let mut size = [0; 4];
    let first = loop {
        match input.read(&mut size) {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            result => break result?,
        }
    };
    if first == 0 {
        return Ok(None);
    }
    input.read_exact(&mut size[first..])?;
    block(input, i32::from_le_bytes(size), buffer)?;

    let mut fields = Fields(buffer);
    let reference = fields.i32()?;
    let position = i64::from(fields.i32()?) + 1;
    let name_size = fields.u8()?;
    let quality = fields.u8()?;
    fields.u16()?;
    let ops = usize::from(fields.u16()?);
    let flag = fields.u16()?;
    let length = fields.u32()? as usize;
    let mate = fields.i32()?;
    let mate_position = i64::from(fields.i32()?) + 1;
    let template = fields.i32()?;
    let name = text(fields.bytes(usize::from(name_size))?);
    let mut cigar_text = cigar(fields.bytes(ops * 4)?);
    let packed = fields.bytes(length.div_ceil(2))?;
    let scores = fields.bytes(length)?;

    let named = |id: i32| match usize::try_from(id) {
        Err(_) => "*",
        Ok(id) => names.get(id).map_or("?", String::as_str),
    };
    let mut tags = String::new();
    while fields.0.len() > 3 {
        let tag = String::from_utf8_lossy(fields.bytes(2)?).into_owned();
        let kind = fields.u8()?;
        match kind {
            b'A' => tags += &format!("\t{tag}:A:{}", char::from(fields.u8()?)),
            b'Z' | b'H' => {
                let value = String::from_utf8_lossy(fields.string()?);
                tags += &format!("\t{tag}:{}:{value}", char::from(kind));
            }
            b'B' => {
                let kind = fields.u8()?;
                let count = fields.u32()? as usize;
                // A CIGAR with more than 65,535 operations is kept in this tag.
                if tag == "CG" && kind == b'I' {
                    cigar_text = cigar(fields.bytes(count.saturating_mul(4))?);
                    continue;
                }
                tags += &format!("\t{tag}:B:{}", char::from(kind));
                for _ in 0..count {
                    tags.push(',');
                    tags += &fields.value(kind)?;
                }
            }
            b'f' => tags += &format!("\t{tag}:f:{}", fields.value(kind)?),
            _ => tags += &format!("\t{tag}:i:{}", fields.value(kind)?),
        }
    }
    let base = |i: usize| b"=ACMGRSVTWYHKDBN"[usize::from(packed[i / 2] >> (4 * (1 - i % 2)) & 15)];
    let sequence = match length {
        0 => "*".into(),
        _ => (0..length).map(|i| char::from(base(i))).collect::<String>(),
    };
    let scores = match scores.first() {
        None | Some(255) => "*".into(),
        _ => scores
            .iter()
            .map(|q| char::from(q.saturating_add(33).min(126)))
            .collect::<String>(),
    };
    let mate_name = if mate >= 0 && mate == reference {
        "="
    } else {
        named(mate)
    };
    Ok(Some(format!(
        "{name}\t{flag}\t{}\t{position}\t{quality}\t{cigar_text}\t{mate_name}\t{mate_position}\t{template}\t{sequence}\t{scores}{tags}",
        named(reference),
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_long_cigar_comes_from_its_tag() {
        let mut record = Vec::new();
        for field in [0, 9] {
            record.extend(i32::to_le_bytes(field));
        }
        record.extend([2, 60, 0, 0, 1, 0, 0, 0]);
        for field in [2, -1, -1, 0] {
            record.extend(i32::to_le_bytes(field));
        }
        record.extend(b"r\0");
        record.extend(u32::to_le_bytes(2 << 4 | 4));
        record.extend([0x12, 30, 31]);
        record.extend(b"CGBI");
        for field in [1u32, 2 << 4] {
            record.extend(field.to_le_bytes());
        }
        let mut input = (record.len() as u32).to_le_bytes().to_vec();
        input.extend(record);
        let line = line(&mut &input[..], &["c".into()], &mut Vec::new())
            .unwrap()
            .unwrap();
        assert_eq!(line, "r\t0\tc\t10\t60\t2M\t*\t0\t0\tAC\t?@");
    }

    #[test]
    fn a_cut_record_is_an_error_and_a_clean_end_is_not() {
        assert!(line(&mut &[][..], &[], &mut Vec::new()).unwrap().is_none());
        let error = line(&mut &[40, 0, 0, 0, 1][..], &[], &mut Vec::new()).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::UnexpectedEof);
    }
}
