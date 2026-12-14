//! Minimal zero-dependency ZIP archive writer backed by `libz` CRC-32 and raw DEFLATE.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::gzip::{crc32_bytes, raw_deflate};

struct ZipEntryMeta {
    name: Vec<u8>,
    crc32: u32,
    comp_size: u32,
    uncomp_size: u32,
    method: u16,
    local_header_offset: u32,
}

/// Streaming PKZIP archive writer for FastQC report bundles (`*_fastqc.zip`).
pub struct ZipWriter<W: Write> {
    out: W,
    offset: u64,
    entries: Vec<ZipEntryMeta>,
}

impl ZipWriter<BufWriter<File>> {
    pub fn create<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let f = File::create(path)?;
        Ok(Self::new(BufWriter::with_capacity(128 * 1024, f)))
    }
}

impl<W: Write> ZipWriter<W> {
    pub fn new(out: W) -> Self {
        Self {
            out,
            offset: 0,
            entries: Vec::new(),
        }
    }

    /// Add a file entry to the ZIP archive using raw DEFLATE (falls back to STORE if smaller).
    pub fn add_file(&mut self, name: &str, data: &[u8]) -> io::Result<()> {
        let crc = crc32_bytes(data);
        let uncomp_size = u32::try_from(data.len()).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "zip entry exceeds 4 GiB limit")
        })?;
        let deflated = if data.len() >= 64 {
            raw_deflate(data, 6)?
        } else {
            Vec::new()
        };
        let (method, payload): (u16, &[u8]) = if !deflated.is_empty() && deflated.len() < data.len() {
            (8u16, &deflated)
        } else {
            (0u16, data)
        };
        let comp_size = payload.len() as u32;
        let name_bytes = name.as_bytes().to_vec();
        let local_offset = u32::try_from(self.offset).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "zip archive exceeds 4 GiB limit")
        })?;

        // Local file header (30 bytes + filename).
        let mut hdr = [0u8; 30];
        hdr[0..4].copy_from_slice(&0x0403_4b50u32.to_le_bytes());
        hdr[4..6].copy_from_slice(&20u16.to_le_bytes()); // version needed: 2.0
        hdr[6..8].copy_from_slice(&0u16.to_le_bytes()); // general purpose flags
        hdr[8..10].copy_from_slice(&method.to_le_bytes());
        hdr[10..12].copy_from_slice(&0u16.to_le_bytes()); // mod time
        hdr[12..14].copy_from_slice(&0x5421u16.to_le_bytes()); // mod date (2022-01-01)
        hdr[14..18].copy_from_slice(&crc.to_le_bytes());
        hdr[18..22].copy_from_slice(&comp_size.to_le_bytes());
        hdr[22..26].copy_from_slice(&uncomp_size.to_le_bytes());
        hdr[26..28].copy_from_slice(&(name_bytes.len() as u16).to_le_bytes());
        hdr[28..30].copy_from_slice(&0u16.to_le_bytes()); // extra field length

        self.out.write_all(&hdr)?;
        self.out.write_all(&name_bytes)?;
        self.out.write_all(payload)?;
        self.offset += (30 + name_bytes.len() + payload.len()) as u64;

        self.entries.push(ZipEntryMeta {
            name: name_bytes,
            crc32: crc,
            comp_size,
            uncomp_size,
            method,
            local_header_offset: local_offset,
        });
        Ok(())
    }

    /// Write central directory and end-of-central-directory record, then flush.
    pub fn finish(mut self) -> io::Result<()> {
        let cd_start = self.offset;
        let mut cd_size: u64 = 0;

        for e in &self.entries {
            let mut cdr = [0u8; 46];
            cdr[0..4].copy_from_slice(&0x0201_4b50u32.to_le_bytes());
            cdr[4..6].copy_from_slice(&20u16.to_le_bytes()); // version made by
            cdr[6..8].copy_from_slice(&20u16.to_le_bytes()); // version needed
            cdr[8..10].copy_from_slice(&0u16.to_le_bytes()); // flags
            cdr[10..12].copy_from_slice(&e.method.to_le_bytes());
            cdr[12..14].copy_from_slice(&0u16.to_le_bytes()); // mod time
            cdr[14..16].copy_from_slice(&0x5421u16.to_le_bytes()); // mod date
            cdr[16..20].copy_from_slice(&e.crc32.to_le_bytes());
            cdr[20..24].copy_from_slice(&e.comp_size.to_le_bytes());
            cdr[24..28].copy_from_slice(&e.uncomp_size.to_le_bytes());
            cdr[28..30].copy_from_slice(&(e.name.len() as u16).to_le_bytes());
            cdr[30..32].copy_from_slice(&0u16.to_le_bytes()); // extra len
            cdr[32..34].copy_from_slice(&0u16.to_le_bytes()); // comment len
            cdr[34..36].copy_from_slice(&0u16.to_le_bytes()); // disk number
            cdr[36..38].copy_from_slice(&0u16.to_le_bytes()); // internal attrs
            cdr[38..42].copy_from_slice(&0u32.to_le_bytes()); // external attrs
            cdr[42..46].copy_from_slice(&e.local_header_offset.to_le_bytes());

            self.out.write_all(&cdr)?;
            self.out.write_all(&e.name)?;
            cd_size += (46 + e.name.len()) as u64;
        }

        let count = self.entries.len() as u16;
        let mut eocd = [0u8; 22];
        eocd[0..4].copy_from_slice(&0x0605_4b50u32.to_le_bytes());
        eocd[4..6].copy_from_slice(&0u16.to_le_bytes());
        eocd[6..8].copy_from_slice(&0u16.to_le_bytes());
        eocd[8..10].copy_from_slice(&count.to_le_bytes());
        eocd[10..12].copy_from_slice(&count.to_le_bytes());
        eocd[12..16].copy_from_slice(&(cd_size as u32).to_le_bytes());
        eocd[16..20].copy_from_slice(&(cd_start as u32).to_le_bytes());
        eocd[20..22].copy_from_slice(&0u16.to_le_bytes());

        self.out.write_all(&eocd)?;
        self.out.flush()
    }
}
