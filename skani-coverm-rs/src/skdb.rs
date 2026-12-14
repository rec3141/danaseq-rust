use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::ani::{Flank128, GenomeSketch, KmerEntry};

const SKDB_MAGIC: &[u8; 8] = b"SKDB\x01\x00\x00\x00";

fn write_u8<W: Write>(w: &mut W, v: u8) -> io::Result<()> {
    w.write_all(&[v])
}

fn write_u32<W: Write>(w: &mut W, v: u32) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

fn write_u64<W: Write>(w: &mut W, v: u64) -> io::Result<()> {
    w.write_all(&v.to_le_bytes())
}

fn write_str<W: Write>(w: &mut W, s: &str) -> io::Result<()> {
    let bytes = s.as_bytes();
    write_u32(w, bytes.len() as u32)?;
    w.write_all(bytes)
}

fn read_u8<R: Read>(r: &mut R) -> io::Result<u8> {
    let mut b = [0u8; 1];
    r.read_exact(&mut b)?;
    Ok(b[0])
}

fn read_u32<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn read_u64<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

fn read_str<R: Read>(r: &mut R) -> io::Result<String> {
    let len = read_u32(r)? as usize;
    let mut buf = vec![0u8; len];
    r.read_exact(&mut buf)?;
    String::from_utf8(buf)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "invalid UTF-8 in .skdb string"))
}

/// Writes a slice of `GenomeSketch` records into a binary `.skdb` database file.
pub fn save_skdb(path: &Path, sketches: &[GenomeSketch]) -> io::Result<()> {
    let file = File::create(path)?;
    let mut w = BufWriter::with_capacity(262144, file);
    w.write_all(SKDB_MAGIC)?;

    let (k, c, m) = sketches
        .first()
        .map(|s| (s.k, s.c, s.m))
        .unwrap_or((15, 125, 1000));
    write_u8(&mut w, k)?;
    write_u32(&mut w, c)?;
    write_u32(&mut w, m)?;
    write_u32(&mut w, sketches.len() as u32)?;

    for sk in sketches {
        write_str(&mut w, &sk.file_path)?;
        write_str(&mut w, &sk.first_contig_name)?;
        write_u64(&mut w, sk.total_len)?;
        write_u64(&mut w, sk.n50)?;
        write_u8(&mut w, sk.k)?;
        write_u32(&mut w, sk.c)?;
        write_u32(&mut w, sk.m)?;

        write_u32(&mut w, sk.contig_lengths.len() as u32)?;
        for &cl in &sk.contig_lengths {
            write_u32(&mut w, cl)?;
        }

        write_u32(&mut w, sk.markers.len() as u32)?;
        for &mh in &sk.markers {
            write_u64(&mut w, mh)?;
        }

        write_u32(&mut w, sk.kmer_table.len() as u32)?;
        for e in &sk.kmer_table {
            write_u64(&mut w, e.hash)?;
            write_u32(&mut w, e.contig_id)?;
            write_u32(&mut w, e.pos_strand)?;
            write_u32(&mut w, e.flank_idx)?;
        }

        write_u32(&mut w, sk.contig_kmer_offsets.len() as u32)?;
        for &off in &sk.contig_kmer_offsets {
            write_u32(&mut w, off)?;
        }

        write_u32(&mut w, sk.contig_kmer_positions.len() as u32)?;
        for &pos in &sk.contig_kmer_positions {
            write_u32(&mut w, pos)?;
        }

        write_u32(&mut w, sk.flanks.len() as u32)?;
        for fl in &sk.flanks {
            write_u64(&mut w, fl.lo0)?;
            write_u64(&mut w, fl.lo1)?;
            write_u64(&mut w, fl.hi0)?;
            write_u64(&mut w, fl.hi1)?;
        }
    }

    w.flush()
}

/// Loads all `GenomeSketch` records from a binary `.skdb` database file.
pub fn load_skdb(path: &Path) -> io::Result<Vec<GenomeSketch>> {
    let file = File::open(path)?;
    let mut r = BufReader::with_capacity(262144, file);
    let mut magic = [0u8; 8];
    r.read_exact(&mut magic)?;
    if &magic != SKDB_MAGIC {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid .skdb binary header magic",
        ));
    }

    let _hdr_k = read_u8(&mut r)?;
    let _hdr_c = read_u32(&mut r)?;
    let _hdr_m = read_u32(&mut r)?;
    let n_genomes = read_u32(&mut r)? as usize;

    let mut out = Vec::with_capacity(n_genomes);
    for _ in 0..n_genomes {
        let file_path = read_str(&mut r)?;
        let first_contig_name = read_str(&mut r)?;
        let total_len = read_u64(&mut r)?;
        let n50 = read_u64(&mut r)?;
        let k = read_u8(&mut r)?;
        let c = read_u32(&mut r)?;
        let m = read_u32(&mut r)?;

        let n_cl = read_u32(&mut r)? as usize;
        let mut contig_lengths = Vec::with_capacity(n_cl);
        for _ in 0..n_cl {
            contig_lengths.push(read_u32(&mut r)?);
        }

        let n_m = read_u32(&mut r)? as usize;
        let mut markers = Vec::with_capacity(n_m);
        for _ in 0..n_m {
            markers.push(read_u64(&mut r)?);
        }

        let n_kt = read_u32(&mut r)? as usize;
        let mut kmer_table = Vec::with_capacity(n_kt);
        for _ in 0..n_kt {
            let hash = read_u64(&mut r)?;
            let contig_id = read_u32(&mut r)?;
            let pos_strand = read_u32(&mut r)?;
            let flank_idx = read_u32(&mut r)?;
            kmer_table.push(KmerEntry {
                hash,
                contig_id,
                pos_strand,
                flank_idx,
            });
        }

        let n_off = read_u32(&mut r)? as usize;
        let mut contig_kmer_offsets = Vec::with_capacity(n_off);
        for _ in 0..n_off {
            contig_kmer_offsets.push(read_u32(&mut r)?);
        }

        let n_pos = read_u32(&mut r)? as usize;
        let mut contig_kmer_positions = Vec::with_capacity(n_pos);
        for _ in 0..n_pos {
            contig_kmer_positions.push(read_u32(&mut r)?);
        }

        let n_fl = read_u32(&mut r)? as usize;
        let mut flanks = Vec::with_capacity(n_fl);
        for _ in 0..n_fl {
            let lo0 = read_u64(&mut r)?;
            let lo1 = read_u64(&mut r)?;
            let hi0 = read_u64(&mut r)?;
            let hi1 = read_u64(&mut r)?;
            flanks.push(Flank128 { lo0, lo1, hi0, hi1 });
        }

        out.push(GenomeSketch {
            file_path,
            first_contig_name,
            total_len,
            n50,
            contig_lengths,
            k,
            c,
            m,
            markers,
            kmer_table,
            contig_kmer_offsets,
            contig_kmer_positions,
            flanks,
        });
    }

    Ok(out)
}
