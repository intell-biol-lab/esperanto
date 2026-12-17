//! Per-template calls in a bounded set of target columns.
use super::panel::Site;
use anyhow::{bail, ensure, Result};
use rust_htslib::{
    bam::{
        self,
        record::{Aux, Cigar},
        Read,
    },
    errors::Error::BamAuxTagNotFound,
};
use std::collections::HashMap;

#[derive(Hash, PartialEq, Eq, Clone, PartialOrd, Ord)]
struct Key {
    group: Vec<u8>,
    name: Vec<u8>,
}

#[derive(Clone, Copy, Default, PartialEq, Eq, Hash)]
struct Start(i64, i64, bool);

#[derive(Default)]
struct Obs {
    bases: u8,
    ends: u8,
    strict: u8,
    starts: [Start; 3],
    alignment: [u64; 3],
}
impl Obs {
    fn conflict(&self) -> bool {
        self.bases.count_ones() > 1
    }
}
#[derive(Default)]
pub(super) struct Column(HashMap<Key, Obs>);

fn template(r: &bam::Record, end: usize) -> Result<Key> {
    let group = match r.aux(b"RG") {
        Ok(Aux::String(s)) => s.as_bytes().to_vec(),
        Err(BamAuxTagNotFound) => vec![],
        _ => bail!("invalid read group"),
    };
    let name = r.qname();
    ensure!(!name.is_empty() && name != b"*", "missing query name");
    let name = if end < 2 && name.len() > 2 && (name.ends_with(b"/1") || name.ends_with(b"/2")) {
        ensure!(
            name[name.len() - 1] == b'1' + end as u8,
            "mate suffix and flags disagree"
        );
        &name[..name.len() - 2]
    } else {
        name
    };
    Ok(Key {
        group,
        name: name.to_vec(),
    })
}
fn eligible(r: &bam::Record) -> Result<bool> {
    if r.flags() & 0xf04 != 0 || r.mapq() < 20 || r.seq_len() == 0 {
        return Ok(false);
    }
    Ok(match r.aux(b"NH") {
        Ok(Aux::U8(1) | Aux::U16(1) | Aux::U32(1) | Aux::I8(1) | Aux::I16(1) | Aux::I32(1)) => true,
        Err(BamAuxTagNotFound) => r.mapq() != 255,
        Ok(_) => false,
        Err(e) => return Err(e.into()),
    })
}

fn observe(r: &bam::Record, alignment: u64, sites: &[Site], cols: &mut [Column]) -> Result<()> {
    if !eligible(r)? {
        return Ok(());
    }
    let end = match r.flags() & 0xc0 {
        0x40 => 0,
        0x80 => 1,
        0 => 2,
        _ => bail!("ambiguous read end"),
    };
    let start = Start(
        r.pos(),
        if r.tid() == r.mtid() { r.mpos() } else { -1 },
        r.is_reverse(),
    );
    let mut key = None;
    let mut pos = r.pos();
    let mut q = 0usize;
    let cigar = r.cigar();
    let seq = r.seq();
    for op in cigar.iter() {
        let len = op.len() as usize;
        ensure!(len > 0, "zero-length CIGAR operation");
        match op {
            Cigar::Match(_) | Cigar::Equal(_) | Cigar::Diff(_) => {
                ensure!(q + len <= seq.len(), "CIGAR exceeds sequence");
                let first = sites.partition_point(|s| s.pos < pos);
                for j in first..sites.len() {
                    let offset = (sites[j].pos - pos) as usize;
                    if offset >= len {
                        break;
                    }
                    let bq = r.qual()[q + offset];
                    if !(20..=254).contains(&bq) {
                        continue;
                    }
                    let id = match &key {
                        Some(id) => id,
                        None => key.insert(template(r, end)?),
                    };
                    let obs = cols[j].0.entry(id.clone()).or_default();
                    let flag = 1u8 << end;
                    ensure!(
                        obs.ends & flag == 0,
                        "duplicate primary end at target within a read group"
                    );
                    obs.ends |= flag;
                    obs.starts[end] = start;
                    obs.alignment[end] = alignment;
                    obs.bases |= match seq.encoded_base(q + offset) {
                        0 => alleles(sites[j].reference).0, // BAM "=" denotes the reference
                        b @ (1 | 2 | 4 | 8) => b,
                        _ => 16,
                    };
                    if bq >= 30
                        && r.mapq() >= 30
                        && cigar.len() == 1
                        && offset >= 5
                        && len - offset > 5
                    {
                        obs.strict |= flag;
                    }
                }
                q += len;
                pos += len as i64;
            }
            Cigar::Ins(_) | Cigar::SoftClip(_) => q += len,
            Cigar::Del(_) | Cigar::RefSkip(_) => pos += len as i64,
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    ensure!(q == seq.len(), "CIGAR and sequence length differ");
    Ok(())
}

pub(super) fn fetch(
    bam: &mut bam::IndexedReader,
    tid: Option<u32>,
    sites: &[Site],
) -> Result<Vec<Column>> {
    let mut columns: Vec<_> = sites.iter().map(|_| Column::default()).collect();
    if let Some(tid) = tid {
        bam.fetch((tid, sites[0].pos, sites.last().unwrap().pos + 1))?;
        let mut record = bam::Record::new();
        let mut alignment = 0;
        while let Some(result) = bam.read(&mut record) {
            alignment += 1;
            result?;
            observe(&record, alignment, sites, &mut columns)?;
        }
    }
    Ok(columns)
}

#[derive(Default)]
pub(super) struct Rejected {
    pub conflict: u64,
    pub other: u64,
    pub mates_only: u64,
}
#[derive(Default)]
pub(super) struct Pairs {
    pub base: [u64; 4],
    pub strict: [u64; 4],
    pub collapse: [u64; 4],
    pub excluded: Rejected,
}

// A fixed FNV-1a order avoids choosing a representative by observed allele or traversal order.
fn rank(name: &[u8]) -> u64 {
    name.iter().fold(14695981039346656037, |v, b| {
        (v ^ u64::from(*b)).wrapping_mul(1099511628211)
    })
}

fn alleles(reference: u8) -> (u8, u8) {
    if reference == b'A' {
        (1, 4)
    } else {
        (8, 2)
    }
}
impl Column {
    pub fn counts(&self, reference: u8) -> [u64; 4] {
        let (base, alt) = alleles(reference);
        let mut counts = [0; 4];
        for obs in self.0.values() {
            let k = if obs.conflict() {
                3
            } else if obs.bases == base {
                0
            } else if obs.bases == alt {
                1
            } else {
                2
            };
            counts[k] += 1;
        }
        counts
    }
    pub fn pair(&self, right: &Self, reference: u8) -> Result<Pairs> {
        let mut p = Pairs::default();
        let mut chosen = HashMap::new();
        let (base, alt) = alleles(reference);
        for (key, a) in &self.0 {
            let Some(b) = right.0.get(key) else { continue };
            // A shared QNAME/end is insufficient when primary names collide.
            let common = a.ends & b.ends;
            for end in 0..3 {
                ensure!(
                    common & (1 << end) == 0 || a.alignment[end] == b.alignment[end],
                    "distinct primary alignments share the same template and end"
                );
            }
            if a.conflict() || b.conflict() {
                p.excluded.conflict += 1;
                continue;
            }
            if [a.bases, b.bases].iter().any(|&m| m != base && m != alt) {
                p.excluded.other += 1;
                continue;
            }
            if common == 0 {
                p.excluded.mates_only += 1;
                continue;
            }
            let k = 2 * usize::from(a.bases == alt) + usize::from(b.bases == alt);
            p.base[k] += 1;
            if a.strict & b.strict != 0 {
                p.strict[k] += 1;
            }
            let end = common.trailing_zeros() as usize;
            let bucket = (&key.group, end, a.starts[end]);
            let candidate = (rank(&key.name), &key.name, k);
            let best = chosen.entry(bucket).or_insert(candidate);
            if candidate < *best {
                *best = candidate;
            }
        }
        for (_, _, k) in chosen.into_values() {
            p.collapse[k] += 1;
        }
        Ok(p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;
    fn read(pos: i64, bases: &[u8]) -> bam::Record {
        let mut r = bam::Record::new();
        r.set(
            b"x",
            Some(&CigarString(vec![Cigar::Match(bases.len() as u32)])),
            bases,
            &vec![35; bases.len()],
        );
        r.set_pos(pos);
        r.set_flags(0);
        r.set_mapq(60);
        r
    }
    fn targets() -> [Site; 2] {
        [5, 25].map(|pos| Site {
            pos,
            reference: b'A',
            partners: vec![],
        })
    }
    #[test]
    fn equal_sequence_code_is_reference() {
        let mut cols = [Column::default(), Column::default()];
        observe(&read(0, &[b'='; 31]), 1, &targets(), &mut cols).unwrap();
        assert_eq!(cols[0].pair(&cols[1], b'A').unwrap().base, [1, 0, 0, 0]);
    }
    #[test]
    fn two_alignments_cannot_synthesize_a_spanning_read() {
        let mut cols = [Column::default(), Column::default()];
        observe(&read(0, &[b'G'; 11]), 1, &targets(), &mut cols).unwrap();
        observe(&read(20, &[b'G'; 11]), 2, &targets(), &mut cols).unwrap();
        assert!(cols[0].pair(&cols[1], b'A').is_err());
    }
}
