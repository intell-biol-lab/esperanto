//! Resolve endpoints once. Internally all positions are zero based.
use anyhow::{ensure, Context, Result};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::{BufReader, Read, Seek, SeekFrom},
    path::Path,
};

pub enum Panel<'a> {
    Pairs(&'a Path),
    Bed {
        path: &'a Path,
        min_gap: i64,
        max_gap: i64,
    },
}

pub(super) struct Site {
    pub pos: i64,
    pub reference: u8,
    pub partners: Vec<usize>,
}
impl Site {
    pub fn alt(&self) -> u8 {
        if self.reference == b'A' {
            b'G'
        } else {
            b'C'
        }
    }
}

type Coordinates = BTreeMap<String, BTreeSet<i64>>;

pub(super) struct Targets {
    pub lengths: BTreeMap<String, i64>,
    pub contigs: BTreeMap<String, Vec<Site>>,
}

impl Targets {
    pub fn load(fasta: &Path, panel: Panel<'_>) -> Result<Self> {
        let mut lengths = BTreeMap::new();
        // Read the existing index directly. Automatic index creation would modify inputs.
        let mut fa = BufReader::new(std::fs::File::open(fasta)?);
        let mut marker = [0u8];
        fa.read_exact(&mut marker)?;
        ensure!(marker == [b'>'], "coedit requires uncompressed FASTA");
        let mut layout = BTreeMap::new();
        for row in std::fs::read_to_string(fasta.with_added_extension("fai"))?.lines() {
            let mut fields = row.split('\t');
            let name = fields.next().context("missing FASTA contig")?;
            let length = fields
                .next()
                .context("missing FASTA length")?
                .parse::<i64>()?;
            let offset = fields
                .next()
                .context("missing FASTA offset")?
                .parse::<u64>()?;
            let bases = fields
                .next()
                .context("missing line length")?
                .parse::<u64>()?;
            let width = fields
                .next()
                .context("missing line width")?
                .parse::<u64>()?;
            ensure!(
                bases > 0 && width >= bases && width - bases <= 2,
                "invalid FASTA index layout"
            );
            layout.insert(name.to_owned(), (offset, bases, width));
            ensure!(
                !name.is_empty() && length > 0 && lengths.insert(name.to_owned(), length).is_none(),
                "invalid or duplicate FASTA sequence {name}"
            );
        }

        let mut endpoints = Coordinates::new();
        let mut pairs: BTreeMap<String, BTreeSet<(i64, i64)>> = BTreeMap::new();
        let (path, range) = match panel {
            Panel::Pairs(p) => (p, None),
            Panel::Bed {
                path,
                min_gap,
                max_gap,
            } => {
                ensure!(
                    min_gap > 0 && min_gap <= max_gap,
                    "require 0 < min-gap <= max-gap"
                );
                (path, Some((min_gap, max_gap)))
            }
        };
        for (i, row) in std::fs::read_to_string(path)?.lines().enumerate() {
            if row.is_empty() || row.starts_with('#') {
                continue;
            }
            if range.is_none() && i == 0 && row == "chrom\tleft\tright" {
                continue;
            }
            if range.is_some() && (row.starts_with("track ") || row.starts_with("browser ")) {
                continue;
            }
            let mut fields = row.split('\t');
            let chrom = fields.next().context("missing contig")?;
            let len = *lengths
                .get(chrom)
                .with_context(|| format!("contig {chrom} absent from FASTA"))?;
            let a = fields
                .next()
                .context("missing left coordinate")?
                .parse::<i64>()?;
            let b = fields
                .next()
                .context("missing right coordinate")?
                .parse::<i64>()?;
            ensure!(
                a >= 0 && a < b && b <= len,
                "invalid coordinates at row {}",
                i + 1
            );
            let set = endpoints.entry(chrom.to_owned()).or_default();
            if range.is_some() {
                ensure!(b - a == 1, "coedit BED requires one-base intervals");
            } else {
                ensure!(
                    a > 0 && fields.next().is_none(),
                    "pairs must be chrom, left, right (1-based)"
                );
                ensure!(
                    pairs
                        .entry(chrom.to_owned())
                        .or_default()
                        .insert((a - 1, b - 1)),
                    "duplicate site pair at row {}",
                    i + 1
                );
                set.insert(a - 1);
            }
            set.insert(b - 1);
        }
        ensure!(!endpoints.is_empty(), "empty coedit panel");
        let mut contigs = BTreeMap::new();
        for (chrom, positions) in endpoints {
            let mut sites = Vec::with_capacity(positions.len());
            for pos in positions {
                let (offset, bases, width) = layout[&chrom];
                let p = pos as u64;
                let byte = (p / bases)
                    .checked_mul(width)
                    .and_then(|x| x.checked_add(offset))
                    .and_then(|x| x.checked_add(p % bases))
                    .context("FASTA offset overflow")?;
                fa.seek(SeekFrom::Start(byte))?;
                fa.read_exact(&mut marker)?;
                let reference = marker[0].to_ascii_uppercase();
                ensure!(
                    matches!(reference, b'A' | b'T'),
                    "expected A or T at {chrom}:{}",
                    pos + 1
                );
                sites.push(Site {
                    pos,
                    reference,
                    partners: Vec::new(),
                });
            }
            if let Some((min, max)) = range {
                for i in 0..sites.len() {
                    for j in i + 1..sites.len() {
                        let gap = sites[j].pos - sites[i].pos;
                        if gap > max {
                            break;
                        }
                        if gap >= min && sites[i].reference == sites[j].reference {
                            sites[i].partners.push(j);
                        }
                    }
                }
            } else {
                for &(a, b) in &pairs[&chrom] {
                    let index = |p| {
                        sites
                            .binary_search_by_key(&p, |s| s.pos)
                            .expect("endpoint inserted above")
                    };
                    let (i, j) = (index(a), index(b));
                    ensure!(
                        sites[i].reference == sites[j].reference,
                        "mixed reference directions at {chrom}:{}-{}",
                        a + 1,
                        b + 1
                    );
                    sites[i].partners.push(j);
                }
            }
            contigs.insert(chrom, sites);
        }
        Ok(Self { lengths, contigs })
    }
}
