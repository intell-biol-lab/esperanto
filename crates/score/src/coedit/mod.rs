//! Targeted same-read-end evidence from indexed RNA BAMs. Separate from scoring.
mod observations;
mod panel;
mod stats;
pub use panel::Panel;

use anyhow::{ensure, Context, Result};
use rust_htslib::bam::{IndexedReader, Read};
use stats::{excess, expected, number, ratio, wilson, Group};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

pub struct Library<'a> {
    pub name: &'a str,
    pub bam: &'a Path,
    pub index: std::path::PathBuf,
    pub condition: &'a str,
}

fn writer(dir: &Path, name: &str, header: &str) -> Result<BufWriter<File>> {
    let mut w = BufWriter::new(File::create_new(dir.join(name))?);
    writeln!(w, "{header}")?;
    Ok(w)
}

fn state(n: u64, alt: u64, min: u64) -> &'static str {
    if n == 0 {
        "NO_COVERAGE"
    } else if n < min {
        "LOW_DEPTH"
    } else if alt == 0 {
        "NOT_OBSERVED"
    } else {
        "OBSERVED"
    }
}
const MODES: [&str; 3] = ["base", "strict", "collapse"];

/// Write into a fresh staging directory. Contrast ordering is test minus reference.
pub fn recount(
    samples: &[Library<'_>],
    fasta: &Path,
    panel: Panel<'_>,
    out: &Path,
    min_depth: u64,
    contrast: Option<[&str; 2]>,
) -> Result<()> {
    ensure!(
        !samples.is_empty() && min_depth > 0,
        "positive min-depth and samples required"
    );
    let panel = panel::Targets::load(fasta, panel)?;
    let mut totals = [0; 2];
    let mut names = std::collections::BTreeSet::new();
    let mut readers = Vec::new();
    for s in samples {
        ensure!(
            !s.name.is_empty() && names.insert(s.name),
            "empty or duplicate sample"
        );
        let mut group = 0;
        if let Some([a, b]) = contrast {
            ensure!(
                a != b && !a.is_empty() && !b.is_empty() && [a, b].contains(&s.condition),
                "contrast requires two distinct conditions covering all samples"
            );
            group = usize::from(s.condition == b);
            totals[group] += 1;
        }
        let reader = IndexedReader::from_path_and_index(s.bam, s.index.as_path())?;
        let mut tids = std::collections::BTreeMap::new();
        for tid in 0..reader.header().target_count() {
            let chr = std::str::from_utf8(reader.header().tid2name(tid))?;
            ensure!(
                tids.insert(chr.to_owned(), tid).is_none(),
                "duplicate BAM contig {chr}"
            );
            let len = panel
                .lengths
                .get(chr)
                .with_context(|| format!("BAM contig {chr} absent from FASTA"))?;
            ensure!(
                reader.header().target_len(tid) == Some(*len as u64),
                "BAM/FASTA length mismatch at {chr}"
            );
        }
        readers.push((s, reader, group, tids));
    }
    ensure!(
        contrast.is_none() || !totals.contains(&0),
        "each contrast condition requires samples"
    );
    let mut singles = writer(
        out,
        "sites.tsv",
        "chrom\tpos\tref\talt\tsample\tdepth\tref_count\talt_count\tother\tconflict\t\
         alt_fraction\twilson_low\twilson_high\tstate",
    )?;
    let mut pairs = writer(
        out,
        "pairs.tsv",
        "chrom\tleft\tright\tref\talt\tsample\tmode\tn00\tn01\tn10\tn11\tn\texpected\t\
         excess_per_10k\tright_given_left\tright_without_left\tconflict\tother\tmates_only\tstate",
    )?;
    let mut changes = if contrast.is_some() {
        Some(writer(
            out, "contrasts.tsv",
            "chrom\tleft\tright\tmode\tbaseline\ttest\tbaseline_total\ttest_total\tbaseline_ready\t\
             test_ready\tbaseline_informative\ttest_informative\tbaseline_per_10k\ttest_per_10k\t\
             delta_per_10k\tbaseline_mh_or\ttest_mh_or",
        )?)
    } else {
        None
    };
    for (chrom, sites) in &panel.contigs {
        let mut start = 0;
        while start < sites.len() {
            // Each left endpoint is emitted once. Include every right partner in the fetch,
            // even when it falls beyond the last core position or across a splice.
            let mut stop = start + 1;
            while stop < sites.len()
                && stop - start < 256
                && sites[stop].pos - sites[stop - 1].pos <= 512
            {
                stop += 1;
            }
            let core = &sites[start..stop];
            let last = core
                .iter()
                .filter_map(|s| s.partners.last().copied())
                .max()
                .unwrap_or(0)
                .max(stop - 1);
            let mut groups = if contrast.is_some() {
                vec![[[Group::default(); 2]; 3]; core.iter().map(|s| s.partners.len()).sum()]
            } else {
                vec![]
            };
            for (lib, bam, g, tids) in &mut readers {
                let tid = tids.get(chrom).copied();
                let columns =
                    observations::fetch(bam, tid, &sites[start..=last]).with_context(|| {
                        format!("sample {} at {chrom}:{}", lib.name, sites[start].pos + 1)
                    })?;
                let mut pi = 0;
                for (i, s) in core.iter().enumerate() {
                    let (l, r, a) = (s.pos + 1, s.reference as char, s.alt() as char);
                    let [nref, nalt, other, conflict] = columns[i].counts(s.reference);
                    let depth = nref + nalt;
                    let (low, high) = wilson(nalt, depth);
                    let sample = lib.name;
                    if tid.is_none() {
                        writeln!(singles,
                            "{chrom}\t{l}\t{r}\t{a}\t{sample}\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tCONTIG_ABSENT"
                        )?;
                        for &j in &s.partners {
                            for mode in MODES {
                                writeln!(
                                    pairs,
                                    "{chrom}\t{l}\t{}\t{r}\t{a}\t{sample}\t{mode}\t\
                                     NA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tCONTIG_ABSENT",
                                    sites[j].pos + 1
                                )?;
                            }
                        }
                        continue;
                    }
                    writeln!(singles,
                        "{chrom}\t{l}\t{r}\t{a}\t{sample}\t{depth}\t{nref}\t{nalt}\t{other}\t{conflict}\t{}\t{}\t{}\t{}",
                        number(ratio(nalt, depth)), number(low), number(high),
                        state(depth, nalt, min_depth)
                    )?;
                    for &j in &s.partners {
                        let p = columns[i]
                            .pair(&columns[j - start], s.reference)
                            .with_context(|| {
                                format!("sample {sample} at {chrom}:{l}-{}", sites[j].pos + 1)
                            })?;
                        for (m, c) in [p.base, p.strict, p.collapse].into_iter().enumerate() {
                            let [rr, ra, ar, aa] = c;
                            let n = c.iter().sum();
                            let rejected = &p.excluded;
                            writeln!(pairs,
                                "{chrom}\t{l}\t{}\t{r}\t{a}\t{sample}\t{}\t{rr}\t{ra}\t{ar}\t{aa}\t{n}\t\
                                 {}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                                sites[j].pos + 1, MODES[m], number(expected(c)), number(excess(c)),
                                number(ratio(aa, ar + aa)), number(ratio(ra, rr + ra)),
                                rejected.conflict, rejected.other, rejected.mates_only,
                                state(n, aa, min_depth)
                            )?;
                            if contrast.is_some() {
                                groups[pi][m][*g].add(c, min_depth);
                            }
                        }
                        pi += 1;
                    }
                }
            }
            if let (Some(w), Some([a, b])) = (&mut changes, contrast) {
                let mut metrics = groups.iter();
                let [na, nb] = totals;
                for s in core {
                    for &j in &s.partners {
                        let row = metrics.next().expect("one contrast per target pair");
                        for (mode, [x, y]) in MODES.iter().zip(row) {
                            let left = x.mean(na);
                            let right = y.mean(nb);
                            let diff = left.zip(right).map(|(l, r)| r - l);
                            writeln!(w,
                                "{chrom}\t{}\t{}\t{mode}\t{a}\t{b}\t{na}\t{nb}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                                s.pos + 1, sites[j].pos + 1,
                                x.ready, y.ready, x.informative, y.informative,
                                number(left), number(right), number(diff),
                                number(x.odds(na)), number(y.odds(nb))
                            )?;
                        }
                    }
                }
            }
            start = stop;
        }
    }
    if let Some(mut w) = changes {
        w.flush()?;
    }
    pairs.flush()?;
    singles.flush()?;
    Ok(())
}
