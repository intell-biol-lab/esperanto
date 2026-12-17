//! Stage a separate, read-only coediting analysis. No classifier rescore.
use crate::evidence;
use anyhow::{ensure, Context, Result};
use clap::Args;
use esperanto_flow::samples::read_samples;
use esperanto_score::coedit::{self, Library, Panel};
use serde_json::json;
use std::path::{Path, PathBuf};

#[derive(Args)]
pub struct CoeditArgs {
    /// Sample sheet containing sample, bam and optional condition/metadata.
    #[arg(long)]
    samples: PathBuf,
    /// Matching indexed, uncompressed FASTA.
    #[arg(long)]
    fasta: PathBuf,
    /// Explicit tab-delimited chrom, left, right (1-based; same A or T reference).
    #[arg(
        long,
        required_unless_present = "sites_bed",
        conflicts_with = "sites_bed"
    )]
    pairs: Option<PathBuf>,
    /// Enumerate same-reference pairs from a one-base BED (e.g. joint candidates).
    #[arg(long)]
    sites_bed: Option<PathBuf>,
    /// Minimum inclusive separation for BED enumeration.
    #[arg(long, requires = "sites_bed")]
    min_gap: Option<i64>,
    /// Maximum inclusive separation for BED enumeration.
    #[arg(long, requires = "sites_bed")]
    max_gap: Option<i64>,
    /// Minimum informative templates for each site or pair.
    #[arg(long, default_value_t = 20)]
    min_depth: u64,
    /// Equal-library contrast, second condition minus first. No missing libraries allowed.
    #[arg(long, num_args = 2, value_names = ["BASELINE", "TEST"])]
    contrast: Option<Vec<String>>,
    /// Concurrent readers for full input hashing.
    #[arg(long, default_value_t = 1)]
    validation_threads: usize,
    /// New output directory.
    #[arg(long)]
    out: PathBuf,
}

fn index(bam: &Path) -> Result<PathBuf> {
    let candidates = [
        bam.with_added_extension("csi"),
        bam.with_extension("csi"),
        bam.with_added_extension("bai"),
        bam.with_extension("bai"),
    ];
    let mut indexes = candidates.into_iter().filter(|p| p.is_file());
    let index = indexes
        .next()
        .with_context(|| format!("no BAM index for {}", bam.display()))?;
    ensure!(
        indexes.next().is_none(),
        "ambiguous BAM index for {}",
        bam.display()
    );
    Ok(index)
}

pub fn run(a: CoeditArgs) -> Result<()> {
    ensure!(
        a.min_depth > 0 && a.validation_threads > 0,
        "min-depth and validation-threads must be positive"
    );
    ensure!(!a.out.try_exists()?, "coedit output already exists");
    let sheet = a.samples.canonicalize()?;
    let mut samples = read_samples(&sheet)?;
    samples.sort_by(|a, b| a.sample.cmp(&b.sample));
    let fasta = a.fasta.canonicalize()?;
    let fai = fasta.with_added_extension("fai");
    ensure!(fai.is_file(), "missing FASTA index");
    let mut paths = vec![sheet.clone(), fasta.clone(), fai, std::env::current_exe()?];

    let gaps = [a.min_gap.unwrap_or(5), a.max_gap.unwrap_or(50)];
    let input = a
        .pairs
        .as_ref()
        .or(a.sites_bed.as_ref())
        .context("missing panel")?
        .canonicalize()?;
    paths.push(input.clone());
    let panel = if a.pairs.is_some() {
        Panel::Pairs(&input)
    } else {
        Panel::Bed {
            path: &input,
            min_gap: gaps[0],
            max_gap: gaps[1],
        }
    };
    let mut libraries = Vec::new();
    for s in &samples {
        ensure!(
            s.candidates.is_none() && s.sites.is_none(),
            "coedit uses a single common panel; omit candidates and sites columns"
        );
        let bam = s.bam.as_deref().context("coedit requires BAM inputs")?;
        let idx = index(bam)?;
        paths.extend([bam.to_owned(), idx.clone()]);
        libraries.push(Library {
            name: &s.sample,
            bam,
            index: idx,
            condition: s.metadata.get("condition").map_or("", String::as_str),
        });
    }
    let contrast = a.contrast.as_ref().map(|v| [v[0].as_str(), v[1].as_str()]);
    let hashes = evidence::identities_parallel(&paths, a.validation_threads)?;
    let mut confirmed = read_samples(&sheet)?;
    confirmed.sort_by(|a, b| a.sample.cmp(&b.sample));
    ensure!(samples == confirmed, "sample sheet changed during setup");
    let parent = a
        .out
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    std::fs::create_dir_all(parent)?;
    let name = a
        .out
        .file_name()
        .context("output directory name required")?;
    let stage = parent.join(format!(
        ".{}.coedit-{}.tmp",
        name.to_string_lossy(),
        std::process::id()
    ));
    std::fs::create_dir(&stage)?;
    coedit::recount(&libraries, &fasta, panel, &stage, a.min_depth, contrast)?;
    ensure!(
        hashes == evidence::identities_parallel(&paths, a.validation_threads)?,
        "inputs changed during coedit"
    );
    evidence::write_json(&stage.join("samples.json"), &samples)?;
    evidence::write_json(
        &stage.join("provenance.json"),
        &json!({
            "schema_version":1,"software_version":env!("CARGO_PKG_VERSION"),
            "source_commit":env!("ESP_BUILD_GIT_SHA"),"worktree":env!("ESP_BUILD_WORKTREE"),
            "inputs_sha256":hashes,"fasta":fasta,"panel":input,"sample_sheet":sheet,
            "bed_gap_range":a.sites_bed.map(|_|gaps),"min_depth":a.min_depth,"contrast":contrast,
            "min_mapq":20,"min_bq":20,"excluded_flags":"0xf04",
            "modes":["base","strict","collapse"],
            "semantics":"Same-end RG/template evidence only. No model, pooling of counts, or editing calls."
        }),
    )?;
    let mut outputs = std::collections::BTreeMap::new();
    for p in evidence::files(&stage)? {
        outputs.insert(p.strip_prefix(&stage)?.to_path_buf(), evidence::hash(&p)?);
    }
    evidence::write_json(
        &stage.join("completion.json"),
        &json!({
            "schema_version":1,"status":"COMPLETE_COEDIT_RECOUNT","outputs_sha256":outputs,
            "input_identity_verified_after_recount":true
        }),
    )?;
    ensure!(
        !a.out.try_exists()?,
        "coedit destination appeared during recount"
    );
    std::fs::rename(&stage, &a.out)?;
    eprintln!("[coedit] template evidence: {}", a.out.display());
    Ok(())
}
