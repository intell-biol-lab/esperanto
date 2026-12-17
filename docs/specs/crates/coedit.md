# Coediting evidence

```sh
esperanto coedit --samples samples.tsv --fasta genome.fa \
  --pairs pairs.tsv --min-depth 20 --contrast WT KO --out comparison
esperanto coedit --samples samples.tsv --fasta genome.fa \
  --sites-bed sites.bed --min-gap 5 --max-gap 50 --out panel
```

Use the [common sheet](batch-joint.md) with `sample` and `bam`. Omit per-sample
`candidates` and `sites`. A contrast requires a `condition` column, both named
groups and no other groups. Donor, replicate, strand and batch fields are
metadata only. Supply coordinate-sorted BAMs with a single matching BAI or CSI
next to each resolved BAM and a matching uncompressed FASTA with its FAI.
Validate indexes against their data before analysis. Hashing detects file changes
but cannot establish that a supplied index or genome assembly is the correct one.
BAM sequence names and lengths must agree with the FASTA. No alias translation.

* Pair TSV has three tab-separated fields, optionally headed `chrom`, `left`,
  `right` on line one. Coordinates are 1-based and increasing, on one contig,
  without duplicate pairs. A pair requires two A or two T reference bases.
* BED uses zero-based, half-open single-base intervals. Each distinct A or T
  endpoint is quantified. All other bases cause an error. Pair enumeration
  uses the same reference letter and an inclusive genomic distance (default
  5 to 50 bases). Singletons remain in the site output. Very wide pair spans
  or dense panels can be expensive. The command opens one reader per sample.

## Observations

One template key combines the read group (empty when missing) with query name.
Paired /1 and /2 suffixes are normalized against end flags. Use unique template
names within each read group. Only aligned M, = or X blocks contribute. Skip
flags 0xf04, MAPQ below 20 and base quality below 20 or missing (255). Require
NH=1 if present. MAPQ 255 is accepted only with NH=1, including in strict mode.
Overlapping ends with discordant bases exclude that template at the position.
Matching ends count once. A pair requires one alignment covering both positions.
Opposite ends alone cannot contribute. Substitutions are genomic A>G or T>C.
These observations do not resolve transcript strand, genotype or mechanism.

* `sites.tsv` reports per-library reference and alternate template counts, other
  bases and conflicts. Depth is reference plus alternate. Fractions use this
  denominator with a descriptive 95% Wilson interval.
* `pairs.tsv` reports 00, 01, 10, 11 (left bit first, 1 means alternate).
  For n accepted templates, expected double count is (10+11)(01+11)/n using
  the corresponding cell counts. Excess per 10,000 is 10,000 times observed
  minus expected double count divided by n. The conditional columns are
  11/(10+11) and 01/(00+01). Conflict, other and mates-only exclusions are
  mutually exclusive in this order and repeated before sensitivity filters.
* `base` uses the above criteria. `strict` also requires both positions on a
  single-operation alignment, MAPQ and base quality at least 30 and five or
  more bases on each side. `collapse` independently keeps one base template
  per read group, read end, alignment start, same-contig mate start (otherwise
  -1) and orientation. First spanning end wins within a template. Minimum
  FNV-1a-64 of normalized name, then name, breaks ties between templates.
  Start collapse is a sensitivity analysis. It does not identify unique RNA
  molecules without molecular barcodes.
* `CONTIG_ABSENT` has missing counts. `NO_COVERAGE` has zero valid depth.
  `LOW_DEPTH` retains raw measurements below the minimum (default 20).
  At sufficient depth `OBSERVED` means at least one alternate or double
  alternate for the respective table. `NOT_OBSERVED` means zero observed.
  Undefined quantities are NA. None of these states establishes editing.
* Optional `contrasts.tsv` gives each library equal weight for mean excess,
  with delta equal to test minus baseline. Within a group the Mantel-Haenszel
  odds ratio is sum(00 × 11 / n) divided by sum(01 × 10 / n) over libraries.
  Informative libraries have a positive cross product on either diagonal.
  Each group estimate requires every library in that group to meet minimum
  depth. A zero denominator yields NA. No pseudocount, hypothesis test,
  donor matching or correction for confounding is applied.

Use a new output directory. `--validation-threads` bounds concurrent full-file
hashing (default 1). Check `completion.json`, `samples.json` and `provenance.json`
for the receipt, inputs, identities and parameters. Failed runs can retain a
hidden staging directory. Outputs include local paths and sample metadata.
This command never rescales or changes classifier scores or the mapping pipeline.
