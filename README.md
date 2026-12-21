# UltimaSTR: Ultima STR genotyper on Trillium

A port of Ultima Genomics' STR genotyper workflow to Trillium (miniwdl + Apptainer),
plus a multi-sample wrapper and the cohort analysis scripts used for the Vincent ASD
and TAY whole-genome cohorts (Tripathy lab).

## Provenance

| What | Source |
|---|---|
| Workflow | Ultimagen/healthomics-workflows, `workflows/str_genotyper`, v1.36.0 (commit b63ba98). The first commit of this repo is the unmodified upstream workflow. |
| Container | `docker://ultimagenomics/str_genotyper:1.1.0_da93d4a` (pulled to `containers/` by miniwdl) |
| Reference | Broad hg38 v0, `Homo_sapiens_assembly38.fasta` (+ .fai, .dict), copied from Ellie's UltimaCNV `references/` |
| Catalog | Broad str-analysis `variant_catalog_without_offtargets.GRCh38.json` (83 known disease loci) plus 3 sites from John: CA10/ERDA1 CAG chr17:51831667-51831730, PTCHD1 GCC chrX:23334787-23334820, DIP2B CAC chr12:50600894-50600939. 96 rows per person in the output because some loci have sub-variants. |
| CNV template | EllieHogan/UltimaCNV (structure only, nothing reused directly) |

### Changes from upstream
- `wdl/str_genotyper.wdl`: reference FASTA and index are plain `File` inputs (no S3 genome resources);
  the monitoring script is a `File`; new `parallel_loci` input passed as `--parallel-loci`, with
  `cpu = threads * parallel_loci` (the tool otherwise uses every CPU on the node).
- `wdl/tasks/globals.wdl`: default monitoring script path and container tag for Trillium.
- `wdl/multi_sample_str_genotyper.wdl` (new): scatters the single-sample workflow over a sample sheet
  and picks the male or female catalog per person.
- `scripts/prep/make_catalogs.py` (new): builds `<prefix>.female.json`, `<prefix>.male.json` (chrX/chrY loci
  marked `"Haploid": true`) and `<prefix>.loci.tsv` (thresholds) from a Broad-style catalog.
- `repeat_units.tsv`: locus, motif and number of repeat units in the hg38 reference, per catalog site.

## Layout

```
wdl/              ported workflow (str_genotyper.wdl), multi-sample wrapper, tasks/globals.wdl
scripts/prep/     catalogs, sample sheets, sex inference, collecting outputs
scripts/analysis/ cohort table, filters, site quality, tiers, read-level checks
scripts/figures/  figures, HTML viewer, read slices and pileups
docs/             upstream workflow documentation
catalogs/         variant catalogs actually used (male/female) + thresholds
input_templates/  example miniwdl inputs
sample_exclusions.tsv, repeat_units.tsv, miniwdl.cfg
```

## Running it

Run from your own copy, not from someone else's folder: miniwdl writes run folders and a call
cache next to the repo.

```bash
git clone https://github.com/erinkim16/UltimaSTR.git $SCRATCH/UltimaSTR && cd $SCRATCH/UltimaSTR
python3 -m venv wdl-env && source wdl-env/bin/activate && pip install miniwdl
# references/: copy the hg38 FASTA/.fai/.dict and monitor_1.0.sh here (gitignored, large)
python3 scripts/prep/make_catalogs.py --catalog catalogs/<catalog>.json --prefix catalogs/<prefix>
```

`miniwdl.cfg` and `wdl/tasks/globals.wdl` point at `/scratch/seokim/UltimaSTR`. In your own copy,
either edit those paths or override them:

```bash
export MINIWDL__SINGULARITY__IMAGE_CACHE=$SCRATCH/UltimaSTR/containers
export MINIWDL__CALL_CACHE__DIR=$SCRATCH/UltimaSTR/wdl_cache
sed -i "s#/scratch/seokim/UltimaSTR#$SCRATCH/UltimaSTR#" wdl/tasks/globals.wdl   # monitor script path
```

Inputs: copy `input_templates/multi_sample_inputs.example.json` and fill in the paths.

Sample sheet: tab-separated, no header, `sample_id  cram  crai  sex(M|F)`.
- Vincent ASD: `scripts/prep/build_vincent_samplesheet.py` (sex from Ellie's `sample_sex.tsv`; skips the
  people listed in `sample_exclusions.tsv`).
- TAY: `scripts/prep/infer_sex_crai.py` (sex from CRAM index bytes; calibrated on Vincent, 41/41 agree with
  Ellie's labels) then `scripts/prep/build_samplesheet.py` (merged CRAM if one exists, else the single run).

```bash
miniwdl run wdl/multi_sample_str_genotyper.wdl -i <inputs>.json --cfg miniwdl.cfg \
  samples_tsv=$PWD/samples.tsv threads=2 parallel_loci=4 --dir runs/<cohort>/
bash scripts/prep/collect_str_outputs.sh runs/<cohort>/_LAST results/<cohort>
```

Resources: 2 threads x 4 parallel loci was fastest in testing. The 40-person Vincent run took
about 5 minutes in a 16-core OnDemand session.

Known issue: the tool's `--locus` option is broken in 1.1.0_da93d4a. To test a few loci, make a
subset catalog instead.

## Analysis scripts (run in this order)

All in `scripts/analysis/` unless noted; run them from the repo root (default paths are relative to it).

| Step | Script | Output |
|---|---|---|
| 1 | `summarize_str.py --results results/<cohort> --loci catalogs/<prefix>.loci.tsv` | `<cohort>_str_calls.tsv`, one row per person x site, flagged against Broad thresholds |
| 2 | `filter_leads.py` | `.filtered.tsv`, `.leads.tsv`: demotes sites where >50% of the cohort is flagged; John's sites become leads via the cohort top 5% |
| 3 | `site_quality.py` | `site_quality.tsv`: % of people fully spanned per site |
| 4 | `cohort_distributions.py` | `cohort_distributions.tsv`: cohort spread of exactly measured alleles |
| 5 | `tier_leads.py` | `.tiered.tsv`: tier 1-3 by read evidence (rules in the script docstring) |
| 6 | `read_summary.py` | read-level check of a lead (`--pair SAMPLE:LOCUS`) or a site (`--cohort LOCUS`) |
| - | `scripts/figures/`: `make_viewer.py`, `make_figures.py`, `make_talk_figures.py`, `slice_str.sh`, `make_read_pileup.py` | HTML viewer, figures, read slices for JBrowse |

The tier and spanning rules are judgment calls, documented in each script's docstring.

## Cohorts and data locations (Trillium)

| | Vincent ASD | TAY |
|---|---|---|
| Input CRAMs | `/project/rrg-shreejoy/ehogan/Vincent_ASD/Vincent_WGS/`; merged CRAMs for 9 re-sequenced people in `/scratch/ehogan/wgs_processing/SNV/results/Vincent_ASD_v2/merged-samples/` | merged: `/scratch/ehogan/wgs_processing/SNV/results/TAY/merged-samples/`; raw runs: `/scratch/ehogan/tay_wgs/raw` |
| Sex | `/scratch/ehogan/wgs_processing/SNV/results/Vincent_ASD_v2/sample_sex.tsv` | inferred with `infer_sex_crai.py` |
| People | 42 sequenced, 40 run (see `sample_exclusions.tsv`) | 298 IDs; 91 with merged CRAMs |
| Status | done (2026-11-16) | sample sheet for the 91 merged people built; genotyper not run yet. Raw runs (206 single-run people) and demographics are now readable; their sample sheet is next |
| Results | `results/Vincent_ASD/`; miniwdl run folders in `runs/Vincent_ASD/` (gitignored) | ID lists and sample sheet in `runs/TAY/` (gitignored) |

Results and run folders are on scratch, which is purged. Copy finished results to
`/project/rrg-shreejoy/`.

## Data handling

Nothing participant-level is committed: `results/`, `runs/`, `slices/`, `figures/`, the
`*_str_calls*.tsv` tables and `str_viewer.html` are gitignored. Figures and slides that leave
the lab use `make_figures.py --anon`.

## Caveats

- Flags are leads, not diagnoses. Lower bounds (`>=N`) are treated as N.
- FMR1 and AFF2 are almost never spanned in this data (flanking-only in 37/40 and 31/40), so
  Fragile X can't be assessed.
- Flanking-only polyalanine (GCN) lower bounds (FOXL2, RUNX2, HOXA13, ARX) are likely GC-content artifacts.
- RFC1 disease is a motif change (AAAAG to AAGGG) that the tool doesn't assess.
