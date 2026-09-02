# ColRfinder
 
ColRfinder is a colistin-resistance analysis pipeline built on top of
[NCBI AMRFinderPlus](https://github.com/ncbi/amr). It runs AMRFinderPlus
(and, for long-read assemblies, an ISfinder BLAST search) directly on a
directory of FASTA assemblies, then processes the results into per-sample
and cohort-level colistin resistance reports, including a dedicated check
for upstream disruption of `mgrB` that a purely sequence-level check would
miss.
 
However you install it (see below), you run it the same way:
 
```bash
ColRfinder \
    --organism Klebsiella_pneumoniae \
    --amrfinder_organism Klebsiella \
    --assembly_type short \
    --input_dir assemblies/ \
    --output_dir results/
```
 
## What it does
 
For every assembly in `--input_dir`:
 
| Step | Output | Description |
|------|--------|-------------|
| 0 | `annotation/<sample>_AMR.txt`, `annotation/<sample>_MUT.txt` (+ `_IS.txt` for long reads) | Run AMRFinderPlus (`-o` and `--mutation_all`), and ISfinder BLAST for long-read assemblies |
| 1 | `<sample>/non_synonymous_mut.txt` | Restrict to the colistin gene panel and drop synonymous mutations |
| 2 | `<sample>/cov_mut.txt` | Gene-level coverage summary for the colistin panel (fully-intact genes at 100% coverage dropped) |
| 3 | *(in-memory)* | Merge steps 1 + 2 into a four-column colistin table (`Element_symbol`, `Pct_coverage`, `Gene`, `Drug`) |
| 3b | *(in-memory)* | Add acquired colistin-resistance genes (e.g. `mcr`-like genes) from the full AMR report, skipping genes already present |
| 3c | `<sample>/mgrB_upstream_check.txt` | Flag contig breaks (short reads) or ISfinder hits (long reads) within 200 bp upstream of an otherwise-intact `mgrB` |
| 4 | *(in-memory)* | Apply the colistin exclusion list and coverage threshold |
| 5 | `<sample>/col_filtered_mut.txt` | Fold flagged mgrB upstream hits into the filtered colistin table and write the final per-sample report |
 
This is a colistin-only pipeline: there is no generic multi-drug
merge/filter stage, and no `merged_results.txt` or `filtered_mut.txt`
intermediate files are written. `col_filtered_mut.txt` is the only
per-sample resistance report produced.
 
Cohort-level outputs, written to `--output_dir` once every sample has been
processed:
 
- **`all_samples_col_type_summary.txt`** — the main final output. One row
  per sample: `Sample`, `Col_Type` (`ColR`/`ColS`), and `Mechanism` (a
  de-duplicated list of every hit found, `N/A` if `ColS`). This is the
  single file to check for a clear ColR/ColS call across a batch of
  samples. The call incorporates flagged mgrB upstream-disruption hits
  alongside sequence-level mutations/disruptions.
- `all_samples_col_filtered.txt` — every sample's `col_filtered_mut.txt`
  concatenated (samples with no hits are written as a single `N/A` row).
  Underlies the summary above; use this for the full per-hit detail
  (coverage, coordinates, exclusion status) behind each mechanism.
- `all_samples_mgrB_upstream_check.txt` — every sample's
  `mgrB_upstream_check.txt` concatenated (samples with no flagged hits are
  written as a single `N/A` row). A standalone view of just the mgrB
  upstream check, already folded into the two files above.
The organism gene panel and colistin exclusion list are embedded in
[`colrfinder/data.py`](colrfinder/data.py) -- edit that file directly to add
organisms or exclusion entries.
 
## Installation
 
```bash
git clone https://github.com/Genomics-and-Metagenomics-Unit-57357/ColRfinder.git
cd ColRfinder
chmod +x bin/ColRfinder
sudo ln -s "$(pwd)/bin/ColRfinder" /usr/local/bin/ColRfinder
cd ~ && ColRfinder --help         
```
 
## Usage
 
```
ColRfinder \
    --input_dir          <directory with FASTA assemblies (*.fasta/*.fa/*.fna)> \
    --organism            <organism name for the gene panel, e.g. Klebsiella_pneumoniae> \
    --assembly_type       short|long \
    --output_dir          <output directory> \
    [--amrfinder_organism <organism value for amrfinder -O flag, e.g. Klebsiella>] \
    [--is_db              <path to ISfinder BLAST nucleotide db>]  (required if --assembly_type long) \
    [--threads            <int, default 60>] \
    [--list]              list available organisms and exit \
    [--cov_threshold      <float, default 0>]
```
 
`--amrfinder_organism` is required: `--mutation_all` (used to produce
`*_MUT.txt`) only works when an organism is specified, since the
point-mutation database is organism-specific.
 
`--is_db` (an ISfinder nucleotide BLAST database) is required when
`--assembly_type long`, since contiguous long-read assemblies won't show a
contig break at an IS insertion site the way fragmented short-read
assemblies do -- the IS element has to be found directly by BLAST instead.
 
## Extending the gene panel / exclusion list
 
Everything the pipeline needs to know about organisms, gene panels, and
the colistin exclusion list lives in [`colrfinder/data.py`](colrfinder/data.py):
 
- `GENE_LIST_DATA` -- `{ organism: [gene, ...] }`
- `EXCLUSION_COLISTIN` -- `{ organism: [element_symbol, ...] }`
All three disruption-suffix variants (`_disrupted` / `_absent` /
`_disruption`) are normalised to a single canonical form at runtime, so any
of them can be used in `EXCLUSION_COLISTIN`.
 
To add a new organism, add its colistin gene panel to `GENE_LIST_DATA` and
its exclusion entries to `EXCLUSION_COLISTIN`. Use `--list` to print every
organism currently defined in either dict.
 
