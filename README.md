# ColRfinder
 
ColRfinder is a colistin-resistance analysis pipeline built on top of
[NCBI AMRFinderPlus](https://github.com/ncbi/amr). It runs AMRFinderPlus
(and, for long-read assemblies, an ISfinder BLAST search) directly on a
directory of FASTA assemblies, then processes the results into per-sample
and cohort-level colistin resistance reports, including a dedicated check
for `mgrB` promoter that a purely sequence-level check would
miss.
 
## Installation

```bash
git clone https://github.com/Genomics-and-Metagenomics-Unit-57357/ColRfinder.git
cd ColRfinder
chmod +x bin/ColRfinder
sudo ln -s "$(pwd)/bin/ColRfinder" /usr/local/bin/ColRfinder
cd ~ && ColRfinder --help
```

## Usage

```bash
ColRfinder \
    --organism Klebsiella_pneumoniae \
    --amrfinder_organism Klebsiella \
    --input_dir assemblies/ \
    --output_dir results/
```

`--input_dir` is a folder of assemblies (`.fasta`, `.fa` or `.fna`). The file name without the extension is used as the sample name.

### Reusing earlier output

If AMRFinderPlus has already been run, give its output instead of the assemblies. The folder needs `<sample>_AMR.txt` and `<sample>_MUT.txt` for each sample:

```bash
ColRfinder \
    --organism Klebsiella_pneumoniae \
    --annotation_dir annotation/ \
    --output_dir results/
```

Without assemblies the *mgrB* locus check is skipped. To keep it, add `--input_dir assemblies/` (AMRFinderPlus is still skipped), or pass the file from an earlier run with `--locus_file results/all_samples_mgrB_locus_check.txt`.

## What it does

For every assembly in `--input_dir`:

| Step | Output | Description |
|------|--------|-------------|
| 0 | `annotation/<sample>_AMR.txt`, `annotation/<sample>_MUT.txt` | Run AMRFinderPlus (`-o` and `--mutation_all`). Skipped with `--annotation_dir`. |
| 1 | `<sample>/non_synonymous_mut.txt` | Restrict to the colistin gene panel and drop synonymous mutations |
| 2 | `<sample>/cov_mut.txt` | Gene-level coverage summary for the colistin panel (fully intact genes at 100% coverage dropped) |
| 3 | *(in memory)* | Merge steps 1 and 2 into a four-column colistin table (`Element_symbol`, `Pct_coverage`, `Gene`, `Drug`) |
| 3b | *(in memory)* | Add acquired colistin-resistance genes (e.g. `mcr`) from the full AMR report, skipping genes already present |
| 3c | `<sample>/mgrB_locus_check.txt` | BLAST the *mgrB* promoter and gene against the assembly. Report promoter differences, insertions and truncations, and name the inserted IS element using ISfinder. Skipped without assemblies. |
| 4 | *(in memory)* | Add the locus check findings to the colistin table as features |
| 5 | `<sample>/col_filtered_mut.txt` | Apply the evidence filter, exclusion list and ColS list, then write the final per-sample report with a `Verdict` for each feature |

Once every sample has been processed, the cohort files described under [Output](#output) are written to `--output_dir`.

## Options

| Option | Description |
|--------|-------------|
| `--organism` | Required. Organism for the gene panel and lists, for example `Klebsiella_pneumoniae`. |
| `--output_dir` | Required. Output directory. |
| `--input_dir` | Assemblies to analyse. Required unless `--annotation_dir` is given. |
| `--annotation_dir` | Existing AMRFinderPlus output. AMRFinderPlus is not run. |
| `--amrfinder_organism` | Organism for AMRFinderPlus, for example `Klebsiella`. Required whenever AMRFinderPlus runs. |
| `--locus_file` | A previous `all_samples_mgrB_locus_check.txt`. The locus check is not repeated. |
| `--gfa_dir` | Assembly graphs, one `<sample>.gfa` per assembly. Lets the IS element be named in short-read assemblies. Segment names must match the contig names. |
| `--is_db` | Your own ISfinder BLAST database. Not needed, ISfinder is included and built automatically on first use. |
| `--no_is_db` | Do not name inserted IS elements. |
| `--exclusion_file` | Replace the built-in exclusion list. Plain text, one feature per line (`#` for comments), or a `.tsv`/`.csv` with an `Element_symbol` column. |
| `--cols_list_file` | Replace the built-in ColS list. One feature per line. A line with ` + ` means every feature in it must be present. |
| `--no_exclusion_list` | Run without the exclusion list. |
| `--no_cols_list` | Run without the ColS list. |
| `--no_lists` | Run without either list. |
| `--promoter_window` | Distance upstream of the transcription start (bp) within which an *mgrB* promoter difference counts. Default 60, 0 for no limit. |
| `--gate_promoter_lesion` | Also apply the promoter window to promoter insertions and truncations. |
| `--threads` | Threads for AMRFinderPlus. Default 60. |
| `--list` | List the available organisms and exit. |
| `--version` | Show the version and exit. |

## Output

The main result is `all_samples_col_type_summary.txt`, with one row per sample:

| Column | Description |
|--------|-------------|
| `Sample` | Sample name |
| `Col_Type` | `ColR` or `ColS` |
| `Mechanism` | The changes behind a ColR call. `N/A` for ColS. |
| `mgrB_cancelled_by` | The PhoP/PhoQ change that cancelled an *mgrB* lesion in this sample, or `-`. |

Other files in `--output_dir`:

| File | Description |
|------|-------------|
| `all_samples_col_filtered.txt` | Every colistin feature found in every sample, with a `Verdict` column explaining whether it counted (`EVIDENCE`) or why not (`EXCLUDED`, `CANCELLED_BY_COLS_LIST`, `LOF_NOT_EVIDENCE`, `OUTSIDE_60BP_WINDOW`, and others). |
| `all_samples_mgrB_locus_check.txt` | Result of the *mgrB* locus check per sample: promoter and gene status, insertion site, target-site duplication and the IS element. |
| `all_samples_Col_annotation.txt` | Raw colistin features per sample before any filtering. |
| `exclusion_list_used.txt`, `cols_list_used.txt` | The lists applied in this run. |
| `<sample>/` | Per-sample tables. |
| `annotation/` | AMRFinderPlus output, when it was run. |

## Docker

```bash
docker build -t colrfinder:latest .

docker run --rm \
    -v "$PWD/assemblies:/data/input" \
    -v "$PWD/results:/data/output" \
    colrfinder:latest \
    --input_dir /data/input \
    --output_dir /data/output \
    --organism Klebsiella_pneumoniae \
    --amrfinder_organism Klebsiella
```

The image includes AMRFinderPlus, BLAST+ and ISfinder. For `--gfa_dir`, mount the graphs (`-v "$PWD/graphs:/data/gfa"`) and use `--gfa_dir /data/gfa`.
