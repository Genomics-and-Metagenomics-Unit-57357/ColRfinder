# ColRfinder

ColRfinder is an AMR mutation analysis pipeline built on top of
[NCBI AMRFinderPlus](https://github.com/ncbi/amr). It runs AMRFinderPlus
(and, for long-read assemblies, an ISfinder BLAST search) directly on a
directory of FASTA assemblies, then processes the results into per-sample
and cohort-level resistance reports -- with a dedicated workflow for
detecting colistin resistance, including upstream disruption of `mgrB`
that a purely sequence-level check would miss.

However you install it (see below), you run it the same way:

```bash
ColRfinder \
    --organism Klebsiella_pneumoniae \
    --amrfinder_organism Klebsiella \
    --drug COLISTIN \
    --assembly_type short \
    --input_dir assemblies/ \
    --output_dir results/
```

## What it does

For every assembly in `--input_dir`:

| Step | Output | Description |
|------|--------|-------------|
| 0 | `annotation/<sample>_AMR.txt`, `annotation/<sample>_MUT.txt` (+ `_IS.txt` for long reads) | Run AMRFinderPlus (`-o` and `--mutation_all`), and ISfinder BLAST for long-read assemblies |
| 1 | `<sample>/non_synonymous_mut.txt` | Drop synonymous mutations |
| 2 | `<sample>/cov_mut.txt` | Gene-level coverage summary |
| 3 | `<sample>/merged_results.txt` | Merge steps 1 + 2 |
| 3b | `<sample>/merged_results.txt` | Add acquired-resistance genes from the full AMR report |
| 3c | `<sample>/mgrB_upstream_check.txt` | Flag contig breaks / IS elements upstream of an otherwise-intact `mgrB` |
| 3d | `<sample>/merged_results.txt` | Fold flagged mgrB upstream hits in |
| 4 | `<sample>/filtered_mut.txt` | Apply the drug-specific exclusion list |
| 5 | `<sample>/col_filtered_mut.txt` | Extract colistin-relevant genes |
| 6 | `<sample>/col_filtered_mut.txt` | Fold flagged mgrB upstream hits into the colistin report |

Cohort-level outputs (`all_samples_filtered.txt`,
`all_samples_col_filtered.txt`, `all_samples_mgrB_upstream_check.txt`) are
written to `--output_dir` once every sample has been processed.

The organism gene panels and drug exclusion lists are embedded in
[`colrfinder/data.py`](colrfinder/data.py) -- edit that file directly to add
organisms or exclusion entries.

## Installation

```bash
git clone https://github.com/Genomics-and-Metagenomics-Unit-57357/ColRfinder.git
cd ColRfinder
chmod +x bin/ColRfinder
./bin/ColRfinder --help
```

To call it as `ColRfinder` from anywhere instead of `./bin/ColRfinder`,
symlink it onto your `PATH`. If a broken or outdated symlink already exists
at that location (e.g. from a previous attempt), remove it first:

```bash
ls -la /usr/local/bin/ColRfinder    # check what's there, if anything
sudo rm -f /usr/local/bin/ColRfinder
sudo ln -s "$(pwd)/bin/ColRfinder" /usr/local/bin/ColRfinder
cd ~ && ColRfinder --help            # confirm it works from any directory
```

## Usage

```
ColRfinder \
    --input_dir          <directory with FASTA assemblies (*.fasta/*.fa/*.fna)> \
    --organism            <organism name for the gene panel, e.g. Klebsiella_pneumoniae> \
    --drug                <drug name to select exclusion list, e.g. COLISTIN or TIGECYCLINE> \
    --assembly_type       short|long \
    --output_dir          <output directory> \
    [--amrfinder_organism <organism value for amrfinder -O flag, e.g. Klebsiella>] \
    [--is_db              <path to ISfinder BLAST nucleotide db>]  (required if --assembly_type long) \
    [--threads            <int, default 60>] \
    [--list]              list available organisms and exit \
    [--list_drugs]        list available drugs (exclusion lists) and exit \
    [--cov_threshold      <float, default 0>]
```

`--amrfinder_organism` is required: `--mutation_all` (used to produce
`*_MUT.txt`) only works when an organism is specified, since the
point-mutation database is organism-specific.

`--is_db` (an ISfinder nucleotide BLAST database) is required when
`--assembly_type long`, since contiguous long-read assemblies won't show a
contig break at an IS insertion site the way fragmented short-read
assemblies do -- the IS element has to be found directly by BLAST instead.

## Extending the gene panel / exclusion lists

Everything the pipeline needs to know about organisms, gene panels, and
drug-specific exclusion lists lives in [`colrfinder/data.py`](colrfinder/data.py):

- `GENE_LIST_DATA` -- `{ organism: [(drug, gene), ...] }`
- `EXCLUSION_COLISTIN` / `EXCLUSION_TIGECYCLINE` -- `{ organism: [element_symbol, ...] }`
- `EXCLUSION_REGISTRY` -- maps an upper-cased drug name to its exclusion dict

To add a new drug's exclusion list, create a new `EXCLUSION_<DRUG>` dict
following the same shape and register it in `EXCLUSION_REGISTRY`.

