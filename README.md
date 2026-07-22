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

Pick **one** of the following. All three give you the exact same `ColRfinder`
command shown above.

> **Note:** git does not always preserve the executable bit on scripts. After
> cloning, run `chmod +x bin/ColRfinder docker/ColRfinder wrapper.sh` once
> (each option below includes this step where it's needed) -- otherwise
> you'll see `Permission denied` when trying to run the scripts directly.

### Option A: pip install (native, no Docker)

Requires [AMRFinderPlus](https://github.com/ncbi/amr/wiki) and
[BLAST+](https://www.ncbi.nlm.nih.gov/books/NBK569861/) already on `PATH`
(e.g. `conda install -c bioconda ncbi-amrfinderplus blast`), and the
AMRFinderPlus database downloaded once via `amrfinder_update`.

```bash
git clone https://github.com/Genomics-and-Metagenomics-Unit-57357/ColRfinder.git
cd ColRfinder
pip install .
ColRfinder --help
```

`pip install .` puts a `ColRfinder` executable on your `PATH` automatically
(typically in your Python environment's `bin/`, e.g. `~/miniconda3/bin` or
`~/.local/bin`) -- no `chmod` or symlinking needed for this option.

### Option B: run from a repo checkout, no install

Same PATH requirements as Option A, but skips `pip install` entirely:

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

### Option C: Docker, but still typed as a plain command

Use this if you don't want to install AMRFinderPlus/BLAST+ yourself --
they ship inside the image. Build the image once, then install the small
host-side launcher (`docker/ColRfinder`) on your `PATH`; it transparently
turns your `ColRfinder ...` invocation into the equivalent `docker run`
call, bind-mounting `--input_dir`, `--output_dir`, and `--is_db` for you.

```bash
git clone https://github.com/Genomics-and-Metagenomics-Unit-57357/ColRfinder.git
cd ColRfinder
docker build -t colrfinder:latest .
chmod +x docker/ColRfinder

ls -la /usr/local/bin/ColRfinder    # check what's there, if anything
sudo rm -f /usr/local/bin/ColRfinder
sudo ln -s "$(pwd)/docker/ColRfinder" /usr/local/bin/ColRfinder

cd ~
ColRfinder --list
ColRfinder \
    --organism Klebsiella_pneumoniae --amrfinder_organism Klebsiella \
    --drug COLISTIN --assembly_type short \
    --input_dir assemblies/ --output_dir results/
```

No `docker run` typing required after that -- `docker/ColRfinder` finds
`--input_dir`/`--output_dir`/`--is_db` in your arguments, mounts them into
the container, and runs it as your own user so output files aren't
root-owned. It looks for an image called `colrfinder:latest` by default;
override with `COLRFINDER_IMAGE` if you tagged it differently.

If you'd rather call docker yourself instead of using the launcher, that
still works (the container's `ENTRYPOINT` is `wrapper.sh`, which checks the
AMRFinderPlus database is present before handing arguments to `ColRfinder`
inside the container):

```bash
docker run --rm \
    -v /path/to/assemblies:/data/input \
    -v /path/to/results:/data/output \
    colrfinder:latest \
    --input_dir /data/input --output_dir /data/output \
    --organism Klebsiella_pneumoniae --amrfinder_organism Klebsiella \
    --drug COLISTIN --assembly_type short
```

### Troubleshooting

- **`Permission denied` running `bin/ColRfinder` or `docker/ColRfinder`**:
  the executable bit was lost (usually by git, sometimes by how the repo was
  copied). Fix with `chmod +x bin/ColRfinder docker/ColRfinder wrapper.sh`.
- **`ln: failed to create symbolic link ... File exists`**: something is
  already at `/usr/local/bin/ColRfinder` (often a leftover from a previous
  install attempt, possibly broken). Run `ls -la /usr/local/bin/ColRfinder`
  to see what it points to, then `sudo rm -f /usr/local/bin/ColRfinder`
  before re-creating the symlink.
- **A stray `build/` directory appears after `pip install .`**: this is
  normal local build output from `setuptools`, not part of the repo. It's
  covered by `.gitignore`, so it's safe to delete (`rm -rf build/`) and
  won't get committed if you push changes.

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

## Repository layout

```
ColRfinder/
├── colrfinder/
│   ├── __init__.py
│   ├── data.py       # embedded gene panels + exclusion lists
│   ├── core.py        # pipeline steps, AMRFinderPlus/BLAST execution
│   └── cli.py          # argument parsing / entry point (command: ColRfinder)
├── bin/
│   └── ColRfinder       # standalone bash launcher, no install required (Option B)
├── docker/
│   └── ColRfinder        # host-side launcher that wraps `docker run` (Option C)
├── Dockerfile
├── wrapper.sh              # Docker ENTRYPOINT (runs inside the container)
├── pyproject.toml
├── requirements.txt
├── .gitignore
└── README.md
```

## License

MIT -- see [LICENSE](LICENSE).
