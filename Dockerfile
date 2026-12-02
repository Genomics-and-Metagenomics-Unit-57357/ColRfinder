# ColRfinder container image
#
# Bundles:
#   - NCBI AMRFinderPlus (+ its curated database)
#   - BLAST+ (blastn, makeblastdb) for the mgrB locus check and the optional
#     ISfinder search
#   - the colrfinder CLI itself
#
# Build:
#   docker build -t colrfinder:latest .
#
# Run directly with docker (see wrapper.sh / README for details):
#   docker run --rm \
#       -v /path/to/assemblies:/data/input \
#       -v /path/to/results:/data/output \
#       -v /path/to/isdb:/data/isdb \
#       -v /path/to/graphs:/data/gfa \
#       colrfinder:latest \
#       --input_dir /data/input --output_dir /data/output \
#       --organism Klebsiella_pneumoniae --amrfinder_organism Klebsiella \
#       --is_db /data/isdb/ISfinder \
#       --gfa_dir /data/gfa
#
# (--is_db and --gfa_dir are optional; drop them and the matching -v mounts if
# you don't have an ISfinder database or assembly graphs.)
#
# Or install docker/ColRfinder on your PATH and skip `docker run` entirely --
# see the README for the plain `ColRfinder --input_dir ... --output_dir ...`
# invocation.
#
# NOTE: Docker repository/image names must be lowercase, so the image tag
# stays "colrfinder:latest" even though the CLI command is "ColRfinder".

FROM condaforge/mambaforge:23.3.1-1

LABEL org.opencontainers.image.title="ColRfinder" \
      org.opencontainers.image.description="Colistin-resistance analysis pipeline built on AMRFinderPlus" \
      org.opencontainers.image.licenses="MIT"

ARG AMRFINDER_VERSION=3.12.8
ARG BLAST_VERSION=2.15.0

# ---------------------------------------------------------------------------
# System + bioinformatics tools via conda/mamba (bioconda + conda-forge)
# ---------------------------------------------------------------------------
RUN mamba install -y -c bioconda -c conda-forge \
        ncbi-amrfinderplus=${AMRFINDER_VERSION} \
        blast=${BLAST_VERSION} \
        python=3.11 \
        pip \
    && mamba clean -afy

# ---------------------------------------------------------------------------
# Fetch the AMRFinderPlus curated database at build time so containers work
# offline. If your build environment has no network access, comment this out
# and instead run `amrfinder -u` once at container start (wrapper.sh already
# does this automatically as a fallback when the DB is missing).
# ---------------------------------------------------------------------------
RUN amrfinder_update -d /opt/conda/share/amrfinderplus_db || true

# The host-side wrapper (docker/ColRfinder) runs this container as the
# invoking host user (--user uid:gid) so output files aren't root-owned.
# Make the database directory writable by any UID so amrfinder_update can
# still refresh it from inside a container run that way.
RUN find /opt/conda/share -maxdepth 1 -iname 'amrfinderplus_db*' -exec chmod -R a+rwX {} + 2>/dev/null || true

# ---------------------------------------------------------------------------
# Install colrfinder itself
# ---------------------------------------------------------------------------
WORKDIR /opt/colrfinder
COPY pyproject.toml requirements.txt README.md ./
COPY colrfinder ./colrfinder
COPY wrapper.sh /usr/local/bin/wrapper.sh

RUN pip install --no-cache-dir . \
    && chmod +x /usr/local/bin/wrapper.sh

# Working directories a user is expected to bind-mount into
RUN mkdir -p /data/input /data/output
WORKDIR /data

ENTRYPOINT ["/usr/local/bin/wrapper.sh"]
CMD ["--help"]
