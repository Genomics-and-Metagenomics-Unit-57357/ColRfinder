#!/usr/bin/env bash
#
# wrapper.sh - Docker ENTRYPOINT for the ColRfinder image.
#
# Responsibilities:
#   1. Make sure the AMRFinderPlus curated database is present (updates it
#      on first run if the image was built without network access, or if
#      the mounted/cached DB is missing).
#   2. Hand off all arguments to the `colrfinder` CLI unchanged.
#
# This script is not required outside Docker -- if you installed colrfinder
# with `pip install .` (or use ./bin/colrfinder from a repo checkout) you can
# call the CLI directly and skip this wrapper.

set -euo pipefail

# amrfinder_update installs into $CONDA_PREFIX/share/amrfinderplus_db by
# default when no -d is given; `amrfinder --database_version` can also be
# used to check what's currently installed. We only try to update if a
# database directory truly can't be found, to avoid unnecessary network
# calls (and failures) on every container start.
if ! amrfinder --list_organisms >/dev/null 2>&1; then
    echo "[wrapper.sh] AMRFinderPlus database not found or unreadable -- attempting update..." >&2
    if ! amrfinder_update; then
        echo "[wrapper.sh] WARNING: could not update the AMRFinderPlus database." >&2
        echo "[wrapper.sh]          If this container has no network access, mount a" >&2
        echo "[wrapper.sh]          pre-downloaded database and set AMRFINDER_DB accordingly." >&2
    fi
fi

# Convenience: `docker run colrfinder:latest --help` and `--list` / `--list_drugs`
# work with zero other setup, since they don't touch --input_dir/--output_dir.
exec ColRfinder "$@"
