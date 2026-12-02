#!/usr/bin/env bash
#
# wrapper.sh - Docker ENTRYPOINT for the ColRfinder image.
#
# Responsibilities:
#   1. Make sure the AMRFinderPlus curated database is present (updates it
#      on first run if the image was built without network access, or if
#      the mounted/cached DB is missing).
#   2. Hand off all arguments to the `ColRfinder` CLI unchanged.
#
# This script is not required outside Docker -- if you installed colrfinder
# with `pip install .` (or use ./bin/ColRfinder from a repo checkout) you can
# call the CLI directly and skip this wrapper.

set -euo pipefail

# Only try to update when the database truly can't be read, to avoid
# unnecessary network calls (and failures) on every container start.
if ! amrfinder --list_organisms >/dev/null 2>&1; then
    echo "[wrapper.sh] AMRFinderPlus database not found or unreadable -- attempting update..." >&2
    if ! amrfinder_update; then
        echo "[wrapper.sh] WARNING: could not update the AMRFinderPlus database." >&2
        echo "[wrapper.sh]          If this container has no network access, mount a" >&2
        echo "[wrapper.sh]          pre-downloaded database and set AMRFINDER_DB accordingly." >&2
    fi
fi

# `docker run colrfinder:latest --help` and `--list` work with zero other
# setup, since they don't touch --input_dir/--output_dir.
exec ColRfinder "$@"
