#!/usr/bin/env bash
# Pull settled run directories from Nextcloud and mark each one transfer-complete.
#
# Run from cron. Each run lists the remote and compares it to the previous run's
# listing; the upload counts as finished once the listing has been unchanged for
# SETTLE_ROUNDS consecutive checks, so with */10 and the default of 2 the remote
# must stay quiet for 20 minutes before anything is copied.
#
# Usage:
#   ./sync_nextcloud_batches.sh
#   LOCAL=/data/fasta_by_run SETTLE_ROUNDS=3 ./sync_nextcloud_batches.sh
set -euo pipefail

RCLONE="${RCLONE:-/path/to/rclone}"
REMOTE="${REMOTE:-nextcloud-remote:/path/to/folder}"
LOCAL="${LOCAL:-/path/to/fasta_by_run}"
SETTLE_ROUNDS="${SETTLE_ROUNDS:-2}"

LISTING_STATE="$LOCAL/.remote_listing"
ROUNDS_STATE="$LOCAL/.stable_rounds"
MARKER=transfer_complete.json

log() { printf '%s %s\n' "$(date +%Y-%m-%dT%H:%M:%S%z)" "$*"; }

# Path and size of every remote file: a growing upload changes it, a finished one does not.
# ponytail: one listing for the whole remote, so any new upload delays every run until it settles.
listing=$("$RCLONE" lsf --recursive --format ps "$REMOTE")

if [ ! -f "$LISTING_STATE" ] || [ "$listing" != "$(cat "$LISTING_STATE")" ]; then
    printf '%s' "$listing" > "$LISTING_STATE"
    echo 0 > "$ROUNDS_STATE"
    log "remote still changing, waiting"
    exit 0
fi

rounds=$(( $(cat "$ROUNDS_STATE" 2>/dev/null || echo 0) + 1 ))
echo "$rounds" > "$ROUNDS_STATE"
if [ "$rounds" -lt "$SETTLE_ROUNDS" ]; then
    log "remote unchanged for $rounds of $SETTLE_ROUNDS checks, waiting"
    exit 0
fi

"$RCLONE" copy "$REMOTE" "$LOCAL"

for run in "$LOCAL"/*/; do
    run="${run%/}"
    if [ -e "$run/$MARKER" ]; then continue; fi
    num_files=$(find "$run" -type f | wc -l | tr -d ' ')
    printf '{\n  "timestamp_transfer_complete": "%s",\n  "num_files": %s\n}\n' \
        "$(date +%Y-%m-%dT%H:%M:%S%z)" "$num_files" > "$run/$MARKER"
    log "marked complete: $run ($num_files files)"
done
