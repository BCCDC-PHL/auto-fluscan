#!/usr/bin/env bash
# Pull settled run directories from Nextcloud and mark each one transfer-complete.
#
# Run from cron. Each run lists the remote and compares it to the previous run's
# listing; only an unchanged listing means the upload has finished, so the cron
# interval sets the quiet window required before copying.
#
# Usage:
#   ./sync_nextcloud_batches.sh
#   LOCAL=/data/fasta_by_run ./sync_nextcloud_batches.sh
set -euo pipefail

RCLONE="${RCLONE:-/path/to/rclone}"
REMOTE="${REMOTE:-nextcloud-remote:/path/to/folder}"
LOCAL="${LOCAL:-/path/to/fasta_by_run}"

STATE="$LOCAL/.remote_listing"
MARKER=transfer_complete.json

log() { printf '%s %s\n' "$(date +%Y-%m-%dT%H:%M:%S%z)" "$*"; }

# Path and size of every remote file: a growing upload changes it, a finished one does not.
# Sorted because rclone lists subdirectories in parallel, in no fixed order.
# ponytail: one listing for the whole remote, so any new upload delays every run until it settles.
listing=$("$RCLONE" lsf --recursive --format ps "$REMOTE" | LC_ALL=C sort)

if [ ! -f "$STATE" ] || [ "$listing" != "$(cat "$STATE")" ]; then
    printf '%s' "$listing" > "$STATE"
    log "remote still changing, waiting"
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
