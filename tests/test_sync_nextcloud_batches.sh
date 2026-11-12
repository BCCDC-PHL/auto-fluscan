#!/usr/bin/env bash
# Drive sync_nextcloud_batches.sh against a stub rclone: a changed remote listing must
# not copy, an unchanged one must copy and mark each run complete once.
set -euo pipefail

here="$(cd "$(dirname "$0")" && pwd)"
script="$here/../assets/sync_nextcloud_batches.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

remote="$tmp/remote"
local_dir="$tmp/local"
run=20260901_MAF_FLU_L01
mkdir -p "$remote/$run" "$local_dir"
printf '>seq\nACGT\n' > "$remote/$run/sample.consensus.fasta"

# Stands in for rclone: lsf prints whatever listing the test has staged, copy mirrors
# the fake remote into the destination and records that it ran.
cat > "$tmp/rclone" <<'STUB'
#!/usr/bin/env bash
case "$1" in
    lsf)  cat "$STUB_LISTING" ;;
    copy) touch "$STUB_COPIED"; cp -R "${STUB_REMOTE}/." "$3" ;;
esac
STUB
chmod +x "$tmp/rclone"

export RCLONE="$tmp/rclone" REMOTE=fake: LOCAL="$local_dir"
export STUB_REMOTE="$remote" STUB_COPIED="$tmp/copied" STUB_LISTING="$tmp/listing"
tick() { bash "$script" >/dev/null; }
fail() { echo "FAIL: $*"; exit 1; }
marker="$local_dir/$run/transfer_complete.json"

printf '%s/sample.consensus.fasta;10\n' "$run" > "$STUB_LISTING"
tick
[ ! -e "$STUB_COPIED" ] || fail "copied on first sight of a new listing"

# Second run, listing unchanged: the upload has gone quiet, so copy and mark.
tick
[ -e "$STUB_COPIED" ] || fail "no copy after the listing held steady"
grep -q '"num_files": 1' "$marker" || fail "marker missing or wrong count"

# A changed listing waits one tick, then copies again.
rm "$STUB_COPIED"
printf '%s/sample.consensus.fasta;20\n' "$run" > "$STUB_LISTING"
tick
[ ! -e "$STUB_COPIED" ] || fail "copied on a changed listing"
tick
[ -e "$STUB_COPIED" ] || fail "no copy after the changed listing held steady"

# An existing marker is left as written.
printf 'kept\n' > "$marker"
tick
[ "$(cat "$marker")" = kept ] || fail "rewrote an existing marker"

echo PASS
