#!/usr/bin/env bash
# Drive sync_nextcloud_batches.sh against a stub rclone: the remote listing must hold
# steady for SETTLE_ROUNDS checks before anything is copied and marked complete.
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

export RCLONE="$tmp/rclone" REMOTE=fake: LOCAL="$local_dir" SETTLE_ROUNDS=2
export STUB_REMOTE="$remote" STUB_COPIED="$tmp/copied" STUB_LISTING="$tmp/listing"
tick() { bash "$script" >/dev/null; }
fail() { echo "FAIL: $*"; exit 1; }

printf '%s/sample.consensus.fasta;10\n' "$run" > "$STUB_LISTING"
tick
[ ! -e "$STUB_COPIED" ] || fail "copied on first sight of a new listing"

tick
[ ! -e "$STUB_COPIED" ] || fail "copied after 1 of 2 stable checks"

tick
[ -e "$STUB_COPIED" ] || fail "no copy after 2 stable checks"
grep -q '"num_files": 1' "$local_dir/$run/transfer_complete.json" || fail "marker missing or wrong count"

# A listing change resets the count: the next tick must wait again.
rm "$STUB_COPIED"
printf '%s/sample.consensus.fasta;20\n' "$run" > "$STUB_LISTING"
tick
[ ! -e "$STUB_COPIED" ] || fail "copied on a changed listing"
tick
[ ! -e "$STUB_COPIED" ] || fail "count not reset after the listing changed"

# SETTLE_ROUNDS=1 copies on the first unchanged check.
rm -rf "$local_dir"/* "$local_dir"/.[!.]*
SETTLE_ROUNDS=1 tick
SETTLE_ROUNDS=1 tick
[ -e "$STUB_COPIED" ] || fail "SETTLE_ROUNDS=1 did not copy on the second tick"

echo PASS
