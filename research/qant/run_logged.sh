#!/usr/bin/env bash
# Keep the raw stream and exit code, and emit a heartbeat during quiet stages.
set -euo pipefail
log=$1
shift
mkdir -p "$(dirname "$log")"
(
  while sleep 30; do
    printf 'QANT_HEARTBEAT %s stage=%s bytes=%s\n' "$(date -u +%FT%TZ)" "$(basename "$log")" "$(wc -c < "$log" 2>/dev/null || echo 0)"
  done
) &
heartbeat=$!
trap 'kill "$heartbeat" 2>/dev/null || true' EXIT
set +e
timeout --kill-after=15s "$@" 2>&1 | tee "$log"
statuses=("${PIPESTATUS[@]}")
set -e
printf 'command=%s tee=%s\n' "${statuses[0]}" "${statuses[1]}" | tee "$log.exit"
if (( statuses[0] != 0 )); then exit "${statuses[0]}"; fi
exit "${statuses[1]}"
