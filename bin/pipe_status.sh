#!/usr/bin/env bash
# The exit status of a failed pipe, keeping an out-of-memory kill visible. Under pipefail a pipe's status is its
# rightmost failure, so an aligner killed for memory (137) is hidden by the tool after it failing on the truncated
# stream (1), and the task is never retried with more memory. Exits 137 or 140 if any stage did, else with the
# rightmost failure, as pipefail would.
# usage: a | b | c || pipe_status.sh "${PIPESTATUS[@]}"
set -euo pipefail

last=0
for status in "$@"; do
  case $status in
    137 | 140) exit "$status" ;;
    0) ;;
    *) last=$status ;;
  esac
done
exit "$last"
