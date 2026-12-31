#!/usr/bin/env bash
# Checks that every package's LICENSE is a regular file equal to the root's
# (PLAN.md M0.1). `cabal sdist` and `cabal check` refuse a license-files path
# outside the package directory, so the text is copied; this keeps the copies
# equal. Run from the repository root.
set -euo pipefail

status=0
for f in */*.cabal; do
  copy=$(dirname "$f")/LICENSE
  if [[ ! -f $copy || -L $copy ]]; then
    echo "FAIL    $copy is missing or not a regular file"
    status=1
  elif cmp -s LICENSE "$copy"; then
    echo "ok      $copy matches LICENSE"
  else
    echo "FAIL    $copy differs from LICENSE:"
    diff LICENSE "$copy" || true
    status=1
  fi
done
exit $status
