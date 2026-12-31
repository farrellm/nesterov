#!/usr/bin/env bash
# Checks .hlint.yaml's layering rules (DESIGN.md §2.6) against fixture modules:
# every module under lint/fixtures/reported must be reported, and none under
# lint/fixtures/allowed. Run from the repository root.
#
# canopy's script, except that hlint runs once per directory, not once per
# fixture, which is most of the time it takes.
set -euo pipefail

command -v hlint >/dev/null || {
  echo "check-layering: hlint not found" >&2
  exit 2
}

status=0
check() {
  local kind=$1 out f restricted
  local files=(lint/fixtures/"$kind"/*.hs)
  if [[ ! -f ${files[0]} ]]; then
    echo "ERROR   no fixtures in lint/fixtures/$kind" >&2
    exit 2
  fi
  # hlint exits 1 when it finds hints, so read its output, not its status. A
  # fixture hlint cannot parse reports nothing, which would pass an allowed
  # fixture vacuously, so a parse error stops the check, and so does output
  # that is not a finished run's.
  out=$(hlint --hint=.hlint.yaml "${files[@]}" 2>&1 || true)
  if [[ $out == *"Parse error"* ]] || ! grep -qE '^(No hints|[0-9]+ hints?)' <<<"$out"; then
    echo "ERROR   hlint failed on lint/fixtures/$kind:" >&2
    echo "$out" >&2
    exit 2
  fi
  for f in "${files[@]}"; do
    # A `modules:` restriction reports as "Avoid restricted module", a
    # `functions:` one (rule 6) as "Avoid restricted function".
    restricted=allowed
    if grep -F "$f:" <<<"$out" | grep -qE 'Avoid restricted (module|function)'; then
      restricted=reported
    fi
    if [[ $restricted == "$kind" ]]; then
      echo "ok      $kind: $f"
    else
      echo "FAIL    $restricted, should be $kind: $f"
      status=1
    fi
  done
}
check reported
check allowed
exit "$status"
