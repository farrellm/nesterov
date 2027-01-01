#!/usr/bin/env python3
"""Fail if ported files and THIRD-PARTY-NOTICES.md disagree (DESIGN.md §2.8 step 9, §22.3).

A ported file has a header block of labelled fields, which ends at the first
blank line. THIRD-PARTY-NOTICES.md shows the form. Two or more of the fields
make a block even without `Upstream:`, so that a misspelt label is reported
instead of hiding the block. This checks that

  - every block has all of its fields;
  - every block has a row under "Ported files" with the same values, and every
    row a block;
  - every upstream has a section under "Licence texts" with a fenced text and
    the block's copyright lines, and every section an upstream.

It reads every file git tracks or would add, except Markdown. Run it from the
repository root.
"""

import re
import subprocess
import sys
from pathlib import Path

NOTICES = "THIRD-PARTY-NOTICES.md"
COLUMNS = ["File", "Upstream", "URL", "Version", "Licence"]
FIELDS = [*COLUMNS[1:], "Copyright", "Changes"]
# What may precede a header's text on its line, in Haskell, C, Python or shell.
COMMENT = re.compile(r"^\s*(?:--+|//+|/\*+|\*+/?|#+|\{-)?\s*\|?\s*")
CLOSE = re.compile(r"\s*(?:-\}|\*/)\s*$")
FIELD = re.compile(rf"({'|'.join(FIELDS)}):\s*(.*)")


def blocks(text):
    """Each header block, as a map from a field to its values. A line without a label continues the value above it."""
    found = []
    block = values = None
    for line in text.splitlines():
        line = COMMENT.sub("", CLOSE.sub("", line), count=1).strip()
        field = FIELD.fullmatch(line)
        if not line:
            block = values = None
        elif field:
            if block is None or (field[1] == "Upstream" and "Upstream" in block):
                block = {}
                found.append(block)
            values = block.setdefault(field[1], [])
            values.append(field[2])
        elif values:
            values[-1] = f"{values[-1]} {line}".strip()
    return [b for b in found if "Upstream" in b or len(b) > 1]


def read_notices(text):
    """The table's rows, each licence section's lines, and the sections with a fenced text outside `#### NOTICE`."""
    rows, licences, texts = [], {}, set()
    part = section = None
    fenced = notice = False
    for line in text.splitlines():
        if line.startswith("```"):
            fenced = not fenced
        elif not fenced and line.startswith("## "):
            part, section = line[3:].strip(), None
            continue
        elif not fenced and part == "Licence texts" and line.startswith("### "):
            section = line[4:].strip()
            licences[section] = []
            notice = False
            continue
        elif not fenced and line.startswith("#### "):
            notice = line[5:].strip() == "NOTICE"
        if section is not None:
            licences[section].append(line)
            if fenced and not notice and line.strip() and not line.startswith("```"):
                texts.add(section)
        elif part == "Ported files" and line.startswith("|"):
            rows.append(tuple(c.strip().strip("`") for c in line.strip().strip("|").split("|")))
    if fenced:
        sys.exit(f"check-notices: {NOTICES} has an unclosed fence")
    if not rows or list(rows[0]) != COLUMNS:
        sys.exit(f"check-notices: no table headed {' | '.join(COLUMNS)} under 'Ported files' in {NOTICES}")
    return rows[2:], licences, texts


def main():
    listed = subprocess.run(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
        check=True, capture_output=True, text=True,
    ).stdout.split("\0")
    paths = [p for p in listed if p and not p.endswith(".md") and Path(p).is_file()]
    rows, licences, texts = read_notices(Path(NOTICES).read_text(encoding="utf-8"))

    failures = []
    ported = set()
    for path in paths:
        for block in blocks(Path(path).read_text(encoding="utf-8", errors="replace")):
            bad = [f for f in FIELDS if not all(block.get(f, [""]))]
            bad += [f"{f} (repeated)" for f in FIELDS if f != "Copyright" and len(block.get(f, [])) > 1]
            if bad:
                failures.append(f"{path}: the header's fields are missing, empty or repeated: {', '.join(bad)}")
                continue
            ported.add((path, *(block[f][0] for f in COLUMNS[1:])))
            # A copyright line may be wrapped differently in the two places.
            section = " ".join(" ".join(licences.get(block["Upstream"][0], [])).split())
            for copyright_line in block["Copyright"]:
                if " ".join(copyright_line.split()) not in section:
                    failures.append(f"{path}: not under {block['Upstream'][0]} in 'Licence texts': {copyright_line}")

    for row in sorted(ported - set(rows)):
        failures.append(f"{row[0]}: no row in {NOTICES} reads: {' | '.join(row)}")
    for row in sorted(set(rows) - ported):
        failures.append(f"{NOTICES}: no file's header agrees with the row: {' | '.join(row)}")
    upstreams = {row[1] for row in ported}
    for name in sorted(upstreams | licences.keys()):
        if name not in upstreams:
            failures.append(f"{NOTICES}: no ported file names the upstream of the licence text: {name}")
        elif name not in texts:
            failures.append(f"{NOTICES}: no fenced licence text for the upstream: {name}")

    for failure in failures:
        print(f"FAIL  {failure}")
    if failures:
        sys.exit(1)
    print(f"ok    {len(paths)} files read, {len(ported)} ported, all in {NOTICES}")


if __name__ == "__main__":
    main()
