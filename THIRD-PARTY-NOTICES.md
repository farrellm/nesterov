# Third-party notices

nesterov is under BSD-3-Clause ([`LICENSE`](./LICENSE)). A file that follows an upstream
implementation closely enough to be a port of it is under the upstream's licence instead. This file
lists every one, in every package, published or not, with the upstreams' licence texts.

## Policy

This is the part of `DESIGN.md` §22.3 that concerns ported code.

- Algorithms are implemented from the published papers, and a module's Haddock names them. That
  alone does not make a module a port.
- Nothing is taken from GPL-licensed source.
- A port says so in a header comment, in the form below: the upstream's name, URL, version or
  commit, licence (an SPDX identifier) and copyright line, and what was changed. The block ends at
  the first blank line. A line without a label continues the value above it. `Copyright` may be
  repeated. A file with two upstreams has two blocks.

  ```haskell
  -- Upstream: Name
  -- URL: https://example.org/name
  -- Version: 1.2.3
  -- Licence: Apache-2.0
  -- Copyright: Copyright (c) 2020 The Authors
  -- Changes: Rewritten in Haskell over mutable vectors in ST.
  ```

- Each block has a row under "Ported files", with the same values. Each upstream has a section under
  "Licence texts", headed `###` and its name, which holds its copyright lines and its full licence
  text in a fenced block. The text of its NOTICE file, if it has one, follows under `#### NOTICE`,
  and does not count as the licence text.
- A published package that holds a ported file also states the upstream's licence in its `.cabal`
  file, and ships the text (`DESIGN.md` §22.3 item 2).

`scripts/check-notices.py` keeps the headers and this file in agreement, and CI runs it.

## Ported files

None yet.

| File | Upstream | URL | Version | Licence |
| :--- | :--- | :--- | :--- | :--- |

## Licence texts

None yet.
