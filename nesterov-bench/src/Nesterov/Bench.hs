-- | The benchmark harness (DESIGN.md §17).
--
-- M0 skeleton: the package's version, and those of the packages it is built
-- on, so that the edges of DESIGN.md §1.3 are wired.
module Nesterov.Bench
  ( version,
    components,
  )
where

import Data.Version (showVersion)
import Nesterov qualified
import Nesterov.BlackBox qualified
import Nesterov.DCP qualified
import Nesterov.IO qualified
import Paths_nesterov_bench qualified

-- | This package's version.
version :: Text
version = toText (showVersion Paths_nesterov_bench.version)

-- | This package and those it is built on, each with its version.
components :: [(Text, Text)]
components =
  ("nesterov-bench", version)
    : ("nesterov-model", Nesterov.DCP.version)
    : ("nesterov-io", Nesterov.IO.version)
    : ("nesterov-blackbox", Nesterov.BlackBox.version)
    : Nesterov.components
