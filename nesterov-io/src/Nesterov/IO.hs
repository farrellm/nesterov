-- | Readers and writers for problem files (DESIGN.md §2.1).
--
-- M0 skeleton: the package's version, and those of the packages it is built
-- on, so that the edges of DESIGN.md §1.3 are wired.
module Nesterov.IO
  ( version,
    components,
  )
where

import Data.Version (showVersion)
import Nesterov qualified
import Paths_nesterov_io qualified

-- | This package's version.
version :: Text
version = toText (showVersion Paths_nesterov_io.version)

-- | This package and those it is built on, each with its version.
components :: [(Text, Text)]
components = ("nesterov-io", version) : Nesterov.components
