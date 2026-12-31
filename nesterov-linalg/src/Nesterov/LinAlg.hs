-- | The linear algebra kernels (DESIGN.md §4).
--
-- M0 skeleton: the package's version, and those of the packages it is built
-- on, so that the edges of DESIGN.md §1.3 are wired.
module Nesterov.LinAlg
  ( version,
    components,
  )
where

import Data.Version (showVersion)
import Paths_nesterov_linalg qualified

-- | This package's version.
version :: Text
version = toText (showVersion Paths_nesterov_linalg.version)

-- | This package and those it is built on, each with its version.
components :: [(Text, Text)]
components = [("nesterov-linalg", version)]
