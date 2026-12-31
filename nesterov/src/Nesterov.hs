-- | The solvers and their front end (DESIGN.md §5–§11, §13, §14).
--
-- M0 skeleton: the package's version, and those of the packages it is built
-- on, so that the edges of DESIGN.md §1.3 are wired.
module Nesterov
  ( version,
    components,
  )
where

import Data.Version (showVersion)
import Nesterov.LinAlg qualified
import Paths_nesterov qualified

-- | This package's version.
version :: Text
version = toText (showVersion Paths_nesterov.version)

-- | This package and those it is built on, each with its version.
components :: [(Text, Text)]
components = ("nesterov", version) : Nesterov.LinAlg.components
