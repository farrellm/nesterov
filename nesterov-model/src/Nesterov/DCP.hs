-- | The typed modelling language (DESIGN.md §12).
--
-- M0 skeleton: the package's version, and those of the packages it is built
-- on, so that the edges of DESIGN.md §1.3 are wired.
module Nesterov.DCP
  ( version,
    components,
  )
where

import Data.Version (showVersion)
import Nesterov qualified
import Paths_nesterov_model qualified

-- | This package's version.
version :: Text
version = toText (showVersion Paths_nesterov_model.version)

-- | This package and those it is built on, each with its version.
components :: [(Text, Text)]
components = ("nesterov-model", version) : Nesterov.components
