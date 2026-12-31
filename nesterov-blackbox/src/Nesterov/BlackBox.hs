-- | Black-box methods, driven by ask and tell (DESIGN.md §14.9).
--
-- M0 skeleton: the package's version, and those of the packages it is built
-- on, so that the edges of DESIGN.md §1.3 are wired.
module Nesterov.BlackBox
  ( version,
    components,
  )
where

import Data.Version (showVersion)
import Nesterov qualified
import Paths_nesterov_blackbox qualified

-- | This package's version.
version :: Text
version = toText (showVersion Paths_nesterov_blackbox.version)

-- | This package and those it is built on, each with its version.
components :: [(Text, Text)]
components = ("nesterov-blackbox", version) : Nesterov.components
