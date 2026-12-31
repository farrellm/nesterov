-- | The project prelude: @relude@, whole (DESIGN.md §2.3).
--
-- Every stanza that consumes it renames it to @Prelude@ through cabal
-- @mixins@, so no module imports it by name.
module Nesterov.Prelude (module Relude) where

import Relude
