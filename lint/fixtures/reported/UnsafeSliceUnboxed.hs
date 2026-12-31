-- lint/ has no .cabal file, so ormolu does not know GHC2024 is on here.
{-# LANGUAGE ImportQualifiedPost #-}

-- | Fixture: rule 6, another flavour of vector.
module Nesterov.Cone.Internal.Project (f) where

import Data.Vector.Unboxed qualified as U

f :: U.Vector Double -> U.Vector Double
f = U.unsafeSlice 0 1
