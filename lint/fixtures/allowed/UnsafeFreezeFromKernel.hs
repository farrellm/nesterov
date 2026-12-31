-- lint/ has no .cabal file, so ormolu does not know GHC2024 is on here.
{-# LANGUAGE ImportQualifiedPost #-}

-- | Fixture: rule 6, freezing without a copy skips no bounds check.
module Nesterov.LinAlg.Internal.LDL (f) where

import Data.Vector.Storable qualified as V

f :: V.MVector s Double -> ST s (V.Vector Double)
f = V.unsafeFreeze
