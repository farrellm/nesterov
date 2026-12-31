-- lint/ has no .cabal file, so ormolu does not know GHC2024 is on here.
{-# LANGUAGE ImportQualifiedPost #-}

-- | Fixture: rule 6, the one module allowed.
module Nesterov.LinAlg.Index (f) where

import Data.Vector.Storable qualified as V

f :: V.Vector Double -> Double
f v = V.unsafeIndex v 0
