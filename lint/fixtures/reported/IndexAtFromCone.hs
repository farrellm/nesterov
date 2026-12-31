-- lint/ has no .cabal file, so ormolu does not know GHC2024 is on here.
{-# LANGUAGE ImportQualifiedPost #-}

-- | Fixture: rule 6, a module outside the Internal namespace beside it.
module Nesterov.Cone (f) where

import Data.Vector.Storable (Vector)
import Nesterov.LinAlg.Index qualified as Index

f :: Vector Double -> Double
f v = Index.indexAt v 0
