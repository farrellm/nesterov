-- lint/ has no .cabal file, so ormolu does not know GHC2024 is on here.
{-# LANGUAGE ImportQualifiedPost #-}

-- | Fixture: rule 6, a module outside the Internal namespace beside it.
module Nesterov.Solver.Simplex.LU (f) where

import Data.Vector.Storable (MVector)
import Nesterov.LinAlg.Index qualified as Index

f :: MVector s Double -> ST s ()
f v = Index.writeAt v 0 1
