-- | Fixture: rule 6, an unqualified import.
module Nesterov.Solver.Simplex (f) where

import Data.Vector.Storable (Vector, unsafeIndex)

f :: Vector Double -> Double
f v = unsafeIndex v 0
