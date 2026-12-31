-- | Fixture: rule 6, the indexing module's own benchmark.
module Bench.Nesterov.LinAlg.Index (f) where

import Data.Vector.Storable (Vector)
import Nesterov.LinAlg.Index (indexAt)

f :: Vector Double -> Double
f v = indexAt v 0
