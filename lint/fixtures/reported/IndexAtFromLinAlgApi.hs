-- | Fixture: rule 6, an API module is not a kernel.
module Nesterov.LinAlg.Vector (f) where

import Data.Vector.Storable (Vector)
import Nesterov.LinAlg.Index (indexAt)

f :: Vector Double -> Double
f v = indexAt v 0
