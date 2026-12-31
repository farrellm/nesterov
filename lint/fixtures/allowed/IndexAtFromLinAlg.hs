-- | Fixture: rule 6, a kernel namespace.
module Nesterov.LinAlg.Internal.LDL (f) where

import Data.Vector.Storable (Vector)
import Nesterov.LinAlg.Index (indexAt)

f :: Vector Double -> Double
f v = indexAt v 0
