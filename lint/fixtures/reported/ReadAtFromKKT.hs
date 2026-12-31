-- | Fixture: rule 6, a module outside the Internal namespace beside it.
module Nesterov.KKT.Assembly (f) where

import Data.Vector.Storable (MVector)
import Nesterov.LinAlg.Index (readAt)

f :: MVector s Double -> ST s Double
f v = readAt v 0
