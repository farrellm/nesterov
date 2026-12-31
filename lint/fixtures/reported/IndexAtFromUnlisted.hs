-- | Fixture: rule 6, a kernel namespace not listed yet.
module Nesterov.BlackBox.Internal.Nelder (f) where

import Data.Vector.Storable (Vector)
import Nesterov.LinAlg.Index (indexAt)

f :: Vector Double -> Double
f v = indexAt v 0
