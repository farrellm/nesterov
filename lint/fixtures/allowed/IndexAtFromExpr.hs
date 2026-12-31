-- | Fixture: rule 6, a kernel namespace.
module Nesterov.Expr.Internal.Tape (f) where

import Data.Vector.Storable (Vector)
import Nesterov.LinAlg.Index (indexAt)

f :: Vector Double -> Double
f v = indexAt v 0
