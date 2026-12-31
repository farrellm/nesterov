-- | Fixture: rule 6, a module outside the Internal namespace beside it.
module Nesterov.Expr.Tape (f) where

import Data.Vector.Storable (MVector)
import Nesterov.LinAlg.Index (modifyAt)

f :: MVector s Double -> ST s ()
f v = modifyAt v (+ 1) 0
