-- lint/ has no .cabal file, so ormolu does not know GHC2024 is on here.
{-# LANGUAGE ImportQualifiedPost #-}

-- | Fixture: rule 6, a mutable vector.
module Nesterov.KKT.Internal.Assembly (f) where

import Data.Vector.Storable.Mutable qualified as MV

f :: MV.IOVector Double -> IO ()
f v = MV.unsafeWrite v 0 1
