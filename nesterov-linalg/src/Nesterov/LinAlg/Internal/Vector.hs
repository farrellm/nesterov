{-# LANGUAGE HexFloatLiterals #-}

-- | The representation of "Nesterov.LinAlg.Vector", and its loops (DESIGN.md
-- §4.1, §4.6).
--
-- The constructors are here, and not in the API, because a tag is only as good
-- as the lengths behind it: every vector of tag @n@ has the length of every
-- other, so a loop over one may index them all.
module Nesterov.LinAlg.Internal.Vector
  ( -- * Representation
    Dim (..),
    Vec (..),
    MVec (..),
    View (..),
    Source (..),

    -- * Loops
    axpyView,
    scale,
    dotView,
    norm1View,
    norm2View,
    normInfView,
    allFiniteView,
    isFinite,
  )
where

import Control.Exception (assert)
import Control.Monad.ST (ST)
import Data.Bits ((.&.))
import Data.Vector.Storable (MVector, Vector)
import Data.Vector.Storable qualified as V
import Data.Vector.Storable.Mutable qualified as MV
import GHC.Float (castDoubleToWord64)
import Nesterov.LinAlg.Index (modifyAt, readAt)

-- | The dimension that the tag @n@ stands for.
type Dim :: Type -> Type

type role Dim nominal

newtype Dim n = Dim Int
  deriving stock (Eq, Show)

-- | An immutable vector of dimension @n@.
type Vec :: Type -> Type

type role Vec nominal

newtype Vec n = Vec (Vector Double)
  deriving stock (Eq, Show)
  deriving newtype (NFData)

-- | A mutable vector of dimension @n@, in the state thread @s@.
type MVec :: Type -> Type -> Type

type role MVec nominal nominal

newtype MVec s n = MVec (MVector s Double)
  deriving newtype (NFData)

-- | A vector that is only read: an t'MVec', or a t'Vec' without a copy. The
-- loops take their inputs as this, so each is written once.
-- Nothing may write through it, because a t'Vec' may be behind it.
type View :: Type -> Type -> Type

type role View nominal nominal

newtype View s n = View (MVector s Double)

-- | The vectors a kernel can read in the state thread @s@: t'Vec', and t'MVec' of
-- the same thread. It is resolved once per call, outside the loop (DESIGN.md
-- §4.6 rule 3).
type Source :: Type -> (Type -> Type) -> Constraint
class Source s v where
  -- | The vector, to be read.
  view :: v n -> View s n

instance Source s Vec where
  view (Vec v) = View (MV.unsafeFromForeignPtr0 p n)
    where
      (p, n) = V.unsafeToForeignPtr0 v
  {-# INLINE view #-}

instance (s ~ t) => Source s (MVec t) where
  view (MVec v) = View v
  {-# INLINE view #-}

-- A coefficient is strict, so that a caller need not allocate a thunk for one it
-- has just computed.

-- | @y ← αx + y@.
axpyView :: Double -> View s n -> MVec s n -> ST s ()
axpyView !a (View x) (MVec y) = assert (MV.length x == n) (go 0)
  where
    n = MV.length y
    go i
      | i >= n = pass
      | otherwise = do
          xi <- readAt x i
          modifyAt y (\yi -> a * xi + yi) i
          go (i + 1)

-- | @scale α x@ is @x ← αx@.
scale :: Double -> MVec s n -> ST s ()
scale !a (MVec x) = go 0
  where
    n = MV.length x
    go i
      | i >= n = pass
      | otherwise = modifyAt x (a *) i >> go (i + 1)

-- | The sum of a term for each index below the first argument, in index order
-- (DESIGN.md §4.6 rule 4).
sumOver :: Int -> (Int -> ST s Double) -> ST s Double
sumOver n term = go 0 0
  where
    go !acc i
      | i >= n = pure acc
      | otherwise = do
          t <- term i
          go (acc + t) (i + 1)
{-# INLINE sumOver #-}

-- | @xᵀy@.
dotView :: View s n -> View s n -> ST s Double
dotView (View x) (View y) = assert (MV.length y == n) $
  sumOver n $ \i -> do
    xi <- readAt x i
    yi <- readAt y i
    pure (xi * yi)
  where
    n = MV.length x

-- | The sum of the magnitudes.
norm1View :: View s n -> ST s Double
norm1View (View x) = sumOver (MV.length x) (fmap abs . readAt x)

-- | The Euclidean norm.
--
-- The sum of squares overflows from a norm of about @1e154@, and loses its
-- terms to underflow below about @1e-154@. Only a sum outside the range where
-- neither matters costs the second and third passes, which divide by the
-- largest magnitude first. Above @2^-970@, each term that underflowed was off
-- by less than @2^-1074@, which is @2^-104@ of the sum. A NaN takes the second
-- pass too, which returns it.
norm2View :: View s n -> ST s Double
norm2View x = do
  plain <- dotView x x
  if plain >= safeSquare && isFinite plain
    then pure $! sqrt plain
    else do
      largest <- normInfView x
      if largest == 0 || not (isFinite largest)
        then pure largest
        else do
          scaled <- sumOfSquares largest x
          pure $! largest * sqrt scaled

-- | @2^-970@, the smallest sum of squares that 'norm2View' takes as it is. GHC
-- does not fold a literal with so large an exponent, but builds it from a
-- 'Rational', so it is made once, here, and not at each call.
safeSquare :: Double
safeSquare = 0x1p-970
{-# NOINLINE safeSquare #-}

-- | The sum of the squares of the elements, each divided by the first argument.
sumOfSquares :: Double -> View s n -> ST s Double
sumOfSquares d (View x) = sumOver (MV.length x) $ \i -> do
  xi <- readAt x i
  let t = xi / d
  pure (t * t)

-- | The largest magnitude. A NaN compares false with everything, so a maximum
-- by comparison alone would skip it; here it is the result.
normInfView :: View s n -> ST s Double
normInfView (View x) = go 0 0
  where
    n = MV.length x
    go !acc i
      | i >= n = pure acc
      | otherwise = do
          xi <- readAt x i
          let t = abs xi
          if t <= acc
            then go acc (i + 1)
            else if t > acc then go t (i + 1) else pure t

-- | Whether every element is finite. It stops at the first that is not.
allFiniteView :: View s n -> ST s Bool
allFiniteView (View x) = go 0
  where
    n = MV.length x
    go i
      | i >= n = pure True
      | otherwise = do
          xi <- readAt x i
          if isFinite xi then go (i + 1) else pure False

-- | Whether a number is neither infinite nor NaN. The check for a kernel whose
-- result is a scalar.
--
-- Infinities and NaNs are the numbers whose exponent bits are all set. Testing
-- the bits is faster than testing @x - x == 0@.
isFinite :: Double -> Bool
isFinite x = castDoubleToWord64 x .&. exponentBits /= exponentBits
  where
    exponentBits = 0x7ff0000000000000
{-# INLINE isFinite #-}
