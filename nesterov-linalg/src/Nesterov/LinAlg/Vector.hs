-- | Dense vectors of 'Double', and the operations on them that every solver's
-- iteration is made of (DESIGN.md §4.1, §4.6).
--
-- A vector's type carries a tag @n@ for its dimension, so operands of different
-- dimensions do not type-check, and no operation here can fail on a length.
-- Tags come from 'withDim' and 'withVec'; 'sized' is where a length is checked.
--
-- The updates and reductions run in 'ST' and allocate nothing: an update writes
-- into a vector the caller gives it. Only 'new', 'thaw' and 'freeze' allocate.
-- An operand that is only read can be a t'Vec' or an t'MVec'
-- ('Source'), and may be the one that is written. Sums are taken in index
-- order, so a result is the same bits every time.
--
-- Nothing here fails on an infinity or a NaN, and nothing hides one: it reaches
-- the result. A kernel looks for them once, at its exit, with 'allFinite' or
-- 'isFinite' (§4.6 rule 5).
--
-- >>> import Control.Monad.ST (runST)
-- >>> import Data.Vector.Storable qualified as V
-- >>> :{
-- withVec (V.fromList [3, 4]) $ \x -> runST $ do
--   y <- new (dim x)
--   fill 1 y
--   axpy 2 x y
--   (,,) <$> norm2 x <*> dot x y <*> (toVector <$> freeze y)
-- :}
-- (5.0,57.0,[7.0,9.0])
module Nesterov.LinAlg.Vector
  ( -- * Dimensions
    Dim,
    withDim,
    size,

    -- * Immutable vectors
    Vec,
    withVec,
    sized,
    dim,
    toVector,

    -- * Mutable vectors
    MVec,
    new,
    thaw,
    freeze,
    toMVector,

    -- * Operands that are read
    Source,

    -- * Updates
    copy,
    fill,
    scale,
    axpy,

    -- * Reductions
    dot,
    norm1,
    norm2,
    normInf,

    -- * Non-finite values
    allFinite,
    isFinite,
  )
where

import Control.Monad.ST (ST)
import Data.Vector.Storable (MVector, Vector)
import Data.Vector.Storable qualified as V
import Data.Vector.Storable.Mutable qualified as MV
import Nesterov.LinAlg.Internal.Vector

-- | Introduce a tag for a dimension. A negative dimension is taken as 0, as
-- @vector@'s own functions take a negative length.
withDim :: Int -> (forall n. Dim n -> r) -> r
withDim n k = k (Dim (max 0 n))

-- | The dimension itself.
size :: Dim n -> Int
size (Dim n) = n

-- | Introduce a tag for the length of a vector.
withVec :: Vector Double -> (forall n. Vec n -> r) -> r
withVec v k = k (Vec v)

-- | The vector, if it has this dimension.
--
-- >>> import Data.Vector.Storable qualified as V
-- >>> withDim 2 $ \n -> toVector <$> sized n (V.fromList [1, 2, 3])
-- Nothing
sized :: Dim n -> Vector Double -> Maybe (Vec n)
sized (Dim n) v
  | V.length v == n = Just (Vec v)
  | otherwise = Nothing

-- | A vector's dimension.
dim :: Vec n -> Dim n
dim (Vec v) = Dim (V.length v)

-- | The elements, without a copy.
toVector :: Vec n -> Vector Double
toVector (Vec v) = v

-- | Allocate a vector of zeros.
new :: Dim n -> ST s (MVec s n)
new (Dim n) = MVec <$> MV.replicate n 0

-- | Allocate a mutable copy.
thaw :: Vec n -> ST s (MVec s n)
thaw (Vec v) = MVec <$> V.thaw v

-- | Allocate an immutable copy.
freeze :: MVec s n -> ST s (Vec n)
freeze (MVec v) = Vec <$> V.freeze v

-- | The elements, without a copy: a write to either is a write to both.
toMVector :: MVec s n -> MVector s Double
toMVector (MVec v) = v

-- | @copy x y@ is @y ← x@.
copy :: (Source s v) => v n -> MVec s n -> ST s ()
copy x (MVec y) = MV.move y x'
  where
    View x' = view x
{-# INLINE copy #-}

-- | @fill α x@ sets every element of @x@ to @α@.
fill :: Double -> MVec s n -> ST s ()
fill a (MVec x) = MV.set x a

-- | @scale α x@ is @x ← αx@.
scale :: Double -> MVec s n -> ST s ()
scale = scaleLoop

-- | @axpy α x y@ is @y ← αx + y@.
axpy :: (Source s v) => Double -> v n -> MVec s n -> ST s ()
axpy a x = axpyView a (view x)
{-# INLINE axpy #-}

-- | The inner product @xᵀy@.
dot :: (Source s v, Source s w) => v n -> w n -> ST s Double
dot x y = dotView (view x) (view y)
{-# INLINE dot #-}

-- | The sum of the magnitudes.
norm1 :: (Source s v) => v n -> ST s Double
norm1 x = norm1View (view x)
{-# INLINE norm1 #-}

-- | The Euclidean norm. It overflows or underflows only if the norm itself
-- does, not if its square does.
norm2 :: (Source s v) => v n -> ST s Double
norm2 x = norm2View (view x)
{-# INLINE norm2 #-}

-- | The largest magnitude, 0 for an empty vector, and NaN if an element is NaN.
normInf :: (Source s v) => v n -> ST s Double
normInf x = normInfView (view x)
{-# INLINE normInf #-}

-- | Whether no element is infinite or NaN.
allFinite :: (Source s v) => v n -> ST s Bool
allFinite x = allFiniteView (view x)
{-# INLINE allFinite #-}
