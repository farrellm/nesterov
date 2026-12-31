-- | Element access for the kernels, with bounds checks (DESIGN.md §2.6 rule 6,
-- §2.7).
--
-- The cabal flag @checked@ puts this module in place of the one of the same
-- name in @src-unchecked@. The two export the same functions, and a change to
-- one is made in both. An index out of bounds is a bug in a kernel, so it is an
-- exception, whose call stack names the kernel's line.
module Nesterov.LinAlg.Index
  ( checked,
    indexAt,
    readAt,
    writeAt,
    modifyAt,
  )
where

import Control.Monad.ST (ST)
import Data.Vector.Storable (MVector, Storable, Vector)
import Data.Vector.Storable qualified as V
import Data.Vector.Storable.Mutable qualified as MV

-- | Whether this is the checked build, in which an index out of bounds is an
-- exception. In the other, it is undefined behaviour.
checked :: Bool
checked = True

-- | The element at an index, which must be in bounds.
indexAt :: (HasCallStack, Storable a) => Vector a -> Int -> a
indexAt v i = inBounds i (V.length v) (v V.! i)
{-# INLINE indexAt #-}

-- | Read the element at an index, which must be in bounds.
readAt :: (HasCallStack, Storable a) => MVector s a -> Int -> ST s a
readAt v i = inBounds i (MV.length v) (MV.read v i)
{-# INLINE readAt #-}

-- | Write the element at an index, which must be in bounds.
writeAt :: (HasCallStack, Storable a) => MVector s a -> Int -> a -> ST s ()
writeAt v i x = inBounds i (MV.length v) (MV.write v i x)
{-# INLINE writeAt #-}

-- | Apply a function to the element at an index, which must be in bounds.
modifyAt :: (HasCallStack, Storable a) => MVector s a -> (a -> a) -> Int -> ST s ()
modifyAt v f i = inBounds i (MV.length v) (MV.modify v f i)
{-# INLINE modifyAt #-}

-- | The last argument, if the index is within the length. vector's own checks
-- on storable vectors do not say where the call was.
inBounds :: (HasCallStack) => Int -> Int -> a -> a
inBounds i n x
  | 0 <= i && i < n = x
  | otherwise = error ("index " <> show i <> " out of bounds for length " <> show n)
