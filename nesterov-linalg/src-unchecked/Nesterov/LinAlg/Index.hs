-- | Element access for the kernels, without bounds checks (DESIGN.md §2.6 rule
-- 6, §2.7).
--
-- The cabal flag @checked@ replaces this module with the one of the same name
-- in @src-checked@, which checks every index. The two export the same
-- functions, and a change to one is made in both. This is the only module that
-- may call vector's unchecked functions, and only the kernel namespaces, and
-- this module's own test and benchmark, may call its functions; both are lint
-- rules.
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
checked = False

-- | The element at an index, which must be in bounds.
indexAt :: (Storable a) => Vector a -> Int -> a
indexAt = V.unsafeIndex
{-# INLINE indexAt #-}

-- | Read the element at an index, which must be in bounds.
readAt :: (Storable a) => MVector s a -> Int -> ST s a
readAt = MV.unsafeRead
{-# INLINE readAt #-}

-- | Write the element at an index, which must be in bounds.
writeAt :: (Storable a) => MVector s a -> Int -> a -> ST s ()
writeAt = MV.unsafeWrite
{-# INLINE writeAt #-}

-- | Apply a function to the element at an index, which must be in bounds.
modifyAt :: (Storable a) => MVector s a -> (a -> a) -> Int -> ST s ()
modifyAt = MV.unsafeModify
{-# INLINE modifyAt #-}
