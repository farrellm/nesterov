-- | The indexing module, in whichever version the @checked@ flag chose
-- (DESIGN.md §2.7).
module Test.Nesterov.LinAlg.Index (tests, ExpectChecked) where

import Control.Exception (evaluate, someExceptionContext, try)
import Control.Exception.Context (displayExceptionContext)
import Control.Monad.ST (ST, runST)
import Data.List (isInfixOf)
import Data.Vector.Storable (MVector, Vector)
import Data.Vector.Storable qualified as V
import Nesterov.LinAlg.Index (checked, indexAt, modifyAt, readAt, writeAt)
import Test.Tasty (TestTree, askOption, testGroup)
import Test.Tasty.HUnit (Assertion, assertBool, assertFailure, testCase, (@?=))
import Test.Tasty.Options (IsOption (..), flagCLParser, safeReadBool)

-- | Whether this run is meant to be of the checked build. Only
-- @cabal.project.checked@ sets it, apart from the flag itself, so that a flag
-- that does not reach this package fails a test.
newtype ExpectChecked = ExpectChecked Bool

instance IsOption ExpectChecked where
  defaultValue = ExpectChecked False
  parseValue = fmap ExpectChecked . safeReadBool
  optionName = pure "expect-checked"
  optionHelp = pure "Fail unless nesterov-linalg was built with its checked flag"
  optionCLParser = flagCLParser Nothing (ExpectChecked True)

tests :: TestTree
tests =
  testGroup
    "Index"
    $ [ askOption $ \(ExpectChecked expected) ->
          testCase "the build is the one the project file asks for" $
            checked @?= expected,
        testCase "indexAt" $
          map (indexAt sample) [0 .. 2] @?= [1, 2, 3],
        testCase "readAt" $
          runST (V.thaw sample >>= \v -> traverse (readAt v) [0 .. 2]) @?= [1, 2, 3],
        testCase "writeAt" $
          V.modify (\v -> writeAt v 1 7) sample @?= V.fromList [1, 7, 3],
        testCase "modifyAt" $
          V.modify (\v -> modifyAt v (* 5) 2) sample @?= V.fromList [1, 2, 15]
      ]
      -- Out of bounds is undefined behaviour in the other build.
      <> [testGroup "out of bounds" outOfBounds | checked]

outOfBounds :: [TestTree]
outOfBounds =
  [ testCase (name <> " " <> show i) (rejects (access i))
  | (name, access) <- accesses,
    i <- [-1, 3]
  ]
  where
    accesses :: [(String, Int -> Double)]
    accesses =
      [ ("indexAt", indexAt sample),
        ("readAt", \i -> runST (V.thaw sample >>= \v -> readAt v i)),
        ("writeAt", \i -> after (\v -> writeAt v i 7)),
        ("modifyAt", \i -> after (\v -> modifyAt v (+ 1) i))
      ]
    after :: (forall s. MVector s Double -> ST s ()) -> Double
    after f = V.sum (V.modify f sample)

-- | The access throws, and the call stack names this file, where the call is.
rejects :: Double -> Assertion
rejects x =
  try (evaluate x) >>= \case
    Right _ -> assertFailure "accepted an index out of bounds"
    Left (e :: SomeException) -> do
      -- The call stack is in the exception's context, not its message.
      let text = displayException e <> displayExceptionContext (someExceptionContext e)
      assertBool text ("out of bounds" `isInfixOf` text)
      assertBool text ("Test/Nesterov/LinAlg/Index.hs" `isInfixOf` text)

sample :: Vector Double
sample = V.fromList [1, 2, 3]
