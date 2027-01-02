-- | The vector kernels against lists (DESIGN.md §16.1).
module Test.Nesterov.LinAlg.Vector (tests) where

import Control.Monad.ST (ST, runST)
import Data.Vector.Storable qualified as V
import GHC.Float (scaleFloat)
import Nesterov.LinAlg.Vector
import Test.Tasty (TestTree, testGroup)
import Test.Tasty.HUnit (testCase, (@?=))
import Test.Tasty.QuickCheck hiding (scale, sized)

tests :: TestTree
tests =
  testGroup
    "Vector"
    [ testGroup "dimensions" dimensions,
      testGroup "updates" updates,
      testGroup "reductions" reductions,
      testGroup "norm2 at the ends of the range" extremes,
      testGroup "non-finite values" nonFinite
    ]

dimensions :: [TestTree]
dimensions =
  [ testProperty "sized accepts exactly the dimension" $ \(Values xs) n ->
      withDim n (\d -> toList' <$> sized d (V.fromList xs))
        === if length xs == max 0 n then Just xs else Nothing,
    testProperty "new is zero" $ \(NonNegative n) ->
      withDim n (\d -> toList' (runST (new d >>= freeze))) === replicate n 0,
    testProperty "thaw copies" $ \(Values xs) ->
      withVec (V.fromList xs) $ \x ->
        runST (thaw x >>= fill 1 >> pure (toList' x)) === xs,
    testProperty "freeze copies" $ \(Values xs) ->
      withVec (V.fromList xs) $ \x ->
        toList' (runST (thaw x >>= \y -> freeze y <* fill 1 y)) === xs
  ]

-- | Each with its operand in both forms, since the two are read differently.
updates :: [TestTree]
updates =
  [ testProperty "copy" $ \(Pairs ps) ->
      onPairs ps copy copy (map fst ps),
    testProperty "fill" $ \(Values xs) (Value a) ->
      onOne xs (fill a) === map (const a) xs,
    testProperty "scale" $ \(Values xs) (Value a) ->
      onOne xs (scale a) === map (a *) xs,
    testProperty "axpy" $ \(Pairs ps) (Value a) ->
      onPairs ps (axpy a) (axpy a) [a * x + y | (x, y) <- ps],
    testProperty "axpy onto its own operand" $ \(Values xs) (Value a) ->
      onOne xs (\x -> axpy a x x) === [a * x + x | x <- xs],
    testProperty "copy onto its own operand" $ \(Values xs) ->
      onOne xs (\x -> copy x x) === xs
  ]

-- | The sums are equal to the list's, not close to it: both are in index order
-- (DESIGN.md §4.6 rule 4).
reductions :: [TestTree]
reductions =
  [ testProperty "dot" $ \(Pairs ps) ->
      let (xs, ys) = unzip ps
          expected = foldl' (+) 0 (zipWith (*) xs ys)
       in withVec (V.fromList xs) $ \x ->
            case sized (dim x) (V.fromList ys) of
              Nothing -> counterexample "unequal lengths" False
              Just y ->
                conjoin
                  [ runST (dot x y) === expected,
                    runST (thaw y >>= dot x) === expected,
                    runST (thaw x >>= \x' -> dot x' y) === expected,
                    runST (bindBoth (thaw x) (thaw y) dot) === expected
                  ],
    testProperty "norm1" $ \(Values xs) ->
      reduced norm1 norm1 xs (=== foldl' (+) 0 (map abs xs)),
    testProperty "norm2" $ \(Values xs) ->
      reduced norm2 norm2 xs (`isNorm2Of` xs),
    testProperty "normInf" $ \(Values xs) ->
      reduced normInf normInf xs (=== foldl' max 0 (map abs xs))
  ]
  where
    bindBoth a b f = do
      x <- a
      y <- b
      f x y

extremes :: [TestTree]
extremes =
  [ testProperty "where the squares overflow or underflow" $ \(Values xs) ->
      forAll (elements [-1074, -1060, -600, -520, -485, -480, 500, 511, 600, 940]) $ \k ->
        let ys = map (scaleFloat k) xs
         in reduced norm2 norm2 ys (`isNorm2Of` ys),
    testCase "the largest number" $
      norm2Of [largest] @?= largest,
    testCase "the smallest number" $
      norm2Of [smallest] @?= smallest,
    testCase "a norm that overflows" $
      norm2Of [largest, largest] @?= infinity
  ]

nonFinite :: [TestTree]
nonFinite =
  [ testProperty "allFinite" $ \(Values xs) ->
      reduced allFinite allFinite xs (=== True),
    testProperty "allFinite finds one anywhere" $ \(Spoiled bad xs) ->
      counterexample (show bad) $ reduced allFinite allFinite xs (=== False),
    testProperty "the norms keep it" $ \(Spoiled bad xs) ->
      let kept r = counterexample (show r) (if isNaN bad then isNaN r else r == infinity)
       in conjoin
            [ reduced norm1 norm1 xs kept,
              reduced norm2 norm2 xs kept,
              reduced normInf normInf xs kept
            ],
    -- BLAS may skip the work for a factor of 0, which would hide it.
    testProperty "a factor of 0 does not hide it" $ \(Spoiled _ xs) ->
      withVec (V.fromList xs) $ \x ->
        conjoin
          [ counterexample "scale" $ any isNaN (onOne xs (scale 0)),
            counterexample "axpy" $
              any isNaN (toList' (runST (new (dim x) >>= \y -> axpy 0 x y >> freeze y))),
            counterexample "dot" $ isNaN (runST (new (dim x) >>= dot x))
          ],
    testCase "isFinite" $
      map isFinite [0, largest, -largest, smallest, infinity, -infinity, nan]
        @?= [True, True, True, True, False, False, False]
  ]

-- | A list after an update in place.
onOne :: [Double] -> (forall s n. MVec s n -> ST s ()) -> [Double]
onOne xs f = withVec (V.fromList xs) $ \x -> toList' (runST (thaw x >>= \y -> f y >> freeze y))

-- | Whether an update of each pair's second by its first gives the list, with
-- the first immutable and mutable.
onPairs ::
  [(Double, Double)] ->
  (forall s n. Vec n -> MVec s n -> ST s ()) ->
  (forall s n. MVec s n -> MVec s n -> ST s ()) ->
  [Double] ->
  Property
onPairs ps f g expected =
  withVec (V.fromList (map fst ps)) $ \x ->
    case sized (dim x) (V.fromList (map snd ps)) of
      Nothing -> counterexample "unequal lengths" False
      Just y ->
        conjoin
          [ toList' (runST (thaw y >>= \y' -> f x y' >> freeze y')) === expected,
            toList' (runST (thaw x >>= \x' -> thaw y >>= \y' -> g x' y' >> freeze y')) === expected
          ]

-- | Whether a reduction's result is as expected, of an immutable vector and a
-- mutable one.
reduced ::
  (forall s n. Vec n -> ST s a) ->
  (forall s n. MVec s n -> ST s a) ->
  [Double] ->
  (a -> Property) ->
  Property
reduced f g xs expected =
  withVec (V.fromList xs) $ \x ->
    conjoin [expected (runST (f x)), expected (runST (thaw x >>= g))]

norm2Of :: [Double] -> Double
norm2Of xs = withVec (V.fromList xs) (\x -> runST (norm2 x))

-- | Whether a number is the list's Euclidean norm to rounding, by comparing its
-- square in exact arithmetic. The second term is for a subnormal norm, which
-- has an absolute error and not a relative one.
isNorm2Of :: Double -> [Double] -> Property
isNorm2Of r xs =
  counterexample (show r) $
    isFinite r && abs (r' * r' - exact) <= 1e-13 * exact + 4 * r' * toRational smallest
  where
    r' = toRational r
    exact = sum [toRational x * toRational x | x <- xs]

toList' :: Vec n -> [Double]
toList' = V.toList . toVector

infinity, nan, largest, smallest :: Double
infinity = 1 / 0
nan = 0 / 0
largest = 1.7976931348623157e308
smallest = 5.0e-324

-- | A number of ordinary magnitude, so that no sum of products overflows.
newtype Value = Value Double
  deriving stock (Show)

instance Arbitrary Value where
  arbitrary = Value <$> oneof [arbitrary, scaleFloat <$> choose (-60, 60) <*> arbitrary, pure 0]
  shrink (Value x) = Value <$> shrink x

newtype Values = Values [Double]
  deriving stock (Show)

instance Arbitrary Values where
  arbitrary = Values . map (\(Value x) -> x) <$> arbitrary
  shrink (Values xs) = Values <$> shrink xs

-- | Two lists of the same length.
newtype Pairs = Pairs [(Double, Double)]
  deriving stock (Show)

instance Arbitrary Pairs where
  arbitrary = Pairs . map (\(Value x, Value y) -> (x, y)) <$> arbitrary
  shrink (Pairs ps) = Pairs <$> shrink ps

-- | A list with one infinity or NaN in it, and which.
data Spoiled = Spoiled Double [Double]
  deriving stock (Show)

instance Arbitrary Spoiled where
  arbitrary = do
    Values before <- arbitrary
    Values after <- arbitrary
    bad <- elements [infinity, -infinity, nan]
    pure (Spoiled bad (before <> [bad] <> after))
