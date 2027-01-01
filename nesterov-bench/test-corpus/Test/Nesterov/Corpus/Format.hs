-- | The format of a corpus case's expectation, which
-- @nesterov/test/corpus/README.md@ describes, and its comparison with a solve.
module Test.Nesterov.Corpus.Format
  ( Expectation (..),
    Observed (..),
    parseExpectation,
    mismatches,
    tests,
  )
where

import Data.Map.Strict qualified as Map
import Data.Text qualified as Text
import Test.Tasty (TestTree, testGroup)
import Test.Tasty.HUnit (assertBool, testCase, (@?=))
import Prelude hiding (optional)

-- | What a case records.
data Expectation = Expectation
  { -- | The problem's file, in the same directory.
    problem :: FilePath,
    solver :: Text,
    -- | What the solve must report.
    expected :: Observed,
    -- | How far the objective may be off, relative to @max 1 |objective|@.
    tolerance :: Double
  }
  deriving stock (Eq, Show)

-- | What a solve reports.
data Observed = Observed
  { -- | The outcome's constructor, and its accuracy or stop reason if it has one.
    outcome :: Text,
    -- | Only for an outcome that holds a solution.
    objective :: Maybe Double,
    iterations :: Natural
  }
  deriving stock (Eq, Show)

-- | Reads an expectation. A field that is unknown, repeated, missing or
-- malformed is an error, so that a misspelt one is not ignored.
parseExpectation :: Text -> Either Text Expectation
parseExpectation text = do
  fields <- foldlM addField mempty (filter isField (Text.strip <$> lines text))
  problem <- toString <$> required fields "problem" word
  solver <- required fields "solver" word
  outcome <- required fields "outcome" (const (Right . unwords . words))
  objective <- optional fields "objective" finite
  iterations <- required fields "iterations" natural
  tolerance <- fromMaybe 1e-6 <$> optional fields "tolerance" finite
  when (tolerance < 0) $ Left "tolerance: negative"
  pure Expectation {problem, solver, expected = Observed {outcome, objective, iterations}, tolerance}
  where
    isField line = not (Text.null line || "#" `Text.isPrefixOf` line)
    addField fields line
      | Text.null rest = Left ("not a field: " <> line)
      | name `notElem` names = Left ("unknown field " <> name)
      | Map.member name fields = Left ("repeated field " <> name)
      | Text.null value = Left ("empty field " <> name)
      | otherwise = Right (Map.insert name value fields)
      where
        (name, rest) = Text.breakOn ":" line
        value = Text.strip (Text.drop 1 rest)
    names = ["problem", "solver", "outcome", "objective", "iterations", "tolerance"] :: [Text]
    word name value
      | [_] <- words value = Right value
      | otherwise = Left (name <> ": not one word: " <> value)
    natural name value = maybe (Left (name <> ": not a count: " <> value)) Right (readMaybe (toString value))
    finite name value = case readMaybe (toString value) of
      Just x | not (isNaN x || isInfinite x) -> Right x
      _ -> Left (name <> ": not a finite number: " <> value)

-- | A field that may be left out.
optional :: Map Text Text -> Text -> (Text -> Text -> Either Text a) -> Either Text (Maybe a)
optional fields name parse = traverse (parse name) (Map.lookup name fields)

-- | A field that may not.
required :: Map Text Text -> Text -> (Text -> Text -> Either Text a) -> Either Text a
required fields name parse = maybe (Left ("no field " <> name)) Right =<< optional fields name parse

-- | Each way in which a solve differs from its expectation. The iteration count
-- is compared exactly, because solvers are deterministic (D13).
mismatches :: Expectation -> Observed -> [Text]
mismatches expectation observed =
  [ name <> ": expected " <> this <> ", got " <> that
  | (name, False, this, that) <-
      [ ("outcome", want.outcome == observed.outcome, want.outcome, observed.outcome),
        ("objective", close want.objective observed.objective, render want.objective, render observed.objective),
        ("iterations", want.iterations == observed.iterations, show want.iterations, show observed.iterations)
      ]
  ]
  where
    want = expectation.expected
    render = maybe "none" show
    -- False when the observed objective is NaN.
    close (Just x) (Just y) = abs (x - y) <= expectation.tolerance * max 1 (abs x)
    close Nothing Nothing = True
    close _ _ = False

tests :: TestTree
tests =
  testGroup
    "format"
    [ testCase "every field, with a comment and a blank line" $
        parseExpectation (unlines ("# Why it is here." : "" : "tolerance: 1e-3" : solved))
          @?= Right expectation {tolerance = 1e-3},
      testCase "the tolerance is 1e-6 unless given" $
        parseExpectation (unlines solved) @?= Right expectation,
      testCase "no objective" $
        fmap (.expected.objective) (parseExpectation (unlines (without "objective"))) @?= Right Nothing,
      testGroup
        "rejected"
        [ testCase (toString name) $ parseExpectation (unlines fields) @?= Left message
        | (name, fields, message) <-
            [ ("a missing problem", without "problem", "no field problem"),
              ("a missing solver", without "solver", "no field solver"),
              ("a missing outcome", without "outcome", "no field outcome"),
              ("a missing count", without "iterations", "no field iterations"),
              ("an unknown field", "iteration: 7" : solved, "unknown field iteration"),
              ("a repeated field", "solver: admm" : solved, "repeated field solver"),
              ("an empty field", "objective:" : without "objective", "empty field objective"),
              ("a line that is not a field", "Solved" : solved, "not a field: Solved"),
              ("a negative count", "iterations: -1" : without "iterations", "iterations: not a count: -1"),
              ("an objective of NaN", "objective: NaN" : without "objective", "objective: not a finite number: NaN"),
              ("an objective that overflows", "objective: 1e999" : without "objective", "objective: not a finite number: 1e999"),
              ("a negative tolerance", "tolerance: -1" : solved, "tolerance: negative")
            ] ::
              [(Text, [Text], Text)]
        ],
      testGroup
        "comparison"
        [ testCase "equal" $ mismatches expectation expectation.expected @?= [],
          testCase "the objective is relative to a large value" $ do
            agrees 200.0001
            differs 200.0003,
          testCase "and absolute near zero" $ do
            let near = expectation {expected = expectation.expected {objective = Just 0}}
            mismatches near near.expected {objective = Just 1e-7} @?= []
            length (mismatches near near.expected {objective = Just 1e-5}) @?= 1,
          testCase "NaN never agrees" $ differs (0 / 0),
          testCase "one iteration more" $
            mismatches expectation expectation.expected {iterations = 8} @?= ["iterations: expected 7, got 8"],
          testCase "another accuracy" $
            mismatches expectation expectation.expected {outcome = "Solved Reduced"}
              @?= ["outcome: expected Solved Full, got Solved Reduced"],
          testCase "an objective on one side only" $ do
            let none = expectation.expected {objective = Nothing}
            mismatches expectation none @?= ["objective: expected 200.0, got none"]
            mismatches expectation {expected = none} expectation.expected @?= ["objective: expected none, got 200.0"]
        ]
    ]
  where
    solved = ["problem: p.mps", "solver: ipm", "outcome: Solved  Full", "objective: 2e2", "iterations: 7"]
    without field = filter (not . Text.isPrefixOf field) solved
    expectation =
      Expectation
        { problem = "p.mps",
          solver = "ipm",
          expected = Observed {outcome = "Solved Full", objective = Just 200, iterations = 7},
          tolerance = 1e-6
        }
    observing x = mismatches expectation expectation.expected {objective = Just x}
    agrees x = observing x @?= []
    differs x = assertBool (show x) (not (null (observing x)))
