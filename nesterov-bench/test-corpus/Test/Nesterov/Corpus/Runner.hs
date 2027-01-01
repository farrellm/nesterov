-- | Finds the cases of a corpus directory and runs them.
module Test.Nesterov.Corpus.Runner
  ( Solver,
    Corpus,
    loadCorpus,
    corpusTests,
    tests,
  )
where

import Data.List (partition)
import Data.Map.Strict qualified as Map
import System.Directory (listDirectory)
import System.FilePath (takeExtension, (</>))
import Test.Nesterov.Corpus.Format (Expectation (..), Observed (..), mismatches, parseExpectation)
import Test.Tasty (TestTree, testGroup)
import Test.Tasty.HUnit (assertFailure, testCase, testCaseInfo, (@?=))

-- | Reads a problem file and solves it. 'Left' if the file cannot be read.
type Solver = FilePath -> IO (Either Text Observed)

-- | A directory of cases.
data Corpus = Corpus
  { directory :: FilePath,
    -- | What the directory holds besides its @README.md@ and the expectations.
    others :: [FilePath],
    -- | Each @.expect@ file, parsed.
    cases :: [(FilePath, Either Text Expectation)]
  }

-- | Reads the directory and every expectation in it, but no problem.
loadCorpus :: FilePath -> IO Corpus
loadCorpus directory = do
  entries <- sort . filter (/= "README.md") <$> listDirectory directory
  let (expectations, others) = partition ((== ".expect") . takeExtension) entries
  cases <- forM expectations $ \name ->
    (name,) . parseExpectation . decodeUtf8 <$> readFileBS (directory </> name)
  pure Corpus {directory, others, cases}

-- | One test for each case, and one that every other file is some case's problem.
corpusTests :: Map Text Solver -> Corpus -> TestTree
corpusTests solvers corpus =
  testGroup corpus.directory $
    testCaseInfo "every file belongs to a case" (show (length corpus.cases) <> " cases" <$ failOn (strays corpus))
      : [testCase name (failOn =<< runCase solvers corpus expectation) | (name, expectation) <- corpus.cases]
  where
    failOn [] = pass
    failOn failures = assertFailure (toString (intercalateLines failures))
    intercalateLines = mconcat . intersperse "\n"

-- | The files that no expectation names, each with what is wrong. A
-- subdirectory is one of them, because its cases would not run.
strays :: Corpus -> [Text]
strays corpus = [toText name <> ": no expectation names it" | name <- corpus.others, name `notElem` used]
  where
    used = [expectation.problem | (_, Right expectation) <- corpus.cases]

-- | Everything wrong with a case; nothing if it passes.
runCase :: Map Text Solver -> Corpus -> Either Text Expectation -> IO [Text]
runCase _ _ (Left message) = pure [message]
runCase solvers corpus (Right expectation)
  | expectation.problem `notElem` corpus.others = pure ["no problem file " <> toText expectation.problem]
  | otherwise = case Map.lookup expectation.solver solvers of
      Nothing -> pure ["no solver " <> expectation.solver]
      Just solve -> either one (mismatches expectation) <$> solve (corpus.directory </> expectation.problem)

-- | The runner on @fixtures/@, with solvers that do not solve.
tests :: TestTree
tests =
  testGroup
    "runner"
    [ testCase "each case's failures" $ do
        corpus <- fixtures
        results <- forM corpus.cases $ \(name, expectation) -> (name,) <$> runCase solvers corpus expectation
        results
          @?= [ ("malformed.expect", ["unknown field iteration"]),
                ("no-problem.expect", ["no problem file absent.txt"]),
                ("no-solver.expect", ["no solver absent"]),
                ("passes.expect", []),
                ("regressed.expect", ["outcome: expected PrimalInfeasible Full, got Solved Full", "objective: expected none, got 2.0", "iterations: expected 3, got 4"]),
                ("unreadable.expect", ["cannot read it"])
              ],
      testCase "a file that no case names" $ do
        corpus <- fixtures
        strays corpus @?= ["stray.txt: no expectation names it"]
    ]
  where
    fixtures = loadCorpus "test-corpus/fixtures"
    solvers =
      Map.fromList
        [ ("counts-lines", fmap (observe . length . lines . decodeUtf8) . readFileBS),
          ("cannot-read", const (pure (Left "cannot read it")))
        ]
    observe n = Right Observed {outcome = "Solved Full", objective = Just (fromIntegral n), iterations = 4}
