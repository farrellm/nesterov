-- | The regression corpus (DESIGN.md §16.3), and the solvers that run it.
module Test.Nesterov.Corpus (tests) where

import Test.Nesterov.Corpus.Runner (Solver, corpusTests, loadCorpus)
import Test.Tasty (TestTree)

-- | One test for each case. Cabal runs a suite in its package's directory.
tests :: IO TestTree
tests = corpusTests solvers <$> loadCorpus "../nesterov/test/corpus"

-- | Each solver under the name that a case's @solver@ field gives it. Empty
-- until there is a solver (PLAN.md M3.7), so any case fails until then.
solvers :: Map Text Solver
solvers = mempty
