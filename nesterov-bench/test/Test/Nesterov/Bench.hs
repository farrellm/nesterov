-- | M0 smoke test: the package builds, links and is wired (DESIGN.md §1.3).
module Test.Nesterov.Bench (tests) where

import Nesterov.Bench (components)
import Test.Tasty (TestTree, testGroup)
import Test.Tasty.HUnit (testCase, (@?=))

tests :: TestTree
tests =
  testGroup
    "nesterov-bench"
    [ testCase "every component is wired" $
        map fst components @?= ["nesterov-bench", "nesterov-model", "nesterov-io", "nesterov-blackbox", "nesterov", "nesterov-linalg"]
    ]
