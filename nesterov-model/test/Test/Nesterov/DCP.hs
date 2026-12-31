-- | M0 smoke test: the package builds, links and is wired (DESIGN.md §1.3).
module Test.Nesterov.DCP (tests) where

import Nesterov.DCP (components)
import Test.Tasty (TestTree, testGroup)
import Test.Tasty.HUnit (testCase, (@?=))

tests :: TestTree
tests =
  testGroup
    "nesterov-model"
    [ testCase "every component is wired" $
        map fst components @?= ["nesterov-model", "nesterov", "nesterov-linalg"]
    ]
