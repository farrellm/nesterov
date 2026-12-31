-- | M0 smoke test: the package builds, links and is wired (DESIGN.md §1.3).
module Test.Nesterov.BlackBox (tests) where

import Nesterov.BlackBox (components)
import Test.Tasty (TestTree, testGroup)
import Test.Tasty.HUnit (testCase, (@?=))

tests :: TestTree
tests =
  testGroup
    "nesterov-blackbox"
    [ testCase "every component is wired" $
        map fst components @?= ["nesterov-blackbox", "nesterov", "nesterov-linalg"]
    ]
