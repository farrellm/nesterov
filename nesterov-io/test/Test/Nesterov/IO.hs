-- | M0 smoke test: the package builds, links and is wired (DESIGN.md §1.3).
module Test.Nesterov.IO (tests) where

import Nesterov.IO (components)
import Test.Tasty (TestTree, testGroup)
import Test.Tasty.HUnit (testCase, (@?=))

tests :: TestTree
tests =
  testGroup
    "nesterov-io"
    [ testCase "every component is wired" $
        map fst components @?= ["nesterov-io", "nesterov", "nesterov-linalg"]
    ]
