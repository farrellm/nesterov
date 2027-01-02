-- | M0 smoke test: the package builds, links and is wired (DESIGN.md §1.3).
module Test.Nesterov.LinAlg (tests) where

import Nesterov.LinAlg (components)
import Test.Nesterov.LinAlg.Index qualified
import Test.Nesterov.LinAlg.Vector qualified
import Test.Tasty (TestTree, testGroup)
import Test.Tasty.HUnit (testCase, (@?=))

tests :: TestTree
tests =
  testGroup
    "nesterov-linalg"
    [ testCase "every component is wired" $
        map fst components @?= ["nesterov-linalg"],
      Test.Nesterov.LinAlg.Index.tests,
      Test.Nesterov.LinAlg.Vector.tests
    ]
