-- | The mixins are wired: this suite's @Prelude@ is relude (DESIGN.md §2.3).
module Test.Nesterov.Prelude (tests) where

import Test.Tasty (TestTree, testGroup)
import Test.Tasty.HUnit (testCase, (@?=))

tests :: TestTree
tests =
  testGroup
    "nesterov-prelude"
    [ testCase "the implicit Prelude is relude" $
        -- Neither name is in base's Prelude, and relude's head is total.
        head (toText ("total" :: String) :| []) @?= "total"
    ]
