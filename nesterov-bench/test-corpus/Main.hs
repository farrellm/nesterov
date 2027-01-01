module Main (main) where

import Test.Nesterov.Corpus qualified
import Test.Nesterov.Corpus.Format qualified
import Test.Nesterov.Corpus.Runner qualified
import Test.Tasty (defaultMain, testGroup)

main :: IO ()
main = do
  corpus <- Test.Nesterov.Corpus.tests
  defaultMain $
    testGroup
      "nesterov-corpus"
      [Test.Nesterov.Corpus.Format.tests, Test.Nesterov.Corpus.Runner.tests, corpus]
