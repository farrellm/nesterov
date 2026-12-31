module Main (main) where

import Test.Nesterov.LinAlg qualified
import Test.Nesterov.LinAlg.Index (ExpectChecked)
import Test.Tasty (defaultIngredients, defaultMainWithIngredients, includingOptions)
import Test.Tasty.Options (OptionDescription (..))

main :: IO ()
main =
  defaultMainWithIngredients
    (includingOptions [Option (Proxy @ExpectChecked)] : defaultIngredients)
    Test.Nesterov.LinAlg.tests
