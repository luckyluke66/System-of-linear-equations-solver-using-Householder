module Main (main) where

import qualified Data.Matrix as M (
    multStd,
    identity,
    colVector,
    rowVector,
    scaleMatrix,
    fromList,
    getCol,
    getRow,
    nrows,
    ncols,
    minorMatrix,
    splitBlocks,
    joinBlocks, toList
    ) 
import Data.Matrix (Matrix)
import qualified Data.Vector as V (
    fromList, 
    zipWith, 
    sum, 
    length, 
    replicate,
    (!),
    (//),
    )
import Data.Vector (Vector)

cross :: Vector Double -> Vector Double -> Matrix Double
cross a b = M.multStd veca vecb
    where 
        veca = M.colVector a
        vecb = M.rowVector b


multVec :: Matrix Double -> Vector Double -> Vector Double
multVec mat vec = V.fromList $ M.toList (M.multStd mat v)
    where v = M.colVector vec

norm :: Vector Double -> Double
norm v = sqrt $ dot v v


vecDiff :: Vector Double -> Vector Double -> Vector Double
vecDiff x y = V.zipWith (-) x y


en :: Double -> Int -> Int -> Vector Double
en x n i = V.fromList v
    where v = replicate (i - 1) 0.0 ++ [x] ++ replicate (n - i) 0.0


dot :: Vector Double -> Vector Double -> Double
dot x y = V.sum $ V.zipWith (*) x y 


householder :: Vector Double -> Matrix Double
householder a = (M.identity n) - ((2 / aTa) `M.scaleMatrix` aaT)
    where 
        n = V.length a
        aaT = cross a a
        aTa = dot a a


householder_i :: Vector Double -> Int -> Matrix Double
householder_i a i = householder a'
    where 
        a' = vecDiff a (en (norm a) n i)
        n  = V.length a 
   

-- Matrix needs to be in REF
solveUpper :: Matrix Double -> Vector Double -> Maybe (Vector Double)
solveUpper mat vec
    | M.nrows mat /= M.ncols mat = Nothing
    | V.length vec /= M.nrows mat = Nothing
    | otherwise = backSub n (V.replicate n 0)
  where
    n = M.nrows mat
    eps = 1e-10
    backSub 0 solution = Just solution
    backSub i solution
        | abs pivot < eps = Nothing
        | otherwise = backSub (i - 1) updated
      where
        row = M.getRow i mat
        pivot = row V.! (i - 1)
        target = vec V.! (i - 1)
        known = dot row solution
        value = (target - known) / pivot
        updated = solution V.// [(i - 1, value)]


findHouseholderTra :: Matrix Double -> [Matrix Double]
findHouseholderTra mat  
        | M.nrows mat == 1 || M.ncols mat == 1 = [] 
        | otherwise = h1 : findHouseholderTra (M.minorMatrix 1 1 (M.multStd h1 mat))
    where 
        vec = M.getCol 1 mat
        h1  = householder_i vec 1


paddMatrix :: Int -> Matrix Double -> Matrix Double
paddMatrix m mat
    | m == n = mat
    | otherwise = M.joinBlocks (topLeft, topRight, bottomLeft, mat)
  where
    n = M.nrows mat
    k = m - n
    (topLeft, topRight, bottomLeft, _) = M.splitBlocks k k (M.identity m)


solve :: Matrix Double -> Vector Double -> Maybe (Vector Double)
solve mat vec = solveUpper a b
    where 
        n  = (M.ncols mat)
        hs = map (paddMatrix n) (findHouseholderTra mat)
        h  = foldl (\x y -> M.multStd y x) (M.identity n) hs
        a  = M.multStd h mat
        b  = multVec h vec
        

main :: IO ()
main = do
    let mat =  M.fromList 3 3 [3.0, -3.0, -1.0, 4.0, -4.0, 3.0, 0.0, 4.0, 2.0] :: Matrix Double
    let b = V.fromList [-6.0, 5.0, 14.0] :: Vector Double
    
    print $ solve mat b

    let mat2 = M.fromList 4 4 [1.0, 2.0, 3.0, 4.0, 2.0, 5.0, 2.0, 1.0, 2.0, 1.0, 5.0, 2.0, 4.0, 2.0, 1.0, 3.0] :: Matrix Double
    let b2 = V.fromList [30.0, 22.0, 27.0, 23.0] :: Vector Double

    print $ solve mat2 b2


