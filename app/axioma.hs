-- | Smoke tests for circuits-pca.
module Main where

import Circuit.Channel (Lens, applyLens, lens)
import Circuit.Diff.Circuit (runDiff)
import Circuit.PCA
import Circuit.PCA.Diff
  ( projectRowsD,
    reconstructD,
    reconstructionLossD,
    scoresD,
  )
import Control.Exception (SomeException, evaluate, try)
import Data.Vector.Storable qualified as VS
import Data.Vector.Unboxed qualified as VU
import NumHask.Array.Storable (Array)
import NumHask.Array.Storable qualified as A
import Numeric.LinearAlgebra qualified as LA
import System.Exit (exitFailure, exitSuccess)
import Prelude

assert :: String -> Bool -> IO ()
assert msg True = putStrLn ("ok  — " ++ msg)
assert msg False = do
  putStrLn ("FAIL — " ++ msg)
  exitFailure

-- | Turn a pure exception into a named assertion failure so the captured red
-- run identifies both the witness and the error that fired it.
assertEvaluated :: String -> Bool -> IO ()
assertEvaluated msg b = do
  result <- try (evaluate b) :: IO (Either SomeException Bool)
  case result of
    Left err -> do
      putStrLn ("caught — " ++ msg ++ ": " ++ show err)
      assert msg False
    Right ok -> assert msg ok

-- | Simple 2D cloud elongated on x = y.
--
-- Four points roughly along the diagonal.
sample2d :: A.Array Double
sample2d =
  A.array
    [4, 2]
    ( [ 1,
        1,
        2,
        2,
        3,
        3,
        4,
        4
      ] ::
        [Double]
    )

-- | A full-rank 2D cloud. A one-component model has nonzero reconstruction
-- error and a nonzero loss gradient on this batch.
sampleNonDiagonal :: A.Array Double
sampleNonDiagonal =
  A.array
    [3, 2]
    ( [ 0,
        0,
        2,
        0,
        0,
        1
      ] ::
        [Double]
    )

almostEq :: Double -> Double -> Bool
almostEq a b = abs (a - b) < 1e-6

almostEqV :: VS.Vector Double -> VS.Vector Double -> Bool
almostEqV a b =
  VS.length a == VS.length b
    && VS.and (VS.zipWith almostEq a b)

almostEqA :: Array Double -> Array Double -> Bool
almostEqA a b =
  A.shape a == A.shape b
    && almostEqV (A.asVector a) (A.asVector b)

nonzeroV :: VS.Vector Double -> Bool
nonzeroV = VS.any (\x -> abs x > 1e-6)

almostEqEps :: Double -> Double -> Double -> Bool
almostEqEps eps a b = abs (a - b) < eps

almostEqEpsV :: Double -> VS.Vector Double -> VS.Vector Double -> Bool
almostEqEpsV eps a b =
  VS.length a == VS.length b
    && VS.and (VS.zipWith (almostEqEps eps) a b)

-- | Classical pair face for one row, the old get\/put shape of 'rowLens'.
classicalRowFace :: PCAModel -> VS.Vector Double -> (VS.Vector Double, VS.Vector Double -> VS.Vector Double)
classicalRowFace model row =
  case toMatrix (pcaComponents model) of
    Nothing -> error "classicalRowFace: components not rank-2"
    Just vk ->
      let meanV = A.asVector (pcaMean model)
          xc = VS.zipWith (-) row meanV
          sc = LA.flatten (LA.asRow xc LA.<> vk)
          reconFor scv =
            VS.zipWith (+) meanV (LA.flatten (LA.asRow scv LA.<> LA.tr vk))
          err = VS.zipWith (-) row (reconFor sc)
       in (sc, \sc' -> VS.zipWith (+) (reconFor sc') err)

-- | Same row face expressed with Circuit.Channel.lens.
polyRowFace :: PCAModel -> Lens (VS.Vector Double) (VS.Vector Double) (->) (VS.Vector Double) (VS.Vector Double)
polyRowFace model = lens get put
  where
    vk = case toMatrix (pcaComponents model) of
      Nothing -> error "polyRowFace: components not rank-2"
      Just v -> v
    meanV = A.asVector (pcaMean model)
    scoresFor row =
      let xc = VS.zipWith (-) row meanV
       in LA.flatten (LA.asRow xc LA.<> vk)
    reconFor sc =
      VS.zipWith (+) meanV (LA.flatten (LA.asRow sc LA.<> LA.tr vk))
    get = scoresFor
    put row sc' =
      VS.zipWith (+) (reconFor sc') (VS.zipWith (-) row (reconFor (scoresFor row)))

-- | Single-row reconstruction through the public 'reconstruct'.
reconstructRow :: PCAModel -> VS.Vector Double -> VS.Vector Double
reconstructRow model sc =
  A.asVector (reconstruct model (A.array [1, VS.length sc] (VS.toList sc)))

-- | Reconstruction residual for one row at scores @sc@.
rowResidual :: PCAModel -> VS.Vector Double -> VS.Vector Double -> VS.Vector Double
rowResidual model row sc = VS.zipWith (-) row (reconstructRow model sc)

-- | Central-difference gradient of the reconstruction loss w.r.t. the flat
-- input vector.
finiteDiffGrad :: PCAModel -> Array Double -> Double -> VS.Vector Double
finiteDiffGrad model x eps =
  let base = A.asVector x
      sh = VU.toList (A.shape x)
      lossAt v = fst (runDiff (reconstructionLossD model) (A.array sh (VS.toList v)))
      central i _ =
        let vp = VS.imap (\j v -> if i == j then v + eps else v) base
            vm = VS.imap (\j v -> if i == j then v - eps else v) base
         in (lossAt vp - lossAt vm) / (2 * eps)
   in VS.imap central base

-- | Independent adjoint reference for scores: dX = dY Vᵀ.
scoresPullbackReference :: PCAModel -> Array Double -> Array Double
scoresPullbackReference model dy =
  case (toMatrix dy, toMatrix (pcaComponents model)) of
    (Just d, Just v) -> fromMatrix (d LA.<> LA.tr v)
    _ -> error "scoresPullbackReference: rank-2 arrays expected"

-- | Independent adjoint reference for reconstruction: dS = dX V.
reconstructPullbackReference :: PCAModel -> Array Double -> Array Double
reconstructPullbackReference model dx =
  case (toMatrix dx, toMatrix (pcaComponents model)) of
    (Just d, Just v) -> fromMatrix (d LA.<> v)
    _ -> error "reconstructPullbackReference: rank-2 arrays expected"

-- | Independent adjoint reference for projection: dXin = dXout V Vᵀ.
projectRowsPullbackReference :: PCAModel -> Array Double -> Array Double
projectRowsPullbackReference model dx =
  case (toMatrix dx, toMatrix (pcaComponents model)) of
    (Just d, Just v) -> fromMatrix ((d LA.<> v) LA.<> LA.tr v)
    _ -> error "projectRowsPullbackReference: rank-2 arrays expected"

-- | Independent residual reference for the loss pullback at cotangent @dl@.
reconstructionLossGradientReference :: PCAModel -> Array Double -> Double -> Array Double
reconstructionLossGradientReference model x dl =
  case (toMatrix x, toMatrix (projectRows model x)) of
    (Just m, Just xh) ->
      let r = m - xh
          n = fromIntegral (LA.rows m * LA.cols m) :: Double
       in fromMatrix (LA.cmap (\e -> 2 * dl / n * e) r)
    _ -> error "reconstructionLossGradientReference: rank-2 arrays expected"

main :: IO ()
main = do
  putStrLn "circuits-pca verify"

  let (xc, mu) = centerColumns sample2d
  assert "mean shape [2]" (A.shape mu == A.shape (A.array [2] ([0, 0] :: [Double])))
  -- mean should be (2.5, 2.5)
  let meanV = A.asVector mu
  assert "column mean ~ 2.5" (almostEq (meanV VS.! 0) 2.5 && almostEq (meanV VS.! 1) 2.5)

  let g = gramFeatures xc
  assert "gram is 2×2" (case toMatrix g of Just m -> LA.rows m == 2 && LA.cols m == 2; _ -> False)

  let model = fit 1 sample2d
  assert "k=1" (pcaK model == 1)
  assert "one singular value" (VS.length (pcaSingularValues model) == 1)

  let sc = scores model sample2d
  assert "scores shape 4×1" $
    case toMatrix sc of
      Just m -> LA.rows m == 4 && LA.cols m == 1
      _ -> False

  let xh = projectRows model sample2d
  assert "project shape 4×2" $
    case toMatrix xh of
      Just m -> LA.rows m == 4 && LA.cols m == 2
      _ -> False

  -- First PC should align with the diagonal (≈ equal components)
  case toMatrix (pcaComponents model) of
    Just vk -> do
      let a = vk LA.! 0 LA.! 0
          b = vk LA.! 1 LA.! 0
      assert "PC1 ~ equal |loadings|" (almostEq (abs a) (abs b))
    Nothing -> assert "components matrix" False

  -- row lens: view major, set major preserves residual structure
  let row0 = VS.fromList [1, 1]
      maj = viewMajor model row0
      row0' = setMajor model maj row0
  assert "setMajor . viewMajor ~ id on diagonal row" (almostEqV row0 row0')

  -- optic laws smoke: set then view
  let maj2 = VS.map (* 2) maj
      row2 = setMajor model maj2 row0
      maj2' = viewMajor model row2
  assert "view . set ~ id on major" (almostEqV maj2 maj2')

  -- Off-subspace row lens: exact residual retention across two successive sets.
  let modelND = fit 1 sampleNonDiagonal
      rowOff = VS.fromList [1, 1] :: VS.Vector Double
      scOff = viewMajor modelND rowOff
      res0 = rowResidual modelND rowOff scOff
      sc1 = VS.map (+ 2.5) scOff
      row1 = setMajor modelND sc1 rowOff
      res1 = rowResidual modelND row1 sc1
      sc2 = VS.map (subtract 1.75) sc1
      rowOff2 = setMajor modelND sc2 row1
      res2 = rowResidual modelND rowOff2 sc2
      meaningfulResidual = VS.maximum (VS.map abs res0) > 1e-2
  assert "off-subspace fixture has meaningful residual" meaningfulResidual
  -- Floating add/subtract roundoff is below 1e-12; a lost or reprojected
  -- residual changes these vectors by O(1e-2) or more.
  assert
    "first set retains exact residual"
    (almostEqEpsV 1e-12 res1 res0)
  assert
    "second successive set retains exact residual"
    (almostEqEpsV 1e-12 res2 res0)

  -- Circuit.Channel.lens row face matches the classical pair face and public rowLens.
  let checkPolyRow row scNew =
        let (getClassical, putClassical) = classicalRowFace modelND row
            (getPoly, putPoly) = applyLens (polyRowFace modelND) row
            (getPublic, putPublic) = applyLens (rowLens modelND) row
         in getClassical == getPoly
              && getPoly == getPublic
              && putClassical scNew == putPoly scNew
              && putPoly scNew == putPublic scNew
      polyRows = [rowOff, VS.fromList [0, 0], VS.fromList [2, -1]]
      polyScores = [VS.fromList [3.25], VS.fromList [-1.5]]
  assert
    "Circuit.Channel.lens row face matches classical and public faces"
    (and [checkPolyRow row scNew | row <- polyRows, scNew <- polyScores])

  -- diff-through-PCA-use: reconstruction loss gradient vs finite differences
  let (_, pb) = runDiff (reconstructionLossD model) sample2d
      grad = A.asVector (pb 1.0)
      fd = finiteDiffGrad model sample2d 1e-5
  assert "reconstruction loss grad ~ finite diff" (almostEqV grad fd)

  -- All differentiable maps accept the rank-one mean of a real fitted model.
  let scoresND = scores modelND sampleNonDiagonal
      (scoresActual, scoresPb) = runDiff (scoresD modelND) sampleNonDiagonal
      (reconstructActual, reconstructPb) = runDiff (reconstructD modelND) scoresND
      (projectActual, projectPb) = runDiff (projectRowsD modelND) sampleNonDiagonal
  assertEvaluated "scoresD primal parity with scores" (almostEqA scoresND scoresActual)
  assertEvaluated
    "reconstructD primal parity with reconstruct"
    (almostEqA (reconstruct modelND scoresND) reconstructActual)
  assertEvaluated
    "projectRowsD primal parity with projectRows"
    (almostEqA (projectRows modelND sampleNonDiagonal) projectActual)

  -- Nonzero cotangents discriminate each adjoint from a zero pullback.
  let scoreCotangent = A.array [3, 1] ([0.25, -0.5, 0.75] :: [Double])
      ambientCotangent =
        A.array
          [3, 2]
          ( [ 0.1,
              -0.2,
              0.3,
              0.4,
              -0.5,
              0.6
            ] ::
              [Double]
          )
      scoresGradient = scoresPb scoreCotangent
      reconstructGradient = reconstructPb ambientCotangent
      projectGradient = projectPb ambientCotangent
  assertEvaluated
    "scoresD nonzero cotangent ~ independent dY Vᵀ"
    (almostEqA (scoresPullbackReference modelND scoreCotangent) scoresGradient)
  assertEvaluated
    "reconstructD nonzero cotangent ~ independent dX V"
    (almostEqA (reconstructPullbackReference modelND ambientCotangent) reconstructGradient)
  assertEvaluated
    "projectRowsD nonzero cotangent ~ independent dX V Vᵀ"
    (almostEqA (projectRowsPullbackReference modelND ambientCotangent) projectGradient)

  -- The non-diagonal batch makes both the loss and its gradient nonzero.
  let (lossND, lossPbND) = runDiff (reconstructionLossD modelND) sampleNonDiagonal
      lossGradientND = A.asVector (lossPbND 1.0)
      lossReferenceND = reconstructionLossGradientReference modelND sampleNonDiagonal 1.0
      lossFiniteDiffND = finiteDiffGrad modelND sampleNonDiagonal 1e-5
  assert "non-diagonal reconstruction loss > 0" (lossND > 1e-6)
  assert "non-diagonal reconstruction gradient is nonzero" (nonzeroV lossGradientND)
  assertEvaluated
    "reconstruction loss nonzero gradient ~ independent residual reference"
    (almostEqV lossGradientND (A.asVector lossReferenceND))
  assertEvaluated
    "reconstruction loss nonzero gradient ~ finite diff"
    (almostEqV lossGradientND lossFiniteDiffND)

  putStrLn "all ok"
  exitSuccess
