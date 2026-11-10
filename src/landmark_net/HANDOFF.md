# Landmark network: handoff

Written 2026-11-10 for whoever continues this work. Branch `landmark-net` of
LightSuite; everything is in `src/landmark_net/` plus `demos/ls_landmark_net.m`.

## What this is

A network that takes a 20 µm volume (brain, straightened spinal cord, atlas
template) or a single 2D section and returns a saliency map, and from it a
point cloud for downstream use such as point-cloud registration. The points
are the user's registration landmarks generalised: the network is trained on
the landmark pairs users placed in the control point GUIs, and the cloud must
contain the places users clicked. Every point sits on an intensity edge of the
data.

## Pipeline

| step | function | what it does |
|---|---|---|
| samples | `lmListSamples` | finds registered brains and cords under the dataset root |
| clicks | `lmBrainClicks`, `lmCordClicks`, `lmCordVolume` | user landmarks in voxel coordinates of the stored volume, and the paired atlas landmarks |
| orientation | `lmSampleOrientation`, `lmOrient` | orientation vector and the rotation `R0` (atlas offset to volume offset) from the registration |
| dataset | `lmBuildDataset` | one `.mat` per volume: quantised volume `xq`, clicks `pts`, clicks snapped to edges `snap`, other users' landmarks carried in through the atlas `ignore`, `permvec`, `R0`; `index.mat` |
| edges | `lmNormalizeVolume`, `lmNetInput`, `lmEdgeMap`, `lmSnapToEdge` | intensity scale, thin contrast edges, snapping |
| training | `lmBuildNetwork`, `lmMakePatch`, `lmTrainNetwork` | 2D ResNet-18 U-Net trained on slices |
| inference | `lmPredictHeatmap` | an image directly; a volume slice by slice along its three dimensions, averaged |
| points | `lmExtractPoints`, `lmDetectLandmarks` | edge voxels with high score, thinned to 4 voxels apart, sub-voxel refined |
| evaluation | `lmEvaluate`, `lmEvaluateSample` | recall-based threshold, per-sample clouds and figures, summary figures |

## Where things are

- Input data: `D:\LightSuiteZenodo\data` (34 TRAP2 brains, 9 barrel brains of
  which 2 are duplicates, 5 cords). Read-only.
- `D:\DATA_folder\Mice\<id>\Anatomy\elastix_temp\fixed.txt`: needed for 9
  brains, see "Click geometry". Read-only.
- `D:\LightSuiteLandmarkNet\dataset`: 48 files, 18 GB.
- `D:\LightSuiteLandmarkNet\model\landmark_net.mat`: the current model
  (variable `model`: `net`, `detect.Threshold`, `detect.MinE`, `detect.MinDist`,
  `trainopts`, `log`, `split`). `r18_iter6000_model.mat` and
  `r18_iter7500_model.mat` are earlier stages; the other `.mat` files there
  are from abandoned 3D attempts.
- `D:\LightSuiteLandmarkNet\evaluation`: validation + test samples and both
  atlases. `evaluation_train`: the training samples, same threshold.
- Atlases are found on the MATLAB path: `average_template_10.nii.gz`
  (`D:\AllenAtlas\2020_annotation`), cord atlas via `Segments.csv`.
- `src/landmark_net` is not on the saved MATLAB path: `addpath` it.

## Design decisions and why

Each of these was reached by measurement; the alternatives were tried and
failed.

1. **Target is the click density across users, not a sample's own clicks.**
   A brain has about 270 clicks; another user clicks the same structures at
   other points. Scoring edge voxels by where other users clicked (carried
   through atlas and registration) predicts a held-out brain's clicks with AUC
   0.95-0.97. Trained on own clicks only, every variant stayed at AUC 0.68
   (edge strength alone gives 0.61-0.71). The target is the sum of Gaussians
   (height `WeakAmplitude` 0.1, sigma 4.5 voxels) over other users' landmarks,
   capped at 1, plus a peak of 1 (sigma 2.5) at the sample's own snapped
   clicks. On the atlases the density is the whole target.
2. **Atlas orientation.** Slices are cut in atlas orientation using `R0`,
   then mirrored left-right (brains), rotated up to 25 degrees about a random
   axis, zoomed. Random axis permutations made learning far too slow.
3. **2D network on slices.** Users annotate on slices. A 2D pass over the data
   is cheap; the 3D U-Nets at 20 µm and 40 µm were too slow to converge. The
   encoder is an ImageNet-pretrained ResNet-18 (support package "Deep Learning
   Toolbox Model for ResNet-18 Network", installed on this machine).
4. **Volumes: three slicing directions, averaged.** Mean was marginally better
   than max and geometric mean on all validation volumes.
5. **Sharpness comes from the edge map, not the network.** The heatmap picks
   which structures count; points are only placed on non-maximum-suppressed
   contrast edges and refined across the edge.
6. **Cords: density scaled by 2 x nBrains / nCords** (15.5). With 4 training
   cords against 31 brains the unscaled cord targets sat below any threshold
   calibrated on brains.
7. **Threshold by click recall.** Default threshold = the score at which 90%
   of the validation users' clicks have a point within 6 voxels (120 µm).
   A tolerance of 4 voxels cannot be met because points are kept 4 voxels
   apart.

## Click geometry (do not redo)

- Brain atlas clicks are stored directly, in the 20 µm template
  (`imresize3(average_template_10, 0.5)`).
- Brain sample clicks are stored in the GUI's pre-aligned frame. The
  pre-alignment is rebuilt exactly by `lmBrainClicks`: from `ori_trans` in the
  landmark file; or as `fit(atlas clicks -> GUI clicks) o affine`, where the
  right one of two historical fitting rules is recognised because only it
  returns a similarity; or, for YX014, YX015, YX016, YX019, YX021, YX026,
  YX027, YX028, YX050, from the elastix point file in `D:\DATA_folder`.
  Checked against those point files for 36 brains: agreement 1e-8 voxels
  (YX003: 0.44).
- `regopts.mat` in `D:\DATA_folder` is not a reliable source of the
  pre-alignment (overwritten by later runs).
- Cord clicks are on the straightened volume, rebuilt by `lmCordVolume`; the
  atlas clicks go back through `regopts.affine_atlas_to_samp` and the
  rostrocaudal flip. Consistency check passes at 1e-13.
- The registration places a click's atlas partner 3-6 voxels (median) from
  the click itself, which is why other users' landmarks are a density and not
  exact labels.

## Results (model after 10,000 iterations, threshold 0.244)

Ranking of clicks against all tissue edge voxels (AUC), held-out data:
validation brains 0.92 and 0.945, held-out users' clicks on the atlas 0.92,
cord atlas 0.85, held-out cord 0.79. A single slicing direction (what a 2D
image gets) is within 0.01 of the fused volume.

At the default threshold, clicks with a point within 120 µm:

| sample | split | points | recall |
|---|---|---|---|
| DK026, YX012, YX027, YX056 | validation | 64k-75k | 87-92% |
| DK028, YX009, YX019, YX045, YX049 | test | 65k-79k | 80-92% |
| YX031 | test | 70k | 72% |
| cord05 | test | 27k | 83% |
| atlas, held-out users | - | 47k | 81% |
| cord atlas, held-out users | - | 25k | 88% |

With about 5,000 points per brain the network finds 40-55% of a held-out
user's clicks; a cloud of the same size made of the strongest edges or of
random edge voxels finds about 5%. At the default threshold the cloud is so
dense that random edge voxels also reach 50-70% on brains.

## Known weaknesses

- **Cords.** Only 4 training cords. At the default threshold the network is
  no better than random edge voxels on the held-out cord (83% against 91%).
- **Clicks without an edge.** 5-9% of clicks per brain have no contrast edge
  within 3 voxels; they are left out of training and can only be matched by
  the nearest edge point.
- **YX031** has 630 clicks, many in places other users do not click.
- **Tilt.** Training covers tilts of about 25 degrees from atlas orientation.
  DK025 and YX015 are tilted 43-49 degrees after the standard permutation and
  YX026 is mounted upside down; such samples need a correct orientation
  vector, or more rotation in training.
- The 2D path expects an image laid out like a slice of an atlas-oriented
  volume. It is not told which plane it is.

## Open items

1. **Slices from `D:\AnasBrains`** (requested 2026-11-10): add slice-module
   brains to the dataset. In progress, see the section below when it exists.
2. **Exact GUI planes** (deferred by the user): train on the oblique planes
   the GUI actually showed, in which several clicks lie exactly, instead of
   atlas planes with random tilt. The pre-alignment needed for this is what
   `lmBrainClicks` reconstructs.
3. A final model trained on all samples (the current one never saw the
   validation and test samples).

## Practical traps

- One GPU job at a time on this machine (RTX A4000 16 GB, 64 GB RAM). Two
  MATLAB trainings at once crash each other, and each holds about 16 GB of
  RAM for the volumes.
- Do not edit `lmTrainNetwork.m`, `lmMakePatch.m`, `lmNetInput.m` or
  `lmBuildNetwork.m` while a training is running.
- Scripted `sed` inserts into `.m` files fail silently when the pattern does
  not match. Check with `grep` after every scripted edit.
- `git` is available in Git Bash, not in PowerShell. MATLAB:
  `"/c/Program Files/MATLAB/R2024a/bin/matlab" -batch "script"`.
- Exports use `;` as the CSV delimiter.
- The working tree has unrelated uncommitted changes by the user outside
  `src/landmark_net`; commit only landmark-net files.
