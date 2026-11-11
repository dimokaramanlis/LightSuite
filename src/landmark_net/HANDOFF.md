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

1. **Slices from `D:\AnasBrains`** (requested 2026-11-10): done for three
   animals, see "Slices from D:\AnasBrains" below; the IoannaData brains
   are not usable as they are.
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

## Slices from D:\AnasBrains

Added 2026-11-10. Brains cut into physical sections and registered with the
slice module (`registerSlicesToAtlas`), with the landmarks users placed in
`matchControlPointsInSlices`. New kind `section` in the dataset.

### What was added

| animal | sections | landmarks | images | split |
|---|---|---|---|---|
| AM130 | 81 (80 um) | 2154 | `sample_register_20um.tif` | train |
| AM181 | 65 (80 um) | 1822 | rebuilt from `volume_registered` | train |
| YX029 | 73 (70 um) | 2064 | `sample_register_20um.tif` | test |

Files `D:\LightSuiteLandmarkNet\dataset\{AM130,AM181,YX029}.mat`, rows
appended to `index.mat` (copy of the old index: `index_before_slices.mat`).
The 48 old files and their rows are byte-for-byte untouched (checked:
`isequaln` on the old rows, file dates). Reproduce with
`lmBuildDataset(..., 'SliceRoot', 'D:\AnasBrains', 'Kinds', {'section'})`
(see `demos/ls_landmark_net.m`, step 1b).

Not used:
- **IoannaData (CGF027, 028, 033, 034, 035; 7291 landmarks)**: no
  `elastix_forward`/`elastix_reverse` files, no 20 um section images, no
  `volume_aligned`. The clicks pass the affine check, but without the
  B-spline they cannot be put on any image: affine-only carrying misses the
  clicks by a median of 6-7 pixels on the other animals. `volume_centered`
  is pre-alignment (dated after the registration, other size than
  `sliceinfo.size_proc`) and the per-section rigid alignment was never
  saved. Recovering them would need the original `lightsuite` folders
  (`E:\Ioanna_Project\...`, not on this machine) or estimating the rigid
  alignment per section.
- `YX029\lightsuite_old`: an earlier registration of the same animal whose
  clicks fail the affine check (11). The newest registration wins.

### Conventions (from the GUI and registration code)

- The GUI shows page k of `volume_for_inspection.tiff` permuted [3 1 2]:
  rows and columns unchanged, 20 um. A click is stored `[k row col]`; the
  dataset has `[x y k] = [col row k]`. `alignSliceVolume` resamples
  `sample_register_20um.tif` from the same aligned sections onto the same
  grid; its pages correlate 0.97-1.00 with channel 1 of the inspection
  volume, best shift 0. The registration uses the clicks directly as pixels
  of that file.
- Atlas clicks `[p - nlow, row, col]` are pixels of plane p of the atlas
  after `tformrigid_allen_to_samp_20um` on `space3d_sample_20um`. To the 20
  um template: `intrinsicToWorld(Rout, row, p, col)`, inverse rigid,
  AP + (atlasaplims(1)-1)/2. nlow = sliceids - saved plane = 0 in all
  samples (`lmSliceClicks`).
- Atlas -> section (`lmSliceAtlasToSection`): rigid, nearest section plane
  (dz in 20 um), the section's affine, then the inverse of the FORWARD
  B-spline file (elastix_forward, 20 um grid, origin 0) by fixed-point
  iteration. Points where the iteration does not converge are dropped.
- The rotation per section (`secA`) is the polar part of the rigid+affine
  map around the section's landmarks: in-plane angles within +-11 degrees
  (YX029 one at 21), no reflections.

### Verification

- Refitting `fitgeotform2d(atlas, hist, 'affine')` per section reproduces
  `tformaffine_tform_atlas_to_image` to 1e-13 on every section of all
  three (and of the IoannaData samples). This is the registration's own
  consistency: the click file is the one it used.
- The atlas plane the GUI showed (`imwarp` as in the GUI, 4 sections per
  animal) vs. the template sampled at my mapping: correlation 1.0000, mean
  difference 0.1-0.2 grey levels of ~90. The atlas-side conversion is exact.
- Own atlas clicks carried back onto the sections land on the user's
  clicks: median 0.27 px (YX029), 0.23 (AM181), 2.5 (AM130; an older
  registration with a softer point weight); affine only would be 6-7 px.
- Overlays (`slices_work\check1\*.png`, `evaluation_slices\dataset_*.png`):
  clicks on the brain outline, ventricles, hippocampus, midline; other
  users' landmarks fall on the same structures.
- AM181 images: the sections were processed again after registration (64
  pages vs 65 registered sections; the new pages correlate only 0.1-0.8
  with the registered ones), and the GUI then saved a near-empty landmark
  file in `lightsuite`. The registration's clicks are in
  `D:\AnasBrains\AM181\atlas2histology_tform.mat` (affine check 2e-13).
  Images are rebuilt from `volume_registered` (dated with the registration)
  by mapping every 20 um pixel through `slicePointsToAtlas`, 2x2 samples.
  Checked on AM130 against the true 20 um sections: correlation 0.85-0.94,
  residual shift <= 0.5 px (10 um); visually the same, slightly blurrier.
- 98-99% of section landmarks snap to an edge (median 1.0 px), against
  91-98% for the light-sheet brains.

### Training

`lmTrainNetwork` draws a section sample with weight 0.17
(`KindWeights [.5 .18 .11 .04 .17]`); a slice is one page only, rotated to
atlas coronal with `secA`, mirrored/rotated (25 deg)/zoomed in plane. Other
users' landmarks are rendered at their dz like off-plane landmarks of a
volume. Fine-tuned from the 10,000-iteration checkpoint to 14,000
(learning rate from 5.4e-5 down to 3e-6, 0.6 s/iter, 40 min), into
`D:\LightSuiteLandmarkNet\model_slices\landmark_net.mat`. The old model is
unchanged in `model\landmark_net.mat`, copy in
`landmark_net_before_slices.mat`. Validation loss 0.1126 -> 0.1094.

### Results (`evaluation_slices`, `evaluation_slices\after`)

Held-out animal YX029, each section alone as a 2D image, 2064 landmarks:

| | AUC | recall at default threshold | pts/section | edge / random, same count |
|---|---|---|---|---|
| before (thr 0.244) | 0.784 | 42.7% | 489 | 44.2% / 33.3% |
| after (thr 0.260) | 0.836 | 49.2% | 412 | 40.4% / 29.9% |

Training animals AM130 / AM181: AUC 0.80 / 0.77 -> 0.88 / 0.87.

Validation brains (fused AUC, before -> after): DK026 0.945 -> 0.946,
YX012 0.959 -> 0.960, YX027 0.923 -> 0.926, YX056 0.921 -> 0.924; recall at
the recalibrated threshold 89.5 / 91.8 / 86.9 / 90.2% (before 89.9 / 92.1 /
86.9 / 89.1%). Test brains within 1 point of before (YX031 71.6%), cord05
84.3% (83.1), atlas held-out users 80.7% (80.8), cord atlas 91.9% (88.1).
Nothing got worse beyond noise.

Single sections remain much harder than volumes (AUC 0.84 vs 0.92-0.96):
one view, no averaging over three planes, and YX029's user clicks ~28
points per section, many in uniform tissue.

### Open questions for the user

1. Channel: the GUI showed an RGB composite of the first three channels;
   the dataset uses the registration channel (DAPI) only.
2. AM181: is the parent-folder landmark file the right one, and are images
   rebuilt from `volume_registered` acceptable?
3. YX029 as the held-out animal (possibly a different user from AM130/181;
   70 vs 80 um sections). No section validation animal.
4. IoannaData: can the original lightsuite folders (with elastix files and
   `volume_for_inspection.tiff`) be copied? That would add 5 animals.
5. `model_slices` is not yet the default model; copy it over
   `model\landmark_net.mat` if wanted.

## Version 2 (2026-11-11): click-level split, more brains, new figures

Requested by the user after the slice data came in. Everything of version 1
above is still on disk (`dataset`, `model`, `evaluation*`); version 2 lives
in `dataset_v2`, `model_v2`, `evaluation_v2`.

### What changed

- **Split by click, not by animal** (`lmBuildDataset(..., 'SplitBy', 'click')`,
  `'ClickFractions'` default [0.8 0.1 0.1], `'Seed'`). Every landmark gets
  `clicksplit` 1/2/3 (train/val/test), saved in each sample file. Every
  animal is a training sample; its validation and test clicks are not used
  as positives and are put on the ignore list (no loss around them), in the
  sample itself and where they are carried to other samples and the atlas.
  `lmTrainNetwork` has no validation volumes in this mode: the "val" loss it
  prints is on fixed slices of every fifth training volume.
- **Ten more light-sheet brains** (`'ExtraBrains'`, registration folders):
  DK038, DK041, YX063 from `D:\DATA_folder\Mice\<id>\Anatomy`, YX065-YX071
  from `K:\localization_imaging\*_1p25x\lightsuite`. Sectioned brains from
  `D:\AnasBrains` and `K:\localization_imaging` (`'SliceRoot'` takes a cell
  array): AM129, AM130, AM156, AM181, DK036, YX025, YX029. Do not pass
  `D:\DATA_folder\Mice` as a slice root (it yields a sample called
  "Anatomy").
- Total: 51 brains, 5 cords, 7 sectioned brains, both atlases; 55,784
  landmarks. The brain atlas pools 33,270 training landmarks, including the
  atlas clicks of the sectioned brains.
- **Figures** (`lmPlotSaliency`, `lmMagma`): magma, equal axes, six planes
  per view, laid out with `panel` without white space, in atlas orientation.
  `<name>_saliency.png`, `_points.png`, `_cloud.png`. A view much wider than
  high (the long axis of a cord) gets one plane per row. Figures are drawn
  scaled to fit the screen and exported at higher resolution, because MATLAB
  does not lay out a figure larger than the screen reliably; the colour-bar
  scale is written with `text` because `panel` overrides axis fonts.
- `lmEvaluate` in click mode calibrates on the validation clicks of 8 brains
  and reports recall on test clicks and on training clicks separately.

### Results (8,000 iterations, 83 min; threshold 0.2107, MinE 0.0121)

Clicks with a point within 120 um at the default threshold:

| | clouds | test clicks | training clicks |
|---|---|---|---|
| 51 brains | 90k-150k points (median 129k) | pooled 89.3% of 1,323; per brain median 93%, range 62-100% | median 91.5%, range 78-97% |
| 5 cords | 21k-32k | pooled 93.1% of 87 | median 89%, range 83-93% |
| brain atlas | 74k | 84.1% of 4,098 | 83.5% |
| cord atlas | 39k | 93.1% of 87 | 91.6% |

Sections (whole dataset, mostly training clicks): AUC 0.87-0.94, 65-94%
within 6 pixels.

Recall of test clicks at a fixed number of points (pooled over brains /
cords; network, strongest edges, random edge voxels):

| points | brains | cords |
|---|---|---|
| 5,000 | 37 / 4 / 6 % | 53 / 18 / 37 % |
| 20,000 | 63 / 14 / 23 % | 86 / 49 / 85 % |
| 60,000 | 80 / 41 / 54 % | 97 / 100 / 100 % |

Read these with care:

- The version 2 clouds are about twice as dense as version 1 (median 129k
  against about 70k points per brain) because the calibrated threshold is
  lower. Part of the higher recall comes from that, not from a better map.
  Use `'MaxPoints'` or a higher `'Threshold'` for a sparser cloud.
- Test clicks now come from animals whose other clicks were trained on, so
  version 1 and version 2 numbers are not directly comparable.
- Training-click recall is not 100%: the points are restricted to edge
  ridges and thinned to 4 voxels, and 5-9% of clicks have no edge nearby.
  YX032, YX044, YX014 are the weakest brains.
- For cords the network beats random edge points only for small clouds; a
  cord has so few edge voxels that a 20k cloud covers it anyway.

Timing of `lmDetectLandmarks`: about 65 s for a brain when the GPU is free
(26 s edges, 33 s network), under 1 s for a 2D image.

### Still open

- Exact GUI planes (deferred by the user).
- The slice agent's open questions (registration channel instead of RGB
  composite, AM181 click file, `YX029\lightsuite_old`).
