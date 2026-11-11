# Landmark network: handoff

Rewritten 2026-11-11 for whoever continues this work. Branch `landmark-net`
of LightSuite (not pushed); everything is in `src/landmark_net/` plus
`demos/ls_landmark_net.m`.

## What this is

A network that takes a 20 µm volume (brain, straightened spinal cord, atlas
template) or a single 2D section and returns a saliency map, and from it a
point cloud for downstream use such as point-cloud registration. The points
are the user's registration landmarks generalised: the network is trained on
the landmark pairs users placed in the control point GUIs, and the cloud must
contain the places users clicked. Every point sits on an intensity edge of
the data.

## State in one paragraph

Four versions exist. Version 1 (split by animal) is superseded and its
dataset and evaluations were deleted on 2026-11-11 at the user's request;
its model files remain. Versions 2, 3 and 4 use the click-level split and
the same test clicks, so they can be compared. **Version 2** is the plain
model, **version 3** adds slices cut on the planes the GUI showed (no
measurable change), **version 4** adds multi-channel training and five more
sectioned brains (slightly worse on light-sheet brains at equal point
counts, see Results). Which one becomes the default is the user's call; no
file has been declared "the" model.

## Pipeline

| step | function | what it does |
|---|---|---|
| samples | `lmListSamples` | registered brains, cords, extra brains by folder, sectioned brains under slice roots |
| clicks | `lmBrainClicks`, `lmCordClicks`, `lmCordVolume`, `lmSliceClicks` | user landmarks in voxels of the stored volume / pixels of the 20 µm sections, and the paired atlas landmarks |
| click planes | `lmClickPlanes`, `lmAddClickPlanes` | the GUI slice each landmark was clicked on (`planedim`, `planeQ`) |
| section images | `lmSliceImages`, `lmSliceRecoverImages`, `lmSliceAtlasToSection` | the 20 µm sections the landmarks were placed on, all channels; atlas points onto sections |
| orientation | `lmSampleOrientation`, `lmOrient` | orientation vector and rotation `R0` (atlas offset to volume offset) |
| dataset | `lmBuildDataset` | one `.mat` per sample and `index.mat` |
| edges | `lmNormalizeVolume`, `lmNetInput`, `lmEdgeMap`, `lmSnapToEdge` | intensity scale, thin contrast edges, snapping |
| training | `lmBuildNetwork`, `lmMakePatch`, `lmTrainNetwork` | 2D ResNet-18 U-Net trained on slices |
| inference | `lmPredictHeatmap` | an image directly; a volume slice by slice along its three dimensions, averaged |
| points | `lmExtractPoints`, `lmDetectLandmarks` | edge voxels with high score, thinned to 4 voxels apart, sub-voxel refined |
| evaluation | `lmEvaluate`, `lmEvaluateSample`, `lmEvaluateSections`, `lmPlotSaliency`, `lmMagma` | recall-based threshold, clouds, figures |

Dataset file contents: `xq` (quantised volume or section stack), `pts`,
`snap`, `issnapped`, `ignore` (other users' landmarks carried in through the
atlas), `clicksplit` (1 train, 2 validation, 3 test), `permvec`, `R0`,
`planedim`/`planeQ` (brains, cords), `xqextra`/`channames` (further
channels), and for sections `secA`, `atlaspts`, `imgsource`.

## Where things are

Read-only inputs (never write there):
- `D:\LightSuiteZenodo\data`: 41 brains (two `brains_*` folders), 5 cords.
- `D:\DATA_folder\Mice\<id>\Anatomy`: elastix point files for 9 brains
  (`WorkRoot`), and the extra brains DK038, DK041, YX063.
- `K:\localization_imaging`: extra brains YX065-YX071
  (`*_1p25x\lightsuite`, two channels each), sectioned brains AM129, AM156,
  DK036, YX025.
- `D:\AnasBrains`: sectioned brains AM130, AM181, YX029, and
  `IoannaData\CGF027/028/033/034/035_Gria1`.

Outputs, `D:\LightSuiteLandmarkNet`:
- `dataset_v3` (22 GB, 70 files): the only dataset on disk. 51 brains, 5
  cords, 12 sectioned brains, both atlases; 29,059 sample landmarks.
- `model\landmark_net.mat` (v1, 10,000 it.), `model_slices` (v1 fine-tuned
  on three sectioned brains), `model_v2`, `model_v3`, `model_v4`: one
  `landmark_net.mat` each (variable `model`: `net`, `detect.Threshold`,
  `detect.MinE`, `detect.MinDist`, `trainopts`, `log`, `split`).
- `evaluation_v2`, `evaluation_v3`, `evaluation_v4`: per sample
  `<name>_saliency.png`, `_points.png`, `_cloud.png`, `_points.csv` (`;`
  delimiter), `<animal>_section_NNN.png`, `summary_*.png`, `evaluation.mat`
  (3 GB), `evaluation_sections.mat`.
- `plot_test2`: check figures from 2026-11-11 (`am181_recover.png`,
  `check_CGF*.png`, `ds3_*.png`); can be deleted.

Atlases are found on the MATLAB path (`average_template_10.nii.gz`, cord
atlas via `Segments.csv`). `src/landmark_net` is not on the saved MATLAB
path: `addpath(genpath('<repo>\src'))`.

To rebuild everything (the call that made `dataset_v3`; 3.8 hours, of which
the section re-alignment is a large part):

```matlab
extra = {'D:\DATA_folder\Mice\DK038\Anatomy', 'D:\DATA_folder\Mice\DK041\Anatomy', ...
    'D:\DATA_folder\Mice\YX063\Anatomy', ...
    'K:\localization_imaging\20260724_YX065_1p25x\lightsuite', ...   % ... YX066, YX067
    'K:\localization_imaging\20260925_YX068_1p25x\lightsuite'};      % ... YX069-YX071
index = lmBuildDataset('D:\LightSuiteZenodo\data', 'D:\LightSuiteLandmarkNet\dataset_v3', ...
    'WorkRoot', 'D:\DATA_folder\Mice', 'ExtraBrains', extra, ...
    'SliceRoot', {'D:\AnasBrains', 'K:\localization_imaging'}, 'SplitBy', 'click', 'Workers', 4);
lmTrainNetwork(datasetdir, modeldir, 'Iterations', 8000);
L = load(fullfile(datasetdir, 'index.mat'));
lmEvaluate(datasetdir, modelfile, evaldir, ...
    'Samples', L.index.name(~strcmp(L.index.kind, 'section')), 'Splits', {'train'});
```

The full argument list is saved as `buildopts` in `index.mat`. Do not pass
`D:\DATA_folder\Mice` as a slice root (it yields a sample called "Anatomy").

## Design decisions and why

Each was reached by measurement; the alternatives were tried and failed.

1. **Target is the click density across users, not a sample's own clicks.**
   A brain has about 270 clicks; another user clicks the same structures at
   other points. Trained on own clicks only, every variant stayed at AUC
   0.68 (edge strength alone gives 0.61-0.71); the density target gives
   0.92-0.96. The target is the sum of Gaussians (height `WeakAmplitude`
   0.1, sigma 4.5 voxels) over other users' landmarks, capped at 1, plus a
   peak of 1 (sigma 2.5) at the sample's own snapped clicks. On the atlases
   the density is the whole target. The amplitude is scaled by 31 / number
   of brain users (cords: 2 x 31 / number of cords) so the target level does
   not depend on how many animals there are.
2. **Atlas orientation.** Slices are cut in atlas orientation using `R0`,
   mirrored left-right (brains), rotated up to 25 degrees about a random
   axis, zoomed. Random axis permutations made learning far too slow.
3. **2D network on slices**, ImageNet-pretrained ResNet-18 encoder (support
   package installed). 3D U-Nets at 20 and 40 µm were too slow to converge.
   ResNet-50 was considered and not tried: the labels are the limit, the
   strides are the same, it would be 2-3 times slower, and its support
   package is not installed.
4. **Volumes: three slicing directions, averaged** (marginally better than
   max and geometric mean).
5. **Sharpness comes from the edge map, not the network.** Points are only
   placed on non-maximum-suppressed contrast edges and refined across the
   edge.
6. **Threshold by click recall.** Default threshold = the score at which 90%
   of validation clicks have a point within 6 voxels (120 µm). 4 voxels
   cannot be met because points are kept 4 voxels apart.
7. **Split by click** (`'SplitBy', 'click'`, fractions 0.8/0.1/0.1). Every
   animal trains; its validation and test clicks are not positives and get
   no loss around them, in the sample itself and wherever they are carried
   (other samples, atlas). The "val" loss the trainer prints is then on
   fixed slices of every fifth training sample.
8. **GUI planes** (version 3 on, `'GuiPlaneFraction'` 0.5). Half of the
   slices through a landmark are cut on the plane the user saw when placing
   it, augmented in that plane only. See "Click planes".
9. **Channels** (version 4, `'ExtraChannelFraction'` 0.5). The network stays
   single-channel. Half of the slices of a multi-channel sample show another
   channel alone (40% of those) or a blend with the registration channel
   (60%, weight 0.2-0.8). `lmMakePatch` does the mixing (`xextra`,
   `chanweight`); verified exact against single-channel patches.
10. **Sections** are stacks of unrelated planes: a slice is one page, rotated
    to atlas coronal with `secA`, augmented in plane; other users'
    landmarks go on the nearest section with their distance from its plane.

## Click geometry (do not redo)

- Brain atlas clicks are stored directly, in the 20 µm template
  (`imresize3(average_template_10, 0.5)`).
- Brain sample clicks are stored in the GUI's pre-aligned frame, rebuilt
  exactly by `lmBrainClicks`: from `ori_trans` in the landmark file; or as
  `fit(atlas clicks -> GUI clicks) o affine` (the right one of two
  historical fitting rules is recognised because only it returns a
  similarity); or, for YX014, YX015, YX016, YX019, YX021, YX026, YX027,
  YX028, YX050, from the elastix point file in `D:\DATA_folder`. Checked for
  36 brains: agreement 1e-8 voxels (YX003: 0.44). `regopts.mat` there is not
  a reliable source (overwritten by later runs).
- Cord clicks are on the straightened volume (`lmCordVolume`); consistency
  check passes at 1e-13.
- The registration places a click's atlas partner 3-6 voxels (median) from
  the click, which is why other users' landmarks are a density.

### Click planes

Each cell of a landmark file is one GUI slice; all its sample clicks share
one integer coordinate of the GUI volume. For brains the GUI volume is the
sample after the similarity pre-alignment, so the slices are oblique planes
of the stored volume. `lmClickPlanes` recovers them (least-squares affine
fit, polar part `Q`); the clicks are planar to 3e-9 voxels. The GUI frame is
0.2-7 degrees from `R0` for brains; cords were all clicked on transverse
slices. Atlas clicks carry their cardinal slice as an integer coordinate
(about two thirds of them). `lmBuildDataset` calls `lmAddClickPlanes`.

### Sectioned brains

- The GUI shows page k of `volume_for_inspection.tiff` (RGB of the first
  three channels, 8 bit), rows and columns unchanged, 20 µm. A click is
  stored `[k row col]`; the dataset has `[x y k]`.
- Atlas clicks `[p - nlow, row, col]` are pixels of plane p of the atlas
  after `tformrigid_allen_to_samp_20um` on `space3d_sample_20um`; nlow = 0
  in all samples.
- `lmSliceClicks` refits the per-section affine from the clicks and
  requires it to equal the stored one (1e-13 on every section of all 12
  animals): the click file is the one the registration used.
- Atlas -> section (`lmSliceAtlasToSection`): rigid, nearest section plane,
  the section's affine, then the inverse of the forward B-spline. Affine
  only when the folder has no `elastix_forward` (the Ioanna animals: own
  clicks then land 6-9 px off instead of under 3; acceptable for a density).
- **Images.** `lmListSamples` picks the source:
  - `register`: `sample_register_20um.tif` (registration channel) plus the
    other channels from `volume_aligned`, resized. These are the sections
    the user clicked on. AM129, AM130, AM156, DK036, YX025, YX029. Checked
    against `volume_for_inspection.tiff` on five sections each: correlation
    0.93-1.00 (channel 1), 0.86-1.00 (channel 2; one AM129 section 0.29,
    not looked into).
  - `centered`: the aligned sections no longer exist; the original sections
    of `volume_centered` are reordered/flipped as in the decisions file and
    moved rigidly onto the click grid by registering each to a pullback of
    `volume_registered` (`lmSliceRecoverImages`). Real images, all
    channels, no warping. AM181 and the five Ioanna animals. On AM130,
    where the truth exists: within 1.6 px / 0.26 degrees. Fit correlation
    per animal: median 0.80-0.87; AM181 has dim anterior sections with
    bright debris where it drops to 0.3-0.4, but the images and clicks
    agree by eye (`plot_test2\am181_recover.png`).
  - `registered`: rebuilt from `volume_registered` through the B-spline.
    Blurred, with interpolation rings; the user noticed AM181 section 12
    looked warped. No longer used when `volume_centered` exists.
- **AM181** was reprocessed after its registration: the registration has
  65 sections, the current decisions file leaves 64. `lmSliceRecoverImages`
  puts each removed page back in turn and keeps the best fit: page 12,
  unmirrored (mean correlation 0.76 against 0.64-0.72 for the others). Its
  clicks are in `D:\AnasBrains\AM181\atlas2histology_tform.mat` (parent
  folder; the one in `lightsuite` is a later, nearly empty file).
- `D:\AnasBrains\YX029\lightsuite_old` is ignored (fails the affine check;
  the user confirmed).

## Results

Clicks with a point within 120 µm. Test clicks are the same 1,323 (brains)
and 87 (cords) in all three versions. All 8,000 iterations.

| | v2 | v3 (+ GUI planes) | v4 (+ channels, + 5 sectioned brains) |
|---|---|---|---|
| threshold | 0.211 | 0.259 | 0.244 |
| points per brain (median) | 129k | 109k | 146k |
| brains, test clicks pooled | 89.3% | 88.4% | 89.4% |
| brains, training clicks (median) | 91.5% | 89.7% | 90.2% |
| cords, test clicks pooled | 93.1% | 88.5% | 93.1% |
| brain atlas, test clicks | 84.1% | 80.5% | 84.3% (5,472 clicks) |
| cord atlas, test clicks | 93.1% | 90.8% | 87.4% |

The rows above mix map quality with cloud density (the calibrated threshold
differs). At a fixed number of points, pooled over brains (5k / 20k / 60k):

| | v2 | v3 | v4 |
|---|---|---|---|
| brains | 37 / 63 / 80 % | 36 / 62 / 81 % | 34 / 56 / 77 % |
| cords | 53 / 86 / 97 % | 44 / 87 / 99 % | 49 / 86 / 100 % |
| brain atlas | 35 / 60 / 80 % | 35 / 59 / 81 % | 32 / 56 / 79 % |

For reference (v2): the strongest edges give 4 / 14 / 41 % and random edge
voxels 6 / 23 / 54 % on brains.

Sections, each section alone as a 2D image, all clicks (mostly training):

| animal | v3 AUC | v4 AUC | v4 recall (edge / random at same count) |
|---|---|---|---|
| AM129 | 0.928 | 0.915 | 78% (81 / 49) |
| AM130 | 0.882 | 0.853 | 66% (64 / 49) |
| AM156 | 0.943 | 0.926 | 90% (88 / 45) |
| AM181 | 0.871 (rebuilt images) | 0.859 (original images) | 63% (59 / 41) |
| DK036 | 0.919 | 0.908 | 87% (79 / 64) |
| YX025 | 0.911 | 0.892 | 92% (81 / 66) |
| YX029 | 0.879 | 0.860 | 61% (54 / 41) |
| CGF027-035 | - | 0.83-0.88 | 74-82% (56-67 / 53-62) |

How to read this:
- **GUI planes changed nothing measurable** (v2 against v3 at fixed
  budgets). Expected: the planes are only 0.2-7 degrees from atlas planes,
  which the random tilt already covered.
- **Version 4 is 1-7 points lower on light-sheet brains at fixed budgets and
  0.01-0.03 lower in section AUC** on the animals both versions have. The
  likely cause is that a fifth of the section slices and of the YX065-071
  slices now show a non-registration channel alone, on which the clicks
  were not placed; it was not tested separately. What version 4 buys is
  five more animals and exposure to other stains, which these tests (all on
  the registration channel) do not measure.
- Training-click recall is not 100%: points are restricted to edge ridges
  and thinned to 4 voxels, and 5-9% of clicks have no edge nearby.
- For cords the network beats random edge points only for small clouds.
- Version 1 numbers (split by animal) are not comparable; they were 80-92%
  on held-out brains with 65k-79k points.

Timing: `lmDetectLandmarks` about 65 s per brain with a free GPU, under 1 s
for a 2D image. Training 0.67-0.8 s per iteration. Evaluation about 2 hours.

## Known weaknesses

- **Single sections** are much harder than volumes (AUC 0.83-0.93 against
  0.92-0.96): one view, no averaging over three planes.
- **Cords.** Five animals.
- **Clicks without an edge** (5-9% per brain) are left out of training.
- **Tilt.** Training covers about 25 degrees from atlas orientation; DK025
  and YX015 are tilted 43-49 degrees after the standard permutation, YX026
  is mounted upside down. Such samples need a correct orientation vector.
- The 2D path expects an image laid out like a slice of an atlas-oriented
  volume; it is not told which plane it is.
- YX031, YX032, YX044, YX014 are the weakest brains.

## Open items

1. **Choose the default model** (v2, v3 or v4) and, if wanted, copy it to
   `model\landmark_net.mat`.
2. **Channel augmentation**: test `'ExtraChannelFraction'` lower, or blends
   only (no other channel alone), to see whether the small loss of version
   4 goes away. Needs an evaluation on non-registration channels to show
   the benefit; none exists yet.
3. AM129: one section whose second channel correlates only 0.29 with the
   inspection volume; not looked into.
4. The dataset build took 3.8 hours for 70 samples (the previous one, with
   7 sectioned brains and one channel, about 1 hour). Where the time went
   was not measured; the log shows a pool of 10 workers although 4 were
   requested.
5. `evaluation_v2` and `evaluation_v3` (4 GB each) can be deleted once a
   default model is chosen.

## Practical traps

- One GPU job at a time (RTX A4000 16 GB, 64 GB RAM). Training and
  evaluation each hold about 16 GB of RAM; with another large MATLAB session
  open the machine runs out (an evaluation was killed for that on
  2026-11-11).
- Do not edit `lmTrainNetwork.m`, `lmMakePatch.m`, `lmNetInput.m` or
  `lmBuildNetwork.m` while a training is running.
- MATLAB figures larger than the screen are laid out unreliably: draw
  scaled, export at higher resolution. `panel` overrides axis fonts; the
  colour-bar scale is written with `text`.
- `git` is in Git Bash, not PowerShell. MATLAB:
  `"/c/Program Files/MATLAB/R2024a/bin/matlab" -batch "script"`. Write
  scripts to a file; shell here-documents with MATLAB quotes fail.
- Exports use `;` as the CSV delimiter.
- The working tree has unrelated uncommitted changes by the user outside
  `src/landmark_net`; commit only landmark-net files. Do not push.
