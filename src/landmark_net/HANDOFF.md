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

Five versions exist. Version 1 (split by animal) is superseded and its
dataset and evaluations were deleted on 2026-11-11 at the user's request;
its model files remain. Versions 2 to 5 use the click-level split and
the same test clicks, so they can be compared. **Version 2** is the plain
model, **version 3** adds slices cut on the planes the GUI showed (no
measurable change), **version 4** adds multi-channel training and five more
sectioned brains (slightly worse on light-sheet brains at equal point
counts, see Results). **Version 5** (2026-11-12) is the stain-robustness
fit the user specified: channel blends only, stain-like appearance
augmentation, 12,000 iterations, and without the five Ioanna (CGF) animals,
which the user did not score themselves. It is equal or better than every
earlier version on every test run so far (see Results). **Version 5
is the default model for now** (user's decision, 2026-11-12):
`D:\LightSuiteLandmarkNet\model\landmark_net_v5_20261112.mat`. Models 1, 3
and 4 and the evaluations of versions 2 to 4 were deleted; `model_v2` is
kept as the baseline for comparisons.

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
  `IoannaData\CGF027/028/033/034/035_Gria1` (left out since version 5 with
  `'Exclude', {'CGF'}`: not scored by the user).

Outputs, `D:\LightSuiteLandmarkNet`:
- `dataset_v4` (65 files): the only dataset on disk. 51 brains, 5 cords,
  7 sectioned brains, both atlases; 21,768 sample landmarks. Identical to
  the deleted `dataset_v3` except that the CGF animals are gone, also from
  the atlas density and the landmarks carried into other samples.
- `model\landmark_net_v5_20261112.mat`: the default model (version 5).
  `model_v2\landmark_net.mat`: the plain baseline. Variable `model`: `net`,
  `detect.Threshold`, `detect.MinE`, `detect.MinDist`, `trainopts`, `log`,
  `split`. New default models get the version and date in the file name.
- `evaluation_v5`: per
  sample `<name>_saliency.png`, `_points.png`, `_cloud.png`, `_points.csv`
  (`;` delimiter), `<animal>_section_NNN.png`, `summary_*.png`,
  `evaluation.mat` (3 GB), `evaluation_sections.mat`.
- `evaluation_channels.mat`: the other-channel test (struct `out`: sample,
  channel, model, rank of the first point within 6 voxels of every test
  click, section AUC).
- `plot_test2`: check figures (`am181_recover.png`, `check_CGF*.png`,
  `ds3_*.png`, `augment_preview.png`); can be deleted.

Atlases are found on the MATLAB path (`average_template_10.nii.gz`, cord
atlas via `Segments.csv`). `src/landmark_net` is not on the saved MATLAB
path: `addpath(genpath('<repo>\src'))`.

To rebuild everything (the call that made `dataset_v4`, 2.3 hours; version
5 was trained with `'Iterations', 12000`, 2.2 hours):

```matlab
extra = {'D:\DATA_folder\Mice\DK038\Anatomy', 'D:\DATA_folder\Mice\DK041\Anatomy', ...
    'D:\DATA_folder\Mice\YX063\Anatomy', ...
    'K:\localization_imaging\20260724_YX065_1p25x\lightsuite', ...   % ... YX066, YX067
    'K:\localization_imaging\20260925_YX068_1p25x\lightsuite'};      % ... YX069-YX071
index = lmBuildDataset('D:\LightSuiteZenodo\data', 'D:\LightSuiteLandmarkNet\dataset_v4', ...
    'WorkRoot', 'D:\DATA_folder\Mice', 'ExtraBrains', extra, ...
    'SliceRoot', {'D:\AnasBrains', 'K:\localization_imaging'}, 'SplitBy', 'click', ...
    'Exclude', {'CGF'}, 'Workers', 4);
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
9. **Channels** (`'ExtraChannelFraction'` 0.5). The network stays
   single-channel. Half of the slices of a multi-channel sample are a blend:
   registration channel at weight 0.3-0.9, the other channels share the
   rest. Version 4 also showed another channel alone (40% of those slices),
   which cost accuracy and was dropped in version 5 at the user's decision.
   `lmMakePatch` does the mixing (`xextra`, `chanweight`); verified exact
   against single-channel patches.
   **Appearance** (version 5, `'AppearanceFraction'` 0.5, `'InvertFraction'`
   0.3): on top of the spatial and intensity augmentation, half of all
   slices get stain-like changes: fine texture damped or boosted against
   the smooth shading, a random monotone tone curve, and for 30% of those
   inverted contrast inside the tissue (`augmentAppearance` in
   `lmTrainNetwork`).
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
and 87 (cords) in all versions. Versions 2-4: 8,000 iterations; version 5:
12,000.

| | v2 | v3 (+ GUI planes) | v4 (+ channels, + 5 CGF animals) | v5 (blends, appearance, no CGF) |
|---|---|---|---|---|
| threshold | 0.211 | 0.259 | 0.244 | 0.202 |
| points per brain (median) | 129k | 109k | 146k | 130k |
| brains, test clicks pooled | 89.3% | 88.4% | 89.4% | 90.2% |
| brains, training clicks (median) | 91.5% | 89.7% | 90.2% | 92.0% |
| cords, test clicks pooled | 93.1% | 88.5% | 93.1% | 95.4% |
| brain atlas, test clicks | 84.1% | 80.5% | 84.3% (5,472 clicks) | 85.3% |
| cord atlas, test clicks | 93.1% | 90.8% | 87.4% | 94.3% |
| validation loss at the end | 0.1135 | 0.1144 | 0.1249 (other dataset) | 0.1114 |

The rows above mix map quality with cloud density (the calibrated threshold
differs). At a fixed number of points, pooled over brains (5k / 20k / 60k):

| | v2 | v3 | v4 | v5 |
|---|---|---|---|---|
| brains | 37 / 63 / 80 % | 36 / 62 / 81 % | 34 / 56 / 77 % | 38 / 63 / 81 % |
| cords | 53 / 86 / 97 % | 44 / 87 / 99 % | 49 / 86 / 100 % | 48 / 89 / 99 % |
| brain atlas | 35 / 60 / 80 % | 35 / 59 / 81 % | 32 / 56 / 79 % | 36 / 61 / 82 % |

For reference (v2): the strongest edges give 4 / 14 / 41 % and random edge
voxels 6 / 23 / 54 % on brains.

Sections, each section alone as a 2D image, all clicks (mostly training):

| animal | v3 AUC | v4 AUC | v5 AUC | v5 recall (edge / random at same count) |
|---|---|---|---|---|
| AM129 | 0.928 | 0.915 | 0.930 | 80% (76 / 40) |
| AM130 | 0.882 | 0.853 | 0.884 | 73% (64 / 48) |
| AM156 | 0.943 | 0.926 | 0.942 | 86% (83 / 40) |
| AM181 | 0.871 (rebuilt images) | 0.859 (original images) | 0.884 (original images) | 68% (59 / 41) |
| DK036 | 0.919 | 0.908 | 0.925 | 90% (75 / 61) |
| YX025 | 0.911 | 0.892 | 0.907 | 95% (81 / 66) |
| YX029 | 0.879 | 0.860 | 0.882 | 67% (52 / 40) |
| CGF027-035 | - | 0.83-0.88 | not in the dataset | |

Other-channel test (`evaluation_channels.mat`, 2026-11-12): held-out test
clicks only, scored on the registration channel and on the channels the
clicks were not placed on. Brains: YX065-YX071 (151 test clicks), 5k / 20k /
60k points. Sections: all seven animals (726 test clicks; 1,140 click x
other-channel pairs), 200 / 500 points per section and click-weighted AUC.

| | v2 | v4 | v5 |
|---|---|---|---|
| brains, registration channel | 50 / 74 / 86 % | 46 / 68 / 87 % | 52 / 76 / 87 % |
| brains, second channel | 50 / 72 / 86 % | 46 / 68 / 85 % | 53 / 73 / 87 % |
| sections, DAPI | 46 / 66 %, AUC 0.877 | 47 / 61 %, 0.859 | 48 / 67 %, 0.883 |
| sections, Cy3 / EGFP | 46 / 66 %, AUC 0.859 | 47 / 63 %, 0.852 | 48 / 67 %, 0.865 |

How to read this:
- **Version 5 is the best or tied on every row**, but its margin over
  version 2 is small (0-3 points, AUC +0.006) and within what 151 or 726
  clicks can resolve. It removed the loss of version 4. Blends, appearance
  augmentation, longer training and the removal of the CGF animals were
  changed together; their separate contributions are not known.
- **The other-channel test is a weak test of stain robustness.** Version 2,
  which never saw a second channel, is nearly as good on the other channels
  as on the registration channel: the available other channels (second
  light-sheet channel, Cy3 / EGFP of DAPI-registered sections) show much
  the same anatomy. No data with a truly different stain (e.g. Nissl, a
  sparse label) and landmarks exists here; robustness to such stains is
  untested.
- **GUI planes changed nothing measurable** (v2 against v3 at fixed
  budgets). Expected: the planes are only 0.2-7 degrees from atlas planes,
  which the random tilt already covered.
- **Version 4 is 1-7 points lower on light-sheet brains at fixed budgets and
  0.01-0.03 lower in section AUC** on the animals both versions have. The
  likely cause is that a fifth of the section slices and of the YX065-071
  slices showed a non-registration channel alone, on which the clicks
  were not placed; version 5 without that recovers the loss, but it changed
  other things too.
- Training-click recall is not 100%: points are restricted to edge ridges
  and thinned to 4 voxels, and 5-9% of clicks have no edge nearby.
- For cords the network beats random edge points only for small clouds.
- Version 1 numbers (split by animal) are not comparable; they were 80-92%
  on held-out brains with 65k-79k points.

Timing: `lmDetectLandmarks` about 65 s per brain with a free GPU, under 1 s
for a 2D image. Training 0.67-0.8 s per iteration. Evaluation about 2 hours.

## Added 2026-11-12/13

### Several channels in `lmDetectLandmarks`

`lmDetectLandmarks({chan1, chan2, ...}, model)`: every channel predicted on
its own, heatmaps fused per voxel (`'ChannelFusion'` `'max'` default, or
`'mean'`), edges taken per voxel from the channel where they are strongest,
`pts.chan` says which. Checked exact (one channel in a cell = as before,
fused map = maximum). On held-out clicks it finds no more than the
registration channel alone (sections 47/67 against 48/65 % at 200/500 points;
brains YX065-071 54/74/85 against 53/74/87 % at 5k/20k/60k), but the clicks
were placed on the registration channel, so this cannot show what another
stain adds. Max fusion gives 15-50% more points at the default threshold.

### Cutting angle and position of section series (`lmSliceCutting`)

The user wants this to **replace the automated cutting angle of the slice
module** (`alignSliceVolume` / `getSliceCuttingTransform`); it is not wired
in yet. Read the help of `lmSliceCutting` for the method and the accuracy.
`lmCoronalAtlasCloud` makes the atlas side (2D detection on every second
coronal plane, 33 s, cache it).

What was learned, in the order it was learned:
- `pcregisterBCPD` always passes `-Db,5000,0.05`; on a few hundred points
  that downsampling step takes 25 s. `lmSliceCutting` calls `bcpd.exe`
  itself (`-Ta` or `-Tsr`, `-c1e-3 -n80 -N5`, no `-D`) in parallel command
  files: 25-40 ms per fit. The wrapper was left alone (not landmark-net
  code); `iterative_straightening` is affected by the same flag.
- The scoring is unbiased: with the true in-plane transforms the scan finds
  the true tilt exactly. All bias comes from the per-section fits imitating
  a tilt. What reduced it: a similarity instead of an affine during the
  search; one stretch shared by the series (real sections: DV/ML 1.10-1.22,
  the same within an animal); carrying the fits from angle to neighbouring
  angle instead of starting each from the untilted solution. What did not
  help: repeating fit and scan until the angle settles (it settles short);
  a shared stretch refitted at every angle (slower, not better).
- Against the user's angles the dorsoventral tilt is off by 2.1, 1.1, 2.4,
  2.6, 4.9, 9.2, 5.8 degrees (AM129, AM130, AM156, AM181, DK036, YX025,
  YX029); the old automated alignment by 19.2, 3.1, 14.6, 11.9, 17.6, 6.1,
  1.8. The user's own vectors scatter by 1-4 degrees between slices of a
  brain. With the user's in-plane transforms the scan gives -11.0 for YX025
  and -13.5 for YX029, so the evidence for the large tilts is in the data
  but the blind fits do not reach it; YX025 has only 10 sections over 0.9 mm.
- All seven brains are ordered anterior to posterior (`direction` +1).
- `res.slicevector` is the angle in the convention of
  `cutting_angle_data.saved_slice_vectors` (checked on seven files: the
  stored vectors reproduce the landmark planes to 0.01 degrees).
- Synthetic sections cut from light-sheet brains are a poor yardstick (the
  truth comes from an affine through the landmarks with 150-220 um residual,
  and light-sheet slices give 170-360 points against 500-700). Use sections
  cut from the template (exact truth) and the real brains.

Test scripts (not in the repository) are in `D:\LightSuiteLandmarkNet\scratch`:
`synth_sections.m`, `score_cut.m`, `test_cut_atlas.m`, `test_cut_real.m`,
`diag_bias.m`, `base_auto.m`, `chk_vec.m`; `atlas_cloud.mat` and
`clouds_<animal>.mat` are caches.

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

1. The default model is provisional ("for now").
2. **Stain robustness is not demonstrated**: a sample with a really
   different stain and a few landmarks (or just a visual check of the
   saliency map on one) is needed.
3. AM129: one section whose second channel correlates only 0.29 with the
   inspection volume; not looked into.
4. The dataset build log shows a pool of 10 workers although 4 were
   requested.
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
