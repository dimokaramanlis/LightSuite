# Spinal Cord Volume Registration

This module registers cleared spinal cord volumes to the Fiederling et al. (2021) atlas. Cleared cords bend and twist in a sample-specific way that no atlas fit can absorb, so LightSuite first estimates centerline curvature and axial torsion and computationally **straightens and untwists** the volume into a canonical cylinder, then registers that.

> The registration backbone and control-point GUI are shared with the brain pipeline and explained in [How it works](how_it_works.md). This page focuses on the cord-specific straightening step.

## Before You Start

You will need:
* A stitched TIFF volume of the spinal cord (any volumetric modality).
* A working LightSuite installation: `setupLightSuite` downloads [Elastix](https://elastix.lumc.nl/) and the spinal cord atlas files (loaded via `loadSpinalCordAtlas()`) — see [Installation](installation.md).

---

## Workflow Overview

The analysis is driven by the main script: `ls_analyze_spinal_cord`.

| Step | Stage | Type |
| :---: | :--- | :--- |
| 1 | Load and prepare sample | Automated |
| 2 | Manual spinal cord straightening (Spinal Cord Aligner GUI) | **Manual** |
| 3 | Initial registration | Automated |
| 4 | Manual alignment refinement (Control Point GUI) | **Manual** |
| 5 | Deformable registration | Automated |
| 6 | Volume registration to atlas | Automated |

---

## 1. Load and Prepare Sample

**Functions:** `readSpinalCordSample(dpspinesample, sampleres)` → `prepareCordSampleForRegistration(cordvol, opts)`

These functions load your raw TIFF data at the specified resolution and prepare a downsampled registration volume, similar to the whole-brain pipeline. The registration options are saved to `regopts.mat`.

---

## 2. Manual Spinal Cord Straightening

**Function:** `spinal_cord_aligner(regopts)`

The cord must be straightened before it can match the atlas coordinate system. You annotate the central canal and the dorsoventral axis on sparsely sampled axial slices; LightSuite fits **penalized smoothing splines** through those annotations to get continuous trajectories of centre position, orientation angle and radius along the rostrocaudal axis, then applies a per-slice rigid transform (translate the canal to centre, rotate to a standard pose) that straightens and untwists the volume. The smoothing parameter λ (default 5000, adjustable in the GUI) controls how tortuous a trajectory is allowed to be — raise it for straighter cords, lower it for more contorted ones.

### The Interface

The GUI has three panels:

1. **Left (Image):** The transverse (cross-sectional) view of the current spinal cord slice.
2. **Middle (Position Plot):** Tracks the X/Y center position of your markers across all slices.
3. **Right (Angle Plot):** Tracks the rotation angle (θ) of the cord at each slice.

Use the side plots to verify that your markings form a smooth curve. A sudden spike in either plot usually means a misplaced point.

### Controls

| Key / Action | Function |
| :--- | :--- |
| **Left Click** | Mark **Anterior/Front** (green point) |
| **Right Click** | Mark **Posterior/Back** (red point) |
| **Middle Click** | Mark **Center Canal** (blue point) |
| **← / →** or **Scroll Wheel** | Navigate slices |
| **Spacebar** | Jump to the largest gap in your annotations |
| **p** | Toggle prediction visibility (cyan crosses/lines) |
| **c** | Clear all points on the current slice |
| **x** | Delete the single point nearest to the cursor |
| **l** | Set regularization parameters (spline stiffness) |
| **s** | Save alignment data |
| **Click on side plot** | Jump directly to that slice |

### Workflow

1. Mark a few slices near the start of the cord (anterior end).
2. Press **Spacebar** to jump to the largest unmarked gap and mark that slice.
3. Repeat until the cyan prediction lines track the cord smoothly throughout the volume.
4. Check the side plots — the position and angle curves should be smooth and continuous.
5. Press **s** to save.

**Tips:**
* You do not need to mark every slice. A sparse set of evenly distributed annotations is sufficient — the spline fills in the gaps.
* If you see a sharp spike in the position or angle plot, you have a misplaced point. Use **x** to delete it and remark that slice.
* Use **l** to adjust the regularization (`lambda_pos`, `lambda_ang`) if the spline is too stiff or too flexible. Larger values produce a smoother fit; smaller values follow your points more closely.

**Output:** `spinal_alignment_opt.mat` — contains the fitted spline parameters (`fit_x`, `fit_y`, `fit_theta`) and your raw user clicks.

---

## 3. Initial Registration

**Function:** `initializeCordRegistration(regopts)`

After straightening, LightSuite automatically computes an initial coarse alignment between the straightened cord volume and the spinal cord atlas using a point-cloud-based similarity transform. This gives the manual control point step a sensible starting point.

---

## 4. Manual Alignment Refinement (Control Point GUI)

**Function:** `matchControlPointsSpine(regopts)` — internally calls `matchControlPoints_unified(opts)`

This GUI lets you refine the alignment by clicking matching anatomical landmarks in the sample and atlas side by side.

### Interface

* **Left panel (80%):** Your histology/sample slice.
* **Right panel (80%):** The corresponding atlas slice. Hovering over it shows the name of the region under the mouse in its bottom-right corner.
* **Side panels (20%):** Maximum intensity projections (MIPs) of the sample and atlas along the long axis, with a line cursor showing the current slice position.

### Controls

| Key / Action | Function |
| :--- | :--- |
| **Click (Left panel)** | Place a control point on the sample |
| **Click (Right panel)** | Place the corresponding point on the atlas |
| **← / →** | Navigate to the previous / next slice |
| **Scroll Wheel** | Scroll atlas slice plane independently |
| **Backspace** | Delete the last point added |
| **c** | Clear all points on the current slice |
| **Spacebar** | Toggle the red atlas boundary overlay |
| **Enter** | Jump to a specific slice number |
| **s** | Save and exit |

This is the same control-point interface used for whole brains — see [How it works → control points](how_it_works.md#refining-registration-with-control-points-active-learning) for the general strategy (at least 16 pairs, the live MSE, and handling damaged tissue). For the cord specifically, spread points along the full rostrocaudal length and at different radial positions (dorsal, ventral, lateral); good landmarks are the central canal, dorsal-horn boundaries, and white-matter funiculi. The atlas plane can be scrolled independently with the wheel.

**Output:** `corresponding_points.mat` — 3D affine transform and all control point arrays.

---

## 5. Deformable Registration

**Function:** `multiobjCordRegistration(regopts, control_point_weight)`

Refines the alignment with the same multi-metric Elastix B-spline fit used for brains — mutual information plus a corresponding-points term from your landmarks — at a **960 µm** final control-point grid spacing, coarser than the brain grid to suit the cord. Both forward (atlas → sample) and reverse (sample → atlas) transforms are computed.

**Outputs:**
* `transform_params.mat` — complete registration parameters
* Elastix transform files (forward and reverse)
* Diagnostic registration images

---

## 6. Volume Registration to Atlas

**Function:** `generateRegisteredCordVolume(regopts, transform_params)`

Warps all channels into atlas space and computes regional statistics per anatomical area.

### Atlas Regions

The cord is organized into the same three levels as the Allen brain parcellation, so cord and brain results can be read side by side:

* **Substructure level:** the regions the annotation actually labels, e.g. lamina 4 of the dorsal horn — the finest grain available.
* **Structure level:** Laminas I–X, each combining its parts, and the dorsal (`df`), lateral (`lf`) and ventral (`vf`) funiculi.
* **Division level:** Gray Matter (GM) and White Matter (WM).

`cordAreaHierarchy()` builds this hierarchy from `Atlas_Regions.csv`. It is an assignment rather than a set of overlapping queries — every region belongs to exactly one structure and one division — so aggregating to a level can never count a region twice. Regions the atlas leaves outside gray and white matter (the central canal, and id `0` for everything outside the cord) are named but dropped when a level is aggregated.

The hierarchy says nothing about position along the cord. A spinal segment is a range of planes, not a label in the annotation, so region and segment are independent coordinates of the same measurement and statistics are always reported per region **and** per segment. Nothing here depends on how many segments the atlas defines (34 in the current one).

**Output files** (in `volume_registered/`):
* `chan0X_intensities.mat` — median signal intensity and volume per region and segment, plus `areahierarchy`, the three-level names of every region
* `chan0X_intensities.csv` — the same in long format, one row per region and segment
* Registered volume slices

The CSVs carry the same identifying columns as the brain ones — `name`, `acronym`, `structure`, `division`, `parcellation_index` — so a region can be found by name rather than by looking its id up in the atlas. Where the brain splits its measurements into a left and a right column, the cord has a whole rostrocaudal axis to carry, so the table is long instead of wide, with a `segment` column:

```
name,acronym,structure,division,parcellation_index,segment,Intensity,Volume_mm3
lamina 1,1Sp,Lamina I Combined,Gray matter,1,C1,412.5,0.0031
```

---

## Post-Registration Analysis

After registration, use `reorganizeSpinalCordAreas()` to aggregate the regional data to your desired anatomical level:

```matlab
% Aggregate cell counts and intensities to Gray Matter / White Matter level
resout = reorganizeSpinalCordAreas(counts, signals, volumes, parcelinfo, avinds, 'division');

% Aggregate to Lamina / Funiculus level
resout = reorganizeSpinalCordAreas(counts, signals, volumes, parcelinfo, avinds, 'structure');

% Only intensities to hand? Pass counts empty (and vice versa)
resout = reorganizeSpinalCordAreas([], signals, volumes, parcelinfo, avinds, 'structure');
```

Each quantity is aggregated the way it demands: **counts and volumes are summed** over the regions making up a target, while **signals are averaged weighted by volume**, so a large region is not outvoted by a sliver of a neighbour.

The `resout` struct contains `counts`, `volumes`, `signal`, `names`, `indices` and `level` fields for downstream plotting and statistics; `names` has one row per target with its name, acronym and division. See `demos/example_analysis_spinal_cord.m` for a complete worked example including heatmaps and intensity profile plots.

---

## Output File Summary

```
<lsfolder>/
├── regopts.mat                        # Registration options (updated at each stage)
├── spinal_alignment_opt.mat           # Straightening spline parameters
├── corresponding_points.mat           # Manual control points and initial affine
├── transform_params.mat               # Final registration parameters
├── elastix_forward/                   # Forward B-spline transforms
├── elastix_reverse/                   # Reverse B-spline transforms
└── volume_registered/
    ├── chan0X_intensities.mat         # Regional intensity and volume stats
    ├── chan0X_intensities.csv         # The same, named, one row per region+segment
    ├── chan0X_cellcounts.mat          # Cell counts per region and segment
    ├── chan0X_cellcounts.csv          # The same, named, one row per region+segment
    └── [registered volume slices]
```
