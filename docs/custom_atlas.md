# Using your own atlas

LightSuite registers brains to the Allen mouse brain atlas (CCF 2020, 10 µm) unless you tell it otherwise. You can add any other brain atlas, for example another species, another age, or another parcellation, and use it in the whole-brain, slice and tracing workflows. Adding an atlas takes one function call and no changes to the code.

## What an atlas consists of

| Part | What it is |
| :--- | :--- |
| **Template** | A 3D reference image of the brain. Your samples are registered to it, so its contrast should resemble your registration channel (autofluorescence, a nuclear stain, ...). |
| **Annotation** | A 3D volume of the same size as the template. Each voxel holds the number of the region it belongs to, and `0` outside the brain. |
| **Region table** | One row per region: the number used in the annotation and the name of the region. |
| **Resolution** | The voxel size in micrometres. The atlas must be isotropic (the same voxel size in all three directions). |

### Orientation

LightSuite expects the volumes arranged like the Allen atlas:

* dimension 1 runs from **anterior to posterior**,
* dimension 2 runs from **dorsal to ventral**,
* dimension 3 runs from **one side to the other**, with the midline in the middle. Results are split into two hemispheres there, so dimension 3 must have an even number of voxels.

If your files are arranged differently, `addLightSuiteAtlas` can reorder and flip them (options `'permute'` and `'flip'`, see below).

### The region table

A table (or a `.csv` file) with these columns:

| Column | Required | Meaning |
| :--- | :--- | :--- |
| `index` (or `id`) | yes | The value of the region in the annotation volume |
| `name` | yes | Region name |
| `acronym` | no | Short name, used in the tracing figures. Default: the name |
| `structure` | no | Name of the region one level up in the hierarchy. Default: the name |
| `division` | no | Name of the major division the region belongs to. Default: the name |
| `red`, `green`, `blue` | no | Colour of the region, 0–255. Default: generated |

`structure` and `division` are written next to every region in the result tables, so that you can sum regions into larger groups afterwards.

## Adding the atlas

```matlab
addLightSuiteAtlas('rat_myatlas_40um', ...        % a name you choose
    'D:\atlases\rat\template.nii.gz', ...         % template: file or 3D array
    'D:\atlases\rat\annotation.nii.gz', ...       % annotation: file or 3D array
    'D:\atlases\rat\regions.csv', ...             % region table: file or table
    40);                                          % voxel size in µm
```

The template and the annotation can be NIfTI files (`.nii`, `.nii.gz`), TIFF stacks, or arrays you have already loaded in MATLAB. The name can contain letters, digits and underscores.

The function checks the atlas, copies it into the `.lightsuite` folder (`atlases/<name>/`, see [Installation](installation.md)) and opens a figure with one plane along each dimension and the region borders drawn on top. **Look at this figure before you continue.** It should show

1. a coronal section, dorsal side up, with the midline running vertically through the middle,
2. a horizontal section, anterior side up,
3. a sagittal section at the midline, anterior to the left and dorsal side up.

If it does not, add the atlas again with the dimensions reordered or flipped:

```matlab
addLightSuiteAtlas('rat_myatlas_40um', template, annotation, regions, 40, ...
    'permute', [3 2 1], ...      % order of your dimensions that gives [AP DV ML]
    'flip', 2, ...               % dimensions to reverse after reordering
    'overwrite', true);          % replace the atlas added before
```

Further options: `'title'` (a description shown in listings) and `'show', false` (no figure).

To see which atlases are available, run:

```matlab
listLightSuiteAtlases
```

### What the function does to your data

* Region numbers above 65535 (for example raw Allen structure ids) are replaced by small consecutive numbers, because LightSuite uses the number as an array position when counting. The original number is kept in the column `original_id` of the stored region table.
* Regions that occur in the annotation but not in your table are kept and named `region <number>`, with a warning.
* A row for the outside of the brain (number `0`) is added if your table has none.

The stored atlas consists of `template.nii.gz`, `annotation.nii.gz`, `regions.csv` and `atlas.json` in `<.lightsuite>/atlases/<name>/`. To remove an atlas, delete that folder.

## Using the atlas

### Whole-brain volumes

Set the atlas in the options at the top of the demo script, with the other options and before preprocessing:

```matlab
opts.atlasid = 'rat_myatlas_40um';
```

The options are saved during preprocessing and read back from disk by the later steps, so a line added afterwards has no effect. For a sample that is already preprocessed, name the atlas when you initialize the registration instead:

```matlab
opts = initializeRegistration(opts.savepath, 'atlasid', 'rat_myatlas_40um');
```

`initializeRegistration` prints the atlas it registers to; check that line. That is the only change to the [whole-brain workflow](usage_lightsheet_brain.md). The name is saved with the registration (`regopts.mat`, `transform_params.mat`), so the control-point GUI, the registration, the registered volumes, the cell counts and the tracing tools all use this atlas for that sample. `opts.atlasres` is taken from the atlas; you do not have to set it.

Coordinates in atlas space (`chan_X_cell_locations_atlas.mat`, the registered volumes) are in voxels of **your** atlas. Region volumes in the tables are in mm³, computed with its voxel size.

### Slice module

Add two lines to `local_settings.txt` of the sample (see the [slice workflow](usage_slice.md)):

```
atlasid = 'rat_myatlas_40um'
atlasaplims = [50 400]
```

Re-run the workflow from the alignment step (`alignSliceVolume`) after changing them. `atlasaplims` is the range of atlas planes along the anteroposterior axis that your sections can come from, in voxels of your atlas. The default, `[180 1079]`, is meant for the 10 µm Allen atlas; LightSuite stops with a message if the range does not fit your atlas. `px_atlas` is replaced by the voxel size of the atlas.

### Functional ultrasound

The fUS workflow takes the atlas as volumes. Load your atlas with

```matlab
[template, annotation, regions, atlas_res] = loadAtlasInfo('rat_myatlas_40um');
```

and continue as in the [fUS workflow](usage_fusi.md). The vascular atlas of that workflow, `loadAtlasInfo('allen2020fusi_50um')`, is read from `<.lightsuite>/atlases/allen2020fusi_50um/`: copy `vessel_atlas_template.nii.gz` and `vessel_atlas_annotation.nii.gz` there.

### In your own code

```matlab
atlas = loadBrainAtlas('rat_myatlas_40um');   % or loadBrainAtlas(transform_params)
atlas.tv        % template
atlas.av        % annotation
atlas.regions   % region table
atlas.res       % voxel size in µm
```

## What works with the Allen atlas only

* **Cortical flatmaps** (`cellsToFlatmap`, `volumeToFlatmap`, `fusiVolumeToFlatmap`) use the Allen streamline files.
* **Reference cell densities** (`standardAreaDensities`) are those of Erö et al. 2018 for the Allen regions.
* **The brain outline** in the 3D figures (`visualizeCellDetections`, the tracing figures) is a mesh of the Allen atlas. With another atlas the points are drawn without it.
* The **spinal cord workflow** uses its own atlas (Fiederling et al. 2021).

## Things to keep in mind

* **Registration resolution.** Registration runs at 20 µm (`opts.registres`, `px_register`) whatever the atlas. An atlas much coarser than that is upsampled first, which costs memory and adds no detail.
* **Automatic initialization.** The first alignment matches edges of the sample to edges of the template. It was tuned on mouse brains at the scale of the Allen atlas. If it fails for a very different brain, place control points by hand in the GUI; the registration then starts from those.
* **Slice tracing.** The tracing GUIs on slice-module brains need the registration voxel size to be a whole multiple of the atlas voxel size (20 µm and a 10 µm or 20 µm atlas, for example).
* **Samples you have already registered** keep using the atlas they were registered with. Samples from before this option existed have no atlas name saved and are treated as registered to the Allen atlas.
