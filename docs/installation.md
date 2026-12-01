# Installation

Installing LightSuite takes three things: the LightSuite code on MATLAB's path, a few MATLAB toolboxes and add-ons, and one setup command that downloads the external programs and atlases for you. You do not need to install Elastix yourself or edit the system `PATH`.

Follow these steps to set up your environment correctly:

### 1. Get LightSuite
To install LightSuite and stay up-to-date, clone the [LightSuite repository](https://github.com/dimokaramanlis/LightSuite) and add it to MATLAB's path. If you're not familiar with GitHub, the easiest starting point is using [GitHub Desktop](https://github.com/apps/desktop). The cleanest way to add a repository to MATLAB's path is by adding the following line to `~\Documents\MATLAB\startup.m`, a script that MATLAB runs every time it starts:

```addpath(genpath('~\Documents\GitHub\LightSuite'))```

### 2. MATLAB Requirements
You need **MATLAB R2022b** or newer. Ensure the following toolboxes are installed:

* Computer Vision Toolbox
* Image Processing Toolbox
* Optimization Toolbox
* Parallel Computing Toolbox
* Statistics and Machine Learning Toolbox

### 3. Install the Bioformats add-ons
LightSuite reads microscope file formats through two add-ons, which you install yourself and make available to the MATLAB path:

* [Bioformats Image Toolbox](https://ch.mathworks.com/matlabcentral/fileexchange/129249-bioformats-image-toolbox)
* [Bioformats functions](https://downloads.openmicroscopy.org/bio-formats/5.5.0/artifacts/bfmatlab.zip) (`bfmatlab`): unzip the archive to a permanent location and add the folder to MATLAB's path.

### 4. Run setupLightSuite
In MATLAB, run:

```matlab
setupLightSuite
```

This creates the folder `.lightsuite` in your user home folder (`C:\Users\<you>\.lightsuite` on Windows, `~/.lightsuite` on Linux and macOS) and downloads into it:

| What | Used for | Subfolder |
| :--- | :--- | :--- |
| [Elastix](https://elastix.lumc.nl/) 5.3.1 (5.2.0 on Intel Macs) | The `elastix` and `transformix` programs, which compute and apply the deformable (B-spline) registration | `elastix/` |
| [Allen CCF 2020](https://alleninstitute.github.io/abc_atlas_access/descriptions/Allen-CCF-2020.html), 10 µm | The mouse brain atlas: template, annotation and region tables | `atlases/allen_ccf_2020/` |
| [Fiederling et al. 2021](https://www.sciencedirect.com/science/article/pii/S2667237521001260) | The spinal cord atlas | `atlases/spinal_cord_fiederling_2021/` |
| [bcpd](https://github.com/ohirose/bcpd), by Osamu Hirose (Windows only) | The point-cloud registration program that initializes the alignment | `bcpd/` |

The downloads take about 0.8 GB of disk space. Nothing has to be added to the system `PATH` or to MATLAB's path. Files that are already there are kept, so you can run `setupLightSuite` again at any time, for example after an interrupted download.

**Other atlases.** To register to an atlas of your own (another species, age or parcellation), add it with `addLightSuiteAtlas`: see [Using your own atlas](custom_atlas.md).

**Optional: cortical flatmaps.** The files for projecting data onto the Allen cortical flatmap (0.6 GB more) are downloaded only on request:

```matlab
setupLightSuite('components', 'flatmap')
```

**Linux and macOS: build bcpd.** bcpd is distributed as a ready-made program for Windows only. On Linux and macOS, build it yourself from the [bcpd repository](https://github.com/ohirose/bcpd) and copy the resulting file `bcpd` into the `bcpd/` folder of `.lightsuite`. `check_lightsuite_installation` does not check bcpd on these systems.

**Linux: system version.** The Elastix download for Linux needs an x86-64 system with glibc 2.35 or newer (for example Ubuntu 22.04).

**Windows: Visual C++ redistributable.** Elastix needs the Microsoft Visual C++ redistributable (x64), which most computers already have. If `setupLightSuite` reports that Elastix does not start, install it from [here](https://aka.ms/vs/17/release/vc_redist.x64.exe) and run `setupLightSuite` again.

#### Keeping the downloads somewhere else
To use another folder, for example on a drive with more space, set the environment variable `LIGHTSUITE_HOME` **before** running `setupLightSuite`. An environment variable is a named setting that programs read when they run. The simplest way to set this one for MATLAB is a line in `startup.m`:

```matlab
setenv('LIGHTSUITE_HOME', 'D:\lightsuite_data')
```

To move a folder that already exists, move its contents to the new location and set `LIGHTSUITE_HOME` in the same way. Run `lightsuiteHome` to see which folder is in use.

### 5. Check installation
`setupLightSuite` ends by checking the installation. You can repeat the check at any time:

```matlab
check_lightsuite_installation
```

It prints one line per item (MATLAB version, toolboxes, Bioformats add-ons, Elastix, atlases, bcpd), marked `ok` or `MISSING`, and says how to fix what is missing. All items are checked and nothing is changed. If the report ends with `LightSuite is ready to use.`, you're good to go.

### Updating
Run `updateLightSuite` to pull the latest changes for LightSuite and for the dependencies you cloned with git (bcpd, Bioformats Image Toolbox). `updateLightSuite('checkonly', true)` only lists the incoming changes. Elastix and the atlases are not git repositories: run `setupLightSuite` again after an update to download anything new.

### Upgrading from an older installation
Earlier versions of LightSuite needed Elastix 5.1.0 on the system `PATH`, the `matlab_elastix` and `yamlmatlab` repositories, and the atlas files on MATLAB's path. After updating LightSuite:

1. Run `setupLightSuite`. Atlas files found on MATLAB's path are copied into `.lightsuite` instead of being downloaded again.
2. Remove `matlab_elastix` and `yamlmatlab` from MATLAB's path. They are no longer used and can be deleted.
3. Remove the Elastix entry from the system `PATH` if you like. It is no longer used, and neither is the old Elastix folder.
4. The old atlas folders can stay on MATLAB's path or be removed once `check_lightsuite_installation` reports the atlases inside `.lightsuite`. Atlas files on MATLAB's path are still found if you never run `setupLightSuite`.

Registrations made with an older installation (transform files written by Elastix 5.1.0) keep working, so you do not need to register your samples again.
