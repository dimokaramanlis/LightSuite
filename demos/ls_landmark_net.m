%% Landmark network: learn where users place registration landmarks
% Trains a 2D network on the landmarks users placed in the control point GUI
% and uses it to turn a 20 um volume or image (brain, spinal cord or atlas
% template) into a point cloud of landmark candidates that sit on intensity
% edges, e.g. as input for point-cloud registration.
%
% Requires the Deep Learning, Image Processing, Statistics and Parallel
% Computing toolboxes, a GPU, the "Deep Learning Toolbox Model for ResNet-18
% Network" support package (for the pretrained encoder), and
% elastix/transformix on the system path (used once, to build the dataset).

addpath(genpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'src')));

dataroot = 'D:\LightSuiteZenodo\data';        % brains_*/<mouse>, spinal_cords/<cord>
workroot = 'D:\DATA_folder\Mice';             % <mouse>/Anatomy/elastix_temp, see lmBrainClicks
outroot  = 'D:\LightSuiteLandmarkNet';

datasetdir = fullfile(outroot, 'dataset');
modeldir   = fullfile(outroot, 'model');
modelfile  = fullfile(modeldir, 'landmark_net.mat');
% The current default model (version 5, trained 2026-11-12) is kept as
% fullfile(modeldir, 'landmark_net_v5_20261112.mat'); point MODELFILE there
% to detect landmarks without retraining (sections 1 and 2 can be skipped).
%% 1. Dataset
% Reads every registered sample, places the user landmarks in the volume
% they were clicked on, snaps them onto the nearest edge, carries every
% user's landmarks into every other sample through the atlas, and splits
% the samples by animal into training, validation and test.
index = lmBuildDataset(dataroot, datasetdir, 'WorkRoot', workroot);
%% 1b. Sectioned brains
% Brains cut into physical sections and registered with the slice module,
% with the landmarks users placed on the sections. Added to the dataset
% above without touching its files ('Kinds'); one stack of 20 um sections
% per brain. Leave out 'Kinds' to build everything in one go.
sliceroot = 'D:\AnasBrains';                  % searched for slice-module registrations
index = lmBuildDataset(dataroot, datasetdir, 'WorkRoot', workroot, ...
    'SliceRoot', sliceroot, 'Kinds', {'section'});
%% 1c. Alternative: everything in one go, split by click
% For the final model: every animal is used for training and 10% of each
% animal's landmarks are held out for calibration and 10% for testing.
% 'ExtraBrains' adds registered light-sheet brains by their registration
% folder; 'SliceRoot' can be several folders.
%
%   extra = {'D:\DATA_folder\Mice\DK038\Anatomy', ...
%       'K:\localization_imaging\20260724_YX065_1p25x\lightsuite'};
%   index = lmBuildDataset(dataroot, datasetdir, 'WorkRoot', workroot, ...
%       'ExtraBrains', extra, 'SliceRoot', {sliceroot, 'K:\localization_imaging'}, ...
%       'SplitBy', 'click');
%
% lmEvaluate then reports the held-out and the training landmarks of every
% sample; pass 'Samples' to choose which samples get figures.
%
% The dataset keeps every imaged channel of a sample ('xqextra') and the GUI
% slice each landmark was clicked on ('planedim', 'planeQ'). Sectioned
% brains whose aligned sections are gone are rebuilt from volume_centered
% (lmSliceRecoverImages), with or without B-spline files.
%% 2. Training
% Slices along the three atlas planes, ResNet-18 encoder, plus whole
% sections of the sectioned brains. Half of the slices through a landmark
% are the very plane the user clicked on ('GuiPlaneFraction'), and half of
% the slices of a multi-channel sample show another channel or a blend
% ('ExtraChannelFraction'). About 1.5 hours on an RTX A4000.
model = lmTrainNetwork(datasetdir, modeldir);
%% 3. Calibration, evaluation and diagnostic figures
% Sets the default threshold so that 90% of the validation users' landmarks
% have a point within 120 um, then writes a point cloud and figures for
% every validation and test sample and both atlases.
results = lmEvaluate(datasetdir, modelfile, fullfile(outroot, 'evaluation'));
%% 4. Point cloud of a volume
% Any 20 um isotropic volume. 'Orientation' is the vector LightSuite keeps
% for the sample (brain_orientation.txt / how_to_perm); the points come back
% in the coordinates of the volume as stored.
folder = fullfile(dataroot, 'brains_TRAP2_tdTomato', 'YX045');
vol    = readDownStack(fullfile(folder, 'sample_register_20um.tif'));
pts    = lmDetectLandmarks(vol, modelfile, 'Orientation', load(fullfile(folder, 'transform_params.mat')).how_to_perm);

figure;
scatter3(pts.x, pts.y, pts.z, 3, pts.score, 'filled');
axis equal; colormap turbo; colorbar;
xlabel('x (columns)'); ylabel('y (rows)'); zlabel('z (planes)');
title(sprintf('%d landmark candidates', height(pts)));

% a smaller cloud: the best-scoring points only
ptsbest = lmDetectLandmarks(vol, modelfile, 'Orientation', [1 3 2], 'MaxPoints', 5000);
%% 5. Points of a single 2D image
% A section laid out like a slice of an atlas-oriented volume, here a
% coronal plane (rows dorsoventral, columns mediolateral).
volc = lmOrient(vol, [1 3 2]);
img  = squeeze(volc(round(size(volc, 1) / 2), :, :));
pts2 = lmDetectLandmarks(img, modelfile);

figure;
imagesc(img); colormap gray; axis image off; hold on;
scatter(pts2.x, pts2.y, 8, 'r', 'filled');
title(sprintf('%d landmark candidates on one section', height(pts2)));
%% 6. Points of a physical section
% A section of a slice-module brain at 20 um (sample_register_20um.tif), with
% the landmarks its user placed on it.
secfolder = fullfile(sliceroot, 'YX029', 'lightsuite');
secs      = lmSliceImages(secfolder);
clicks    = lmSliceClicks(secfolder);
k         = 40;
pts3      = lmDetectLandmarks(secs(:, :, k), modelfile);

figure;
imagesc(secs(:, :, k)); colormap gray; axis image off; hold on;
scatter(pts3.x, pts3.y, 8, 'r', 'filled');
plot(clicks(clicks(:, 3) == k, 1), clicks(clicks(:, 3) == k, 2), 'go', 'MarkerSize', 8);
title(sprintf('section %d: %d landmark candidates (red), user landmarks (green)', k, height(pts3)));
