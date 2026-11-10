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
%% 1. Dataset
% Reads every registered sample, places the user landmarks in the volume
% they were clicked on, snaps them onto the nearest edge, carries every
% user's landmarks into every other sample through the atlas, and splits
% the samples by animal into training, validation and test.
index = lmBuildDataset(dataroot, datasetdir, 'WorkRoot', workroot);
%% 2. Training
% Slices along the three atlas planes, ResNet-18 encoder. About 1.5 hours on
% an RTX A4000.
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
