%% Landmark network: learn where users place registration landmarks
% Trains a 3D network on the landmarks users placed in the control point GUI
% and uses it to turn a 20 um volume (brain, spinal cord or atlas template)
% into a point cloud of landmark candidates that sit on intensity edges.
%
% Requires the Deep Learning, Image Processing, Statistics and Parallel
% Computing toolboxes and a GPU, plus elastix/transformix on the system path
% (used once, while building the dataset).

addpath(genpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'src')));

dataroot = 'D:\LightSuiteZenodo\data';        % brains_*/<mouse>, spinal_cords/<cord>
workroot = 'D:\DATA_folder\Mice';             % <mouse>/Anatomy/elastix_temp, see lmBrainClicks
outroot  = 'D:\LightSuiteLandmarkNet';

datasetdir = fullfile(outroot, 'dataset');
modeldir   = fullfile(outroot, 'model');
modelfile  = fullfile(modeldir, 'landmark_net.mat');
%% 1. Dataset
% Reads every registered sample, places the user landmarks in the volume
% they were clicked on, snaps them onto the nearest edge and splits the
% samples by animal into training, validation and test.
index = lmBuildDataset(dataroot, datasetdir, 'WorkRoot', workroot);
%% 2. Training
model = lmTrainNetwork(datasetdir, modeldir);
%% 3. Calibration, evaluation and diagnostic figures
% Sets the default threshold on the validation samples, then writes a point
% cloud and figures for every validation and test sample and both atlases.
results = lmEvaluate(datasetdir, modelfile, fullfile(outroot, 'evaluation'));
%% 4. Point cloud of a new volume
% Any 20 um isotropic volume, in any orientation.
vol = readDownStack(fullfile(dataroot, 'brains_TRAP2_tdTomato', 'YX045', 'sample_register_20um.tif'));
pts = lmDetectLandmarks(vol, modelfile);

figure;
scatter3(pts.x, pts.y, pts.z, 4, pts.score, 'filled');
axis equal; colormap turbo; colorbar;
xlabel('x (columns)'); ylabel('y (rows)'); zlabel('z (planes)');
title(sprintf('%d landmark candidates', height(pts)));
