opts = struct();
%=========================================================================
% options to change
%--------------------------------------------------------------------------
% for naming
opts.mousename  = 'DK001'; 
% change for the folder that contains stitched tiff files
opts.datafolder = 'D:\DATA\DK001'; 
opts.fproc      = fullfile('C:\DATA_sorted'); % where the processed volume is saved as a binary (fast SSD, at
% least 500 GB), will be deleted
% path to save results
opts.savepath   = fullfile(opts.datafolder, 'lightsuite'); 
%--------------------------------------------------------------------------
% some processing options
opts.tifftype           = 'channelperfile'; % can be planeperfile or channelperfile 
opts.pxsize             = [6.55 6.55 5]; % voxel size, xy and z, in um
opts.atlasid            = 'allen2020_10um'; % atlas to register to; see docs/custom_atlas.md to add your own
opts.atlasres           = 10; % voxel size of the atlas in um (taken from the atlas at registration)
opts.registres          = 20; % resolution to do the nonrigid registration, keep fixed, in um
opts.usegpu             = true; % activate if you have a GPU, used for cell detection
% cell detection parameters
opts.debug              = true; % toggle plotting (takes longer) for cell detections
opts.savecellimages     = false; % toggle saving of individual cell images
opts.celldiam           = 14; % approximate cell size in um
opts.thres_cell_detect  = [0.5 0.4]; % thresholds for detecting cells relative to background, first should be bigger than second
opts.channelforcells    = 3; % channel to use for cell detection, leave empty ([]) for none
opts.writetocsv         = false; % write cells to csv file
%  registration
opts.channelforregister = 1; % channel to use for registration
%--------------------------------------------------------------------------
opts                   = readLightsheetOpts(opts);
%=========================================================================
%% (auto) main processing pipeline, preprocess and detect cells
opts = preprocessLightSheetVolume(opts);
%%
% you can also use visualizeCellDetections to plot all the detections in sample
% space like this:
visualizeCellDetections(opts.savepath, Space = 'sample');
%% (auto) initialize registration
opts = initializeRegistration(opts.savepath);

%% (manual) Refine control points
optsfile = dir(fullfile(opts.savepath, 'regopts.mat'));
if ~isempty(optsfile)
    opts = load(fullfile(optsfile.folder, optsfile.name));
    opts = opts.opts;
end
matchControlPoints_unified(opts);

%% (auto) perform registration
optsfile = dir(fullfile(opts.savepath, 'regopts.mat'));
if ~isempty(optsfile)
    opts = load(fullfile(optsfile.folder, optsfile.name));
    opts = opts.opts;
end
% options for registration
opts.augmentpoints         = false; % whether to augment user-defined points with automatic ones
opts.weight_usr_pts        = 0.2;   % weight of user-defined points for atlas fitting, set to zero for image-only information
opts.bspline_spatial_scale = 0.64;  % in mm, how much you allow the bspline to bend (smaller is higher, but more prone to noise)
transform_params           = multiobjRegistration(opts, opts.weight_usr_pts, true);

%% (auto) apply registration to volume
% change function arguments if you want to skip saving
generateRegisteredBrainVolumes(opts.savepath, ...
    'writetocsv', true, 'saveregisteredvolume', true);
% each brain area is summarized by its median voxel intensity. Pass 'areafun'
% to use something else - any handle taking a vector and returning one number:
%   generateRegisteredBrainVolumes(opts.savepath, 'areafun', @mean);
%   generateRegisteredBrainVolumes(opts.savepath, 'areafun', @std);

%% (auto) apply registration to cell detections
% you can also run this function with a cell matrix of detections
% calculated outside LightSuite, as long as the transform parameters are
% provided as an argument
transformPointsToAtlas(opts.savepath, 'writetocsv', true);

% Points counted outside LightSuite go through the same transform. Supported
% formats are .mat ('cell_locations'), .csv (the same array as text) and ImageJ
% "Cell Counter" .xml marker files. Every point set must name its channel -
% from the file name ('chan_3_...'), from the marker <Type>, or explicitly:
%   transformPointsToAtlas('D:\data\cells.xml', 'savepath', opts.savepath, ...
%       'channel', [2 3], 'writetocsv', true);   % Type 1 -> chan 2, Type 2 -> chan 3

% To drop detection artifacts with the CNN classifier, pass a trained network
% (see demos\trainClassificationNetwork.m). This requires opts.savecellimages =
% true during detection. The verdict is cached next to the detections, so later
% runs reuse it unless you pass 'reclassify', true:
%   transformPointsToAtlas(opts.savepath, 'writetocsv', true, ...
%       'network', 'D:\nets\20260602_CellClassifierNet.mat');

%%
% you can use visualizeCellDetections to plot all the detections in atlas
% space like this:
visualizeCellDetections(opts.savepath, Space = 'atlas');
