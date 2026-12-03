function params_pts_to_atlas = multiobjRegistration(opts, contol_point_wt, usemultistep)
%MULTIOBJREGISTRATION Registers the atlas to a sample volume.
%
%   Starts from the similarity transform of INITIALIZEREGISTRATION and fits
%   an affine and then a B-spline transform with elastix. If the user has
%   set control points, their distance enters the cost of both fits with
%   weight CONTOL_POINT_WT. Without user points both fits use the image
%   similarity only: the point term is kept with weight 0 and one dummy
%   pair. The automatic point pairs of the initialisation are not used.

%==========================================================================
% read reg volume and control points
fprintf('Loading data volume and pre-computed clouds...'); tic;
optspath = dir(fullfile(opts.savepath,'regopts.mat'));

% load volume and control points
dp       = opts.regvolpath;
dpopts   = fullfile(optspath.folder,   optspath.name);

volume   = readDownStack(dp);
regopts  = load(dpopts);
regopts  = regopts.opts;
regvolsize = size(volume);

% we permute the volume to match atlas
permvec = getOr(regopts, 'permute_sample_to_atlas', [1 3 2]);
volume  = permuteBrainVolume(volume, permvec);
fprintf('Done! Took %2.2f s\n', toc);
%==========================================================================
% we load user points, if there are any. Only these enter the fits: the
% automatic point pairs of the initialisation are not used here
cppath         = dir(fullfile(opts.savepath,'*tform.mat'));
cptshistology  = zeros(0, 3);
cptsatlas      = zeros(0, 3);
original_trans = regopts.original_trans;
if ~isempty(cppath)
    dpcp     = fullfile(cppath.folder,   cppath.name);
    cpdata   = load(dpcp);
    
    % make sure control points work
    np1           = cellfun(@(x) size(x,1),cpdata.atlas_control_points);
    np2           = cellfun(@(x) size(x,1),cpdata.histology_control_points);
    ikeep         = np1==np2 & np1>0;
    if any(ikeep)
        cptsatlas     = cat(1, cpdata.atlas_control_points{ikeep});
        cptshistology = cat(1, cpdata.histology_control_points{ikeep});
        cptsatlas     = cptsatlas(:, 1:3);
        cptshistology = cptshistology(:, 1:3);
    end

    if isfield(cpdata, 'ori_trans')
        original_trans = cpdata.ori_trans;
    end
end
hasuserpts = size(cptshistology, 1) > 0;
if hasuserpts
    % make sure x is in the correct place
    cptsatlas     = cptsatlas(:, [2 1 3]);
    cptshistology = cptshistology(:, [2 1 3]);
    cptshistology = original_trans.transformPointsInverse(cptshistology);
    cptsatlas     = cptsatlas/regopts.downfac_reg;
    fprintf('Found %d user-defined control points.\n', size(cptshistology, 1));
else
    % without user points the fits use the image similarity only: the point
    % term stays in the cost with weight 0 and a single dummy pair
    contol_point_wt = 0;
    fprintf('No user-defined control points, fitting on image similarity only.\n');
end
dummypt = (size(volume, [2 1 3]) + 1)/2;
%==========================================================================
% load atlas and bring it to the sample with the similarity transform of
% the initialisation (atlas px -> sample px)
atlas   = loadBrainAtlas(regopts);
fprintf('Loading and warping the atlas (%s)... \n', atlas.id); tic;
tv      = atlas.tv;
av      = atlas.av;
atlas.tv = []; atlas.av = [];

Rmoving    = imref3d(size(tv));
Rfixed     = imref3d(size(volume));
fdown      = regopts.downfac_reg;
Sdown      = [fdown*eye(3), (0.5 - 0.5*fdown)*ones(3, 1); 0 0 0 1];
tform_init = affinetform3d(original_trans.invert.A * Sdown);
tvinit     = imwarp(tv, Rmoving, tform_init, 'OutputView',Rfixed);
fprintf('Done! Took %2.2f s\n', toc);
%==========================================================================
% affine registration on image similarity and, if present, user points
if hasuserpts
    affmoving = tform_init.transformPointsForward(cptsatlas);
    afffixed  = cptshistology;
else
    affmoving = dummypt;
    afffixed  = dummypt;
end
[~, ~, affpath] = performMultObjAffineRegistration(tvinit, volume, opts.registres*1e-3, ...
    affmoving, afffixed, contol_point_wt, regopts.savepath);
clear tvinit;
tform_el  = parse_elastix_tform_all(affpath);
tform_aff = affinetform3d(tform_el.A * tform_init.A);
if hasuserpts
    cpaffine = tform_aff.transformPointsForward(cptsatlas);
else
    cpaffine      = dummypt;
    cptshistology = dummypt;
end
tvaffine = imwarp(tv, Rmoving, tform_aff, 'OutputView',Rfixed);
avaffine = imwarp(av, Rmoving, tform_aff, 'nearest','OutputView',Rfixed);
%==========================================================================
% we plot the affine step
voltoshow = uint8(255*single(volume)/single(quantile(volume, 0.999, 'all')));
for idim = 1:3
    cf = plotAnnotationComparison(voltoshow, single(avaffine), idim);
    print(cf, fullfile(regopts.savepath, sprintf('%s_dim%d_affine_registration', opts.mousename, idim)), '-dpng');
    close(cf);
end
%==========================================================================
% we perform the b-spline registration
optsreg.usemultistep          = usemultistep;
optsreg.cpwt                  = contol_point_wt;
optsreg.bspline_spatial_scale = getOr(opts, 'bspline_spatial_scale', 0.64);
optsreg.n_histogram_bins      = getOr(opts, 'n_histogram_bins', 48);

[reg, ~, bspltformpath, pathbspl] = performMultObjBsplineRegistration(tvaffine, volume, opts.registres*1e-3, ...
    cpaffine, cptshistology, regopts.savepath, optsreg);

avreg = transformAnnotationVolume(bspltformpath, avaffine, opts.registres*1e-3);
%==========================================================================
% we plot the b-spline step
for idim = 1:3
    cf = plotAnnotationComparison(voltoshow, single(avreg), idim);
    print(cf, fullfile(regopts.savepath, sprintf('%s_dim%d_bspline_registration', opts.mousename, idim)), '-dpng');
    close(cf);
end
%==========================================================================
% we save the annotation volume for inspection later
[fpath, volname, volext] = fileparts(dp);
dpannotout               = fullfile(fpath, sprintf('%s_annotation%s',volname, volext));
saveopts.compress  = 'lzw';
saveopts.message   = false;
saveastiff(unpermuteBrainVolume(avreg, permvec), dpannotout, saveopts);
%==========================================================================
% here we obtain the inverse transform
outdir     = fullfile(regopts.savepath, 'elastix_inverse_temp');
tformpath  = fullfile(regopts.savepath, 'bspline_samp_to_atlas_20um.txt');
elastixInvert(pathbspl, outdir, tformpath, 'iterfac', 2); % also removes outdir
%==========================================================================
% data saving
params_pts_to_atlas = struct();
params_pts_to_atlas.atlasid          = atlas.id;
params_pts_to_atlas.atlasres         = atlas.res;
params_pts_to_atlas.registres        = opts.registres;
params_pts_to_atlas.regvolsize       = regvolsize;
params_pts_to_atlas.atlassize        = size(tv);
params_pts_to_atlas.ori_pxsize       = regopts.pxsize;
params_pts_to_atlas.ori_size         = [regopts.Ny regopts.Nx regopts.Nz];
params_pts_to_atlas.how_to_perm      = permvec;
params_pts_to_atlas.elastix_um_to_mm = 1e-3;

params_pts_to_atlas.tform_bspline_samp20um_to_atlas_20um_px = tformpath;
params_pts_to_atlas.tform_affine_samp20um_to_atlas_10um_px  = tform_aff.invert;
params_pts_to_atlas.contol_pt_weight = contol_point_wt;
params_pts_to_atlas.use_multistep    = usemultistep;
save(fullfile(opts.savepath, 'transform_params.mat'), '-struct', 'params_pts_to_atlas')
%==========================================================================
end
