function [permvec, R0, tiltdeg] = lmSampleOrientation(kind, folder)
%LMSAMPLEORIENTATION How a registered sample lies relative to its atlas.
%
%   [PERMVEC, R0, TILTDEG] = LMSAMPLEORIENTATION(KIND, FOLDER) reads the
%   registration in FOLDER (KIND is 'brain' or 'cord') and returns
%
%     PERMVEC  the orientation vector that brings the stored volume into
%              atlas orientation with LMORIENT: transform_params.how_to_perm
%              for a brain; for a straightened cord [1 2 3], or [1 2 -3] when
%              the registration ran against a rostrocaudally flipped atlas.
%     R0       3 x 3 orthogonal matrix mapping an offset in the atlas,
%              [x y z], to the same offset in the stored volume. It is the
%              rotation part (polar decomposition) of the registration
%              affine, so unlike PERMVEC it also knows how the sample is
%              tilted. Training uses it to cut every patch in atlas
%              orientation.
%     TILTDEG  the angle of the rotation that PERMVEC leaves over, i.e. how
%              far the oriented volume is still tilted from the atlas.
%
%   For an atlas volume use PERMVEC = [1 2 3] and R0 = eye(3).
%
%   See also LMORIENT, LMBUILDDATASET, LMTRAINNETWORK.

tr = load(fullfile(folder, 'transform_params.mat'));
switch kind
    case 'brain'
        permvec = tr.how_to_perm;
        L = tr.tform_affine_samp20um_to_atlas_10um_px.A(1:3, 1:3);   % oriented sample -> atlas
        F = eye(3);
    case 'cord'
        permvec = [1 2 3];
        F = eye(3);
        if tr.tofliprc
            permvec = [1 2 -3];
            F = diag([1 1 -1]);
        end
        % straightened sample -> flipped atlas; F takes it to the atlas as distributed
        L = F * tr.tform_affine_samp20um_to_atlas_20um_px.A(1:3, 1:3) * F;
    otherwise
        error('lmSampleOrientation:kind', 'KIND must be ''brain'' or ''cord''.');
end
% L maps an offset in the ORIENTED sample to an offset in the atlas
[U, ~, V] = svd(L);
Rot  = U * V';                                  % nearest orthogonal matrix
Rres = Rot';                                    % atlas offset -> oriented sample offset
R0   = lmOrient([], permvec, 'matrix') * Rres;  % atlas offset -> stored volume offset
tiltdeg = acosd(min(max((trace(Rres) * sign(det(Rres)) - 1) / 2, -1), 1));
end
