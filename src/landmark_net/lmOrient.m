function out = lmOrient(in, permvec, mode, volsize)
%LMORIENT Bring a volume into atlas orientation, and points back out of it.
%
%   VOLC = LMORIENT(VOL, PERMVEC) reorders and flips the dimensions of the 3D
%   volume VOL exactly as permuteBrainVolume does: VOLC = permute(VOL,
%   abs(PERMVEC)), then every dimension d with PERMVEC(d) < 0 is flipped.
%   PERMVEC is the orientation vector LightSuite stores for a sample
%   (brain_orientation.txt, transform_params.how_to_perm); [1 2 3] leaves the
%   volume as it is. The landmark network expects its input in this
%   orientation: dimension 1 anteroposterior, 2 dorsoventral, 3 mediolateral
%   for a brain.
%
%   VOL = LMORIENT(VOLC, PERMVEC, 'unvolume') undoes it.
%
%   PTS = LMORIENT(PTSC, PERMVEC, 'points2vol', SIZE(VOL)) takes N x 3 points
%   [x y z] = [col row plane] in the oriented volume VOLC back to the
%   coordinates of VOL. PTSC = LMORIENT(PTS, PERMVEC, 'points2canon',
%   SIZE(VOL)) goes the other way. Columns beyond the third are kept.
%
%   M = LMORIENT([], PERMVEC, 'matrix') returns the 3 x 3 matrix that maps an
%   offset in VOLC to the same offset in VOL, both as [x y z].
%
%   See also LMDETECTLANDMARKS, PERMUTEBRAINVOLUME.

if nargin < 3
    mode = 'volume';
end
p = abs(permvec(:))';
f = permvec(:)' < 0;
assert(isequal(sort(p), 1:3), 'lmOrient:permvec', ...
    'PERMVEC must be a signed permutation of [1 2 3].');

switch mode
    case 'volume'
        out = permute(in, p);
        for d = find(f)
            out = flip(out, d);
        end
    case 'unvolume'
        out = in;
        for d = find(f)
            out = flip(out, d);
        end
        out = ipermute(out, p);
    case 'matrix'
        Pd = zeros(3);                         % in array dimensions
        for d = 1:3
            Pd(p(d), d) = 1 - 2 * f(d);
        end
        X   = [0 1 0; 1 0 0; 0 0 1];           % [x y z] <-> [dim1 dim2 dim3]
        out = X * Pd * X;
    case {'points2vol', 'points2canon'}
        csz = volsize(p);                      % size of the oriented volume
        out = in;
        if isempty(in)
            return
        end
        a = double(in(:, [2 1 3]));            % [dim1 dim2 dim3]
        if strcmp(mode, 'points2vol')
            for d = find(f)
                a(:, d) = csz(d) + 1 - a(:, d);
            end
            v = zeros(size(a));
            v(:, p) = a;
        else
            v = a(:, p);
            for d = find(f)
                v(:, d) = csz(d) + 1 - v(:, d);
            end
        end
        out(:, 1:3) = v(:, [2 1 3]);
    otherwise
        error('lmOrient:mode', 'Unknown mode ''%s''.', mode);
end
end
