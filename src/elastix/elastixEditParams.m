function elastixEditParams(infile, outfile, varargin)
%ELASTIXEDITPARAMS Copy an elastix parameter/transform file, changing some keys.
%
%   ELASTIXEDITPARAMS(INFILE, OUTFILE, CHANGES) writes a copy of INFILE to
%   OUTFILE in which the keys named by the fields of the struct CHANGES are
%   replaced (or appended if missing). Name/value pairs work as well:
%   ELASTIXEDITPARAMS(INFILE, OUTFILE, 'FinalBSplineInterpolationOrder', 0).
%   An empty value removes the key. INFILE and OUTFILE may be the same file.
%
%   All other lines are copied verbatim, so the transform coefficients keep
%   their full precision and large B-spline files are edited quickly.
%
%   See also ELASTIXREADPARAMS, ELASTIXWRITEPARAMS, ELASTIXTRANSFORM.

if isscalar(varargin) && isstruct(varargin{1})
    changes = varargin{1};
else
    changes = cell2struct(varargin(2:2:end), varargin(1:2:end), 2);
end
txt  = fileread(char(infile));
keys = fieldnames(changes);
for ii = 1:numel(keys)
    newline_ = strtrim(elastixParamLines(struct(keys{ii}, {changes.(keys{ii})})));
    pattern  = ['(?m)^[ \t]*\(' keys{ii} '[ \t][^\r\n]*\)[ \t]*\r?$'];
    if isempty(regexp(txt, pattern, 'once'))
        if ~isempty(newline_)
            txt = sprintf('%s\n%s\n', regexprep(txt, '\s+$', ''), newline_);
        end
    else
        % a function-free replacement: escape the characters regexprep expands
        txt = regexprep(txt, pattern, regexprep(newline_, '([\\$])', '\\$1'));
    end
end
fid = fopen(char(outfile), 'w');
if fid < 0
    error('elastixEditParams:cannotWrite', 'Cannot write %s', char(outfile));
end
closefile = onCleanup(@() fclose(fid));
fwrite(fid, txt);
end
