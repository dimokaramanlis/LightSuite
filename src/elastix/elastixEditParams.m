function elastixEditParams(infile, outfile, changes)
%ELASTIXEDITPARAMS Copy an elastix parameter/transform file, changing some keys.
%
%   ELASTIXEDITPARAMS(INFILE, OUTFILE, CHANGES) writes a copy of INFILE to
%   OUTFILE in which the keys named by the fields of the struct CHANGES are
%   replaced, or appended if missing; an empty value removes the key. For
%   example CHANGES = struct('FinalBSplineInterpolationOrder', 0). INFILE and
%   OUTFILE may be the same file.
%
%   All other lines are copied as they are, so the transform coefficients
%   keep their full precision and large B-spline files are edited quickly.
%
%   See also ELASTIXREADPARAMS, ELASTIXWRITEPARAMS, ELASTIXTRANSFORM.

txt  = fileread(char(infile));
keys = fieldnames(changes);
for ii = 1:numel(keys)
    newline_ = strtrim(elastixWriteParams('', struct(keys{ii}, {changes.(keys{ii})})));
    pattern  = ['(?m)^[ \t]*\(' keys{ii} '[ \t][^\r\n]*\)[ \t]*\r?$'];
    if isempty(regexp(txt, pattern, 'once'))
        txt = sprintf('%s\n%s\n', strtrim(txt), newline_);
    else
        % \ and $ are special in a regexprep replacement
        txt = regexprep(txt, pattern, regexprep(newline_, '([\\$])', '\\$1'));
    end
end
fid = fopen(char(outfile), 'w');
if fid < 0
    error('elastixEditParams:cannotWrite', 'Cannot write %s', char(outfile));
end
fwrite(fid, txt);
fclose(fid);
end
