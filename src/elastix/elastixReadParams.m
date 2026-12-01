function params = elastixReadParams(fname)
%ELASTIXREADPARAMS Read an elastix parameter or transform file into a struct.
%
%   PARAMS = ELASTIXREADPARAMS(FNAME) returns one field per "(Key value ...)"
%   line. Numbers become double row vectors, a quoted string becomes a char
%   vector, several quoted strings become a cell array of char vectors.
%   "true" / "false" stay strings.
%
%   To change a few values of a transform file, prefer ELASTIXEDITPARAMS: it
%   leaves the (long) TransformParameters line untouched.
%
%   See also ELASTIXWRITEPARAMS, ELASTIXEDITPARAMS.

txt    = fileread(char(fname));
tokens = regexp(txt, '(?m)^[ \t]*\((\w+)[ \t]*([^\r\n]*)\)[ \t]*(?://[^\r\n]*)?\r?$', 'tokens');
if isempty(tokens)
    error('elastixReadParams:empty', 'No parameters found in %s', char(fname));
end
params = struct();
for ii = 1:numel(tokens)
    key = tokens{ii}{1};
    val = strtrim(tokens{ii}{2});
    if startsWith(val, '"')
        strs = regexp(val, '"([^"]*)"', 'tokens');
        strs = cellfun(@(c) c{1}, strs, 'UniformOutput', false);
        if isscalar(strs)
            strs = strs{1};
        end
        params.(key) = strs;
    else
        params.(key) = sscanf(val, '%f')';
    end
end
end
