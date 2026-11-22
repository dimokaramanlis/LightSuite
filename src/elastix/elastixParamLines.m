function txt = elastixParamLines(params)
%ELASTIXPARAMLINES Text of an elastix parameter file for a struct.
%
%   TXT = ELASTIXPARAMLINES(PARAMS) returns one "(Key value ...)" line per
%   non-empty field of PARAMS, each ending with a newline. Used by
%   ELASTIXWRITEPARAMS and ELASTIXEDITPARAMS.

keys  = fieldnames(params);
lines = cell(numel(keys), 1);
for ii = 1:numel(keys)
    value = params.(keys{ii});
    if isempty(value)
        lines{ii} = '';
    elseif ischar(value)
        lines{ii} = sprintf('(%s "%s")\n', keys{ii}, value);
    elseif isstring(value) || iscellstr(value)
        quoted    = strcat('"', cellstr(value(:)'), '"');
        lines{ii} = sprintf('(%s %s)\n', keys{ii}, strjoin(quoted, ' '));
    elseif islogical(value)
        names     = {'"false"', '"true"'};
        lines{ii} = sprintf('(%s %s)\n', keys{ii}, strjoin(names(value(:)' + 1), ' '));
    elseif isnumeric(value)
        lines{ii} = sprintf('(%s %s)\n', keys{ii}, strtrim(sprintf('%.15g ', double(value(:)'))));
    else
        error('elastixParamLines:badValue', ...
            'Parameter %s has an unsupported type (%s).', keys{ii}, class(value));
    end
end
txt = [lines{:}];
end
