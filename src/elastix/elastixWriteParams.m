function txt = elastixWriteParams(fname, params)
%ELASTIXWRITEPARAMS Write a struct as an elastix parameter file.
%
%   ELASTIXWRITEPARAMS(FNAME, PARAMS) writes one "(Key value ...)" line per
%   field. Char vectors and cell arrays of them are quoted, logicals become
%   "true" / "false", numbers are written with 15 significant digits. Empty
%   fields are skipped.
%
%   TXT = ELASTIXWRITEPARAMS('', PARAMS) only returns the text.
%
%   See also ELASTIXREADPARAMS, ELASTIXEDITPARAMS, ELASTIXDEFAULTPARAMS.

keys = fieldnames(params);
txt  = '';
for ii = 1:numel(keys)
    value = params.(keys{ii});
    if isempty(value)
        continue
    elseif ischar(value) || iscellstr(value)
        valstr = strjoin(strcat('"', cellstr(value), '"'), ' ');
    elseif islogical(value)
        names  = {'"false"', '"true"'};
        valstr = strjoin(names(value(:)' + 1), ' ');
    elseif isnumeric(value)
        valstr = strtrim(sprintf('%.15g ', double(value)));
    else
        error('elastixWriteParams:badValue', ...
            'Parameter %s has an unsupported type (%s).', keys{ii}, class(value));
    end
    txt = sprintf('%s(%s %s)\n', txt, keys{ii}, valstr);
end
if ~isempty(fname)
    fid = fopen(char(fname), 'w');
    if fid < 0
        error('elastixWriteParams:cannotWrite', 'Cannot write %s', char(fname));
    end
    fwrite(fid, txt);
    fclose(fid);
end
end
