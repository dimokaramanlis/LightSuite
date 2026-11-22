function elastixWriteParams(fname, params)
%ELASTIXWRITEPARAMS Write a struct as an elastix parameter file.
%
%   ELASTIXWRITEPARAMS(FNAME, PARAMS) writes one "(Key value ...)" line per
%   field. Char vectors, strings and cell arrays of them are quoted, logicals
%   become "true" / "false", numbers are written with 15 significant digits.
%   Empty fields are skipped.
%
%   See also ELASTIXREADPARAMS, ELASTIXEDITPARAMS, ELASTIXDEFAULTPARAMS.

fid = fopen(char(fname), 'w');
if fid < 0
    error('elastixWriteParams:cannotWrite', 'Cannot write %s', char(fname));
end
closefile = onCleanup(@() fclose(fid));
fwrite(fid, elastixParamLines(params));
end
