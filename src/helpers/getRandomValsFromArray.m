function [randvals, irand] = getRandomValsFromArray(arrayforrand, Nrand, seed)
%GETRANDOMVALSFROMARRAY Random sample of the elements of an array.
%
%   RANDVALS = GETRANDOMVALSFROMARRAY(A, NRAND) returns NRAND elements of A
%   picked at random without repetition (all of them if A has fewer), as a
%   row vector. The sample is repeatable: the same array size always gives
%   the same elements, and the global random stream is left untouched. Use
%   it for the background levels, thresholds and contrast limits that are
%   estimated from a subset of a large image.
%
%   RANDVALS = GETRANDOMVALSFROMARRAY(A, NRAND, SEED) sets the seed of the
%   private random stream (default 1). With SEED empty the sample is drawn
%   from the global stream instead, so it changes from call to call (and
%   follows rng).
%
%   [RANDVALS, IRAND] = GETRANDOMVALSFROMARRAY(...) also returns the linear
%   indices of the sample, RANDVALS = A(IRAND).
%
%   See also RANDPERM, RANDSTREAM.

if nargin < 3
    seed = 1;
end
Nall  = numel(arrayforrand);
Nrand = min(Nall, Nrand);
if isempty(seed)
    irand = randperm(Nall, Nrand);
else
    irand = randperm(RandStream('mt19937ar', 'Seed', seed), Nall, Nrand);
end
randvals = arrayforrand(irand);
end
