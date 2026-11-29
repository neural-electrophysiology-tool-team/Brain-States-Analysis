function untyped = reportUntypedRecordings(pData)
% REPORTUNTYPEDRECORDINGS List the recordings in pData that have no type.
%   untyped = reportUntypedRecordings(pData) returns a logical mask of the
%   rows of pData whose 'type' is undefined or empty, and prints them to
%   the command window.
%   In Figure2, pData.type comes from the recording name: 'Wake' -> Wake,
%   'Night' -> Sleep. A recording whose name has neither keeps no type, so
%   it counts as neither Wake nor Sleep. This lists those recordings.

t = pData.type;
if iscategorical(t)
    untyped = isundefined(t);
elseif isstring(t)
    untyped = ismissing(t) | strtrim(t) == "";
elseif iscell(t)
    untyped = cellfun(@(x) isempty(x) || strlength(strtrim(string(x))) == 0, t);
else
    error('reportUntypedRecordings: pData.type must be categorical, string or cellstr.');
end
untyped = untyped(:);

nUntyped = nnz(untyped);
if nUntyped == 0
    fprintf('All %d recordings have a type (Wake/Sleep).\n', height(pData));
    return
end

idx     = find(untyped);
animals = string(pData.Animal(idx));
recs    = string(pData.recNames(idx));

fprintf('\nWARNING: %d of %d recordings have no type, because their name contains neither ''Wake'' nor ''Night'':\n', ...
    nUntyped, height(pData));
for k = 1:nUntyped
    fprintf('  Animal=%s, recNames=%s\n', animals(k), recs(k));
end
fprintf('\n');
end
