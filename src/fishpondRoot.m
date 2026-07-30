function root = fishpondRoot()
%FISHPONDROOT Absolute path to the project root directory.
%   Resolved from this file's own location, so the project can be moved or
%   cloned anywhere without editing hard-coded paths. Used by the import
%   scripts to locate data/raw regardless of the current working directory.
    root = fileparts(fileparts(mfilename('fullpath')));
end
