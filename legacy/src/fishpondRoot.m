function root = fishpondRoot()
%FISHPONDROOT Absolute path to the project root directory.
%   Resolved from this file's own location, so the project can be moved or
%   cloned anywhere without editing hard-coded paths. Used by the import
%   scripts to locate data/raw regardless of the current working directory.
%
%   This file lives at legacy/src/, so the root is three levels up, not two.
%   data/ stays at the repository root because the Python port reads the
%   same files.
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
end
