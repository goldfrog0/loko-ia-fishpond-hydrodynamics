%MAINDRIVER  Run the full Loko I`a fishpond analysis pipeline.
%
%   These stages are SCRIPTS, not functions: each one leaves variables in the
%   base workspace that later stages read. They must be run in this order, and
%   `clear` between stages will break the pipeline.
%
%   Stage flow:
%     import      -> noaadata, SontekArgonautFlow1, mokd2w
%     clean       -> Lokoia_data, noaaheight_Smooth, daterval, SontekNew
%     compare     -> lokoiaD, lokoiaNorm, Helmholtz parameters
%     discharge   -> Q, then measured-vs-modelled skill scores

addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'src')));

%% Import raw sensor and tide-gauge data
noaaimport;
sontekimport;
mokd2wimport;

%% Clean, smooth and interpolate onto a common 5-minute grid
DataCleaning_Extraction;
sontekcleaning;

%% Helmholtz-resonator model comparison
ModelComparison1

%% Discharge over time, measured vs modelled
dischargeoverTime;
dischargeoverTimePArt2;
