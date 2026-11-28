% RUNALL29  All 29 real seeds through the camera-style comparison of record
% (testing/shape3d/runRealSeedSet3D.m), for the untuned model and for the corrected
% model of the removable layer. Validation only: nothing is fitted to the drops.
%
% MEASURED DATA: seedKinematics_combined.mat. The comparison runner reads drops 1 and 2
% of each seed, which in the combined file are the FIRST repeat of the pitch release and
% of the flat ("yaw") release. Repeats 2 and 3 are not used here.
% RELEASES: flat from rest; 135 deg about the span with cfg.realReleaseOmega(2) about the span.
% Set `whichModels` to {'untuned'}, {'corrected'} or both; `pitchSpin` (rad/s, default 2).
% Outputs: Misc Outputs/Real Seeds/<date>_<name>/ (CSV, summary text, figures).

here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  P = seedPaths(root);  addpath(here);  addpath(fullfile(root, 'testing', 'shape3d'));
if exist('whichModels', 'var') ~= 1; whichModels = {'untuned', 'corrected'}; end
if exist('pitchSpin', 'var') ~= 1; pitchSpin = 2; end
Tc = struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 2, 'munkRollX', 0, 'copShift', 1);
if exist('Textra', 'var') == 1
    fnx = fieldnames(Textra);
    for q = 1:numel(fnx); Tc.(fnx{q}) = Textra.(fnx{q}); end
end
if exist('runTag', 'var') ~= 1; runTag = ''; end
stamp = datestr(now, 'yyyy-mm-dd'); %#ok<TNOW1,DATST>
for iw = 1:numel(whichModels)
    cfg = struct();
    cfg.trackFile = fullfile(fileparts(P.seedMassShape), 'seedKinematics_combined.mat');
    cfg.realReleaseOmega = [0 pitchSpin];
    name = sprintf('%s_%s%s_spin%g', stamp, whichModels{iw}, runTag, pitchSpin);
    if strcmp(whichModels{iw}, 'corrected')
        cfg.rhsFactory = @(bsp, c) applyTuning(bsp, c, Tc);
    end
    outDir = fullfile(P.misc, 'Real Seeds', name);
    fprintf('\n===== %s -> %s\n', whichModels{iw}, outDir);
    out = runRealSeedSet3D(cfg, outDir);
    fprintf('%s\n', out.lines{1:min(8, numel(out.lines))});
end
