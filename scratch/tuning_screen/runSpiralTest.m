% RUNSPIRALTEST  The banked spiral while tumbling, in the corrected model: how does it
% respond to the strength of the roll moment in sideslip?
% Base model: short-plate corrections + rotational lift at the centre of pressure
% (Iversen aspect-ratio factor). Pitch release with 60 rad/s about the span, 4 seeds.
%   munkRoll < 1  weakens the model's across-span added-mass moment. The fixed-plate
%                 test found it about twice the published value in sideslip.
%   rollK > 0     strengthens the same effect (the earlier roll term).
base = struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 2);
cases = { 'base (added-mass roll moment)',      struct(); ...
          'added-mass roll moment x0.5',         struct('munkRollX', 0.5); ...
          'Richards force position instead',     struct('munkRollX', 0, 'copShift', 1); ...
          'neither',                             struct('munkRollX', 0) };
here0 = fileparts(mfilename('fullpath'));  summary = {};
for ic = 1:size(cases, 1)
    T = base;  fn = fieldnames(cases{ic, 2});
    for q = 1:numel(fn); T.(fn{q}) = cases{ic, 2}.(fn{q}); end
    saveTag = sprintf('spiral_case%d', ic);
    w0List = 60;  seedNums = [10 18 5 7]; %#ok<NASGU>
    run(fullfile(here0, 'runPitchRateSweep.m'));
    md = @(v) median(v(~isnan(v)));
    summary(end+1, :) = {cases{ic, 1}, nnz([out.tumbFrac] > 0.5), md([out.S]), md(abs([out.spiral])), md([out.tilt]), md([out.glide]), md([out.CL]), md([out.CD])}; %#ok<SAGROW>
end
fprintf('\nSUMMARY (medians over the seeds that tumble). Measured: rate 0.44-0.48, spiral ~38 rpm, path 30-40 deg, lift 0.62, drag 1.06\n');
fprintf('%-36s %8s %6s %8s %6s %6s %6s %6s\n', 'case', 'tumbling', 'S', 'spiral', 'tilt', 'glide', 'CLnet', 'CDnet');
for i = 1:size(summary, 1)
    fprintf('%-36s %5d/4 %6.2f %8.0f %6.1f %6.1f %6.2f %6.2f\n', summary{i, :});
end
