% SIMULATEFORANIMATION  One real seed, the corrected model, two releases, saved densely
% for makeTalkAnimation.m.
%   flat   released level, from rest                       -> rotor
%   pitch  released at 135 deg about the span with a small spin about the span -> tumbling
% Corrected model = the removable layer of scratch/tuning_screen with every correction
% from published plate data (see the results document, experiment 15).

here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  P = seedPaths(root);  addpath(fullfile(root, 'scratch', 'tuning_screen'));
if exist('seedNum', 'var') ~= 1; seedNum = 24; end
if exist('pitchSpin', 'var') ~= 1; pitchSpin = 2; end
T = struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 2, 'munkRollX', 0, 'copShift', 1);
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
sd = loadRealSeeds([], struct('seeds', seedNum));
[f, sp] = applyTuning(sd.bsp, cfg, T);
rel = struct('name', {'flat', 'pitch'}, 'q0', {[1;0;0;0], axisAngleToQuat([0;0;1], deg2rad(135))}, 'w0', {[0;0;0], [0;0;pitchSpin]});
opt = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'Events', @ground);
run = struct([]);
for k = 1:2
    sol = ode45(f, [0 20], [0; 10; 0; rel(k).q0(:); zeros(3,1); rel(k).w0], opt);
    t = (0:0.0005:sol.x(end)).';  x = deval(sol, t).';
    run(k).name = rel(k).name;  run(k).t = t;  run(k).x = x;
    n = numel(t);  ang = zeros(n,1);  head = zeros(n,1);
    for i = 1:n
        R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));
        ang(i) = atan2(R(2,1), R(2,2));  head(i) = atan2(R(3,3), R(1,3));
    end
    turns = unwrap(ang)/(2*pi);  hd = unwrap(head)/(2*pi);
    fprintf('\n%s release, seed %d: reaches the ground at %.2f s\n   t(s)  fallen(m) sideways(m)  Vdown  about-span(rpm)  heading(rpm)\n', rel(k).name, seedNum, t(end));
    for tt = 0:0.25:t(end)
        i = find(t >= tt, 1);  j = min(n, i + 200);  i0 = max(1, i - 200);
        fprintf('  %5.2f   %6.2f    %6.2f    %5.2f    %8.0f       %8.0f\n', t(i), 10 - x(i,2), hypot(x(i,1), x(i,3)), -x(i,9), ...
            (turns(j) - turns(i0))/(t(j) - t(i0))*60, (hd(j) - hd(i0))/(t(j) - t(i0))*60);
    end
end
save(fullfile(here, sprintf('anim_seed%d.mat', seedNum)), 'run', 'sp', 'seedNum', 'T', 'pitchSpin');

function [v, term, dir] = ground(~, x)
    v = x(2);  term = 1;  dir = -1;
end
