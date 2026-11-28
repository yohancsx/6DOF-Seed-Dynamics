% RUNPITCHRATESWEEP  Does the corrected model tumble if the pitch release is given more
% spin? The drops' tumbling release gives the seed "a slight spanwise rotation" of
% unknown size; the simulations so far assumed 2 rad/s. Real tumbling is about 160 rad/s.
% Model: short-plate corrections + rotational lift at the centre of pressure, with
% Iversen's aspect-ratio factor. No drop-tuned dials. Release: 135 deg about the span,
% from 10 m, with the given spin about the span.
% Numbers for the tumbling state are on the mean flight path over the end window.

here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  P = seedPaths(root);  addpath(here);
if exist('T', 'var') ~= 1; T = struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 2); end
if exist('saveTag', 'var') ~= 1; saveTag = 'rotCoP_Iv'; end
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
if exist('seedNums', 'var') ~= 1; seedNums = [10 18 5 7]; end
if exist('w0List', 'var') ~= 1; w0List = [2 10 30 60 150]; end
seeds = loadRealSeeds([], struct('seeds', seedNums));
[WW, SS] = ndgrid(1:numel(w0List), 1:numel(seeds));  n = numel(WW);  out = cell(1, n);
bspAll = {seeds.bsp};
parfor j = 1:n
    out{j} = oneRun(bspAll{SS(j)}, cfg, T, w0List(WW(j))); %#ok<PFBNS>
end
out = [out{:}];
save(fullfile(here, sprintf('pitch_rate_sweep_%s.mat', saveTag)), 'out', 'WW', 'SS', 'seedNums', 'w0List', 'T');
fprintf('\nPitch release with different starting spin. Measured tumbling: rate 0.44-0.48, path 30-40 deg from vertical, lift 0.62, drag 1.06, spiral ~38 rpm\n');
fprintf('%-5s %-9s | %-9s %6s %7s %6s %6s %6s %6s %8s\n', 'seed', 'spin0', 'tumbling', 'S', 'spiral', 'tilt', 'glide', 'CLnet', 'CDnet', 'tOnset');
for j = 1:n
    r = out(j);
    fprintf('%-5d %-9g | %-9.2f %6.2f %7.0f %6.1f %6.1f %6.2f %6.2f %8.2f\n', seedNums(SS(j)), w0List(WW(j)), r.tumbFrac, r.S, abs(r.spiral), r.tilt, r.glide, r.CL, r.CD, r.tEnd);
end
fprintf('tumbling = share of the drop spent tumbling; tOnset column = time to reach the ground (s).\n');

function r = oneRun(bsp, cfg, T, w0)
    r = struct('S', NaN, 'spiral', NaN, 'tilt', NaN, 'glide', NaN, 'CL', NaN, 'CD', NaN, 'tumbFrac', NaN, 'tEnd', NaN);
    try
        sg = bsp.stripGeom;  span = sum(sg.strips.dz);  area = sum(sg.strips.chord.*sg.strips.dz);
        chord = area/span;   WL = sg.massParams.M_total/area;
        f = applyTuning(bsp, cfg, T);
        q0 = axisAngleToQuat([0;0;1], deg2rad(135));
        opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'Events', @ground);
        sol = ode45(f, [0 20], [0; 10; 0; q0(:); zeros(3,1); 0; 0; w0], opt);
        dt = 0.002;  t = (0:dt:sol.x(end)).';  x = deval(sol, t).';  n = numel(t);  r.tEnd = t(end);
        ang = zeros(n,1);  head = zeros(n,1);  sy = zeros(n,1);
        for i = 1:n
            R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));
            ang(i) = atan2(R(2,1), R(2,2));  head(i) = atan2(R(3,3), R(1,3));  sy(i) = R(2,3);
        end
        turns = unwrap(ang)/(2*pi);  hd = unwrap(head)/(2*pi);
        w = round(0.1/dt);  ii = (1+w:n-w).';
        pr = zeros(n,1);  yr = zeros(n,1);
        pr(ii) = (turns(ii+w) - turns(ii-w))/(2*w*dt)*60;  yr(ii) = (hd(ii+w) - hd(ii-w))/(2*w*dt)*60;
        valid = false(n,1);  valid(ii) = true;
        tumbling = abs(pr) > 300 & abs(pr) > 2*abs(yr);
        r.tumbFrac = mean(tumbling(valid));
        e = valid & t >= prctile(t, 75);  et = e & tumbling;
        if nnz(et) > 0.5*nnz(e)
            Vm = mean(x(et, 8:10), 1);  U = norm(Vm);
            r.glide = atan2d(hypot(Vm(1), Vm(3)), -Vm(2));
            qd = 0.5*cfg.rhoFluid*U^2;
            r.CL = WL*cfg.g*sind(r.glide)/qd;  r.CD = WL*cfg.g*cosd(r.glide)/qd;
            r.S  = median(abs(pr(et)))*2*pi/60*chord/(2*U);
            r.spiral = median(yr(et));  r.tilt = median(asind(abs(sy(et))));
        end
    catch err
        warning('runPitchRateSweep:runFailed', '%s', err.message);
    end
end

function [v, term, dir] = ground(~, x)
    v = x(2);  term = 1;  dir = -1;
end
