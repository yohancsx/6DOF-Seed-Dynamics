% RUNSCREEN  One-at-a-time tuning screen on real seeds, against their measured drops.
%
% For each tuning configuration (applyTuning.m: a removable layer, model untouched)
% it flies a subset of the measured seeds from 10 m with the two experimental
% releases and compares dimensionless numbers with the drops:
%   flat release  (yaw drop):   planform drag coefficient, tip-speed ratio, tumbling share
%   pitch release (pitch drop): tumbling rate w c / 2U, C_L, C_D, spiral rate
% The simulated numbers are taken directly from the simulated state (not through the
% camera emulation of computeRateMetrics), so this is a SCREEN, not the comparison of
% record. Measured values are per-seed means over the three repeats
% (seedKinematics_combined_seeds.csv).
%
% Exploratory tuning against free-flight data: allowed short-term by the user on
% 2026-11-19; the standing rule (free flight = validation only) is not changed.

here = fileparts(mfilename('fullpath'));  outDir = here;
while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
addpath(here);  P = seedPaths(here);  addpath(outDir);

if exist('seedNums', 'var') ~= 1; seedNums = [10 18 9 20 5 24 7 16]; end
if exist('tag', 'var') ~= 1;      tag = 'oat'; end
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
dropH = 10;  tCap = 20;

% ---- configurations: baseline, each knob alone, two combinations -----------
if exist('C', 'var') ~= 1
    C = { 'baseline',            struct(); ...
          'CD2 1.2',             struct('CD2', 1.2); ...
          'tip relief 1',        struct('tipRelief', 1); ...
          'CL1 3.5',             struct('CL1', 3.5); ...
          'CR 0.7',              struct('CR', 0.7); ...
          'CDrot 1.0',           struct('CDrot', 1.0); ...
          'CDrot 2.8',           struct('CDrot', 2.8); ...
          'k 0.5',               struct('k', 0.5); ...
          'k 1.0',               struct('k', 1.0); ...
          'CD2 1.2 + k 1',       struct('CD2', 1.2, 'k', 1.0); ...
          'all 3D + k 1',        struct('CD2', 1.2, 'tipRelief', 1, 'CL1', 3.5, 'CR', 0.7, 'k', 1.0) };
end
nC = size(C, 1);

% ---- seeds and their measured numbers --------------------------------------
seeds = loadRealSeeds([], struct('seeds', seedNums));
E = readtable(fullfile(fileparts(P.seedMassShape), 'seedKinematics_combined_seeds.csv'), 'VariableNamingRule', 'preserve');
nS = numel(seeds);  G = struct([]);
for s = 1:nS
    sg = seeds(s).bsp.stripGeom;
    g.num = seeds(s).seedNum;  g.span = sum(sg.strips.dz);  g.area = sum(sg.strips.chord.*sg.strips.dz);
    g.chord = g.area/g.span;   g.M = sg.massParams.M_total;  g.WL = g.M/g.area;
    e = E(E.Seed == g.num, :);
    dynP = @(V) 0.5*cfg.rhoFluid*V.^2;
    Vy = e.descentSpeedEnd_mps_yawDrop;
    g.x.CDpl   = g.WL*cfg.g/dynP(Vy);
    g.x.lam    = abs(e.YawRate_rpm)*2*pi/60*(g.span/2)/Vy;
    g.x.yawSgn = sign(e.YawRate_rpm);
    g.x.tumbFlat = e.YawDrop_TumbleFrac;
    Vp = e.descentSpeedEnd_mps_pitchDrop;  Vh = e.horizSpeedEnd_mps_pitchDrop;  U = hypot(Vp, Vh);  gam = atan2(Vh, Vp);
    g.x.S  = e.PitchRate_rpm*2*pi/60*g.chord/(2*U);
    g.x.CD = g.WL*cfg.g*cos(gam)/dynP(U);   g.x.CL = g.WL*cfg.g*sin(gam)/dynP(U);
    g.x.spiral = abs(e.SpiralRate_rpm);
    G = [G, g]; %#ok<AGROW>
end

% ---- reversibility check: an empty tuning struct IS the untuned model -------
spU = buildSeedParams(seeds(1).bsp, cfg);  rhsU = seedRHS(spU);
fT  = applyTuning(seeds(1).bsp, cfg, struct());
rng(1);  dmax = 0;
for i = 1:20
    xs = [randn(3,1); randn(4,1); 2*randn(3,1); 50*randn(3,1)];
    dmax = max(dmax, max(abs(fT(0, xs) - rhsU(0, xs, spU))));
end
fprintf('reversibility check: max |tuned(empty) - untuned| over 20 random states = %g\n', dmax);
assert(dmax == 0, 'The empty tuning layer does not reproduce the untuned model.');

% ---- runs -------------------------------------------------------------------
[CC, SS, RR] = ndgrid(1:nC, 1:nS, 1:2);  n = numel(CC);
out = cell(1, n);
bspAll = {seeds.bsp};  Tall = C(:, 2);
parfor j = 1:n
    out{j} = oneRun(bspAll{SS(j)}, cfg, Tall{CC(j)}, RR(j), G(SS(j)), dropH, tCap); %#ok<PFBNS>
end
out = [out{:}];
for j = 1:n; out(j).cfg = CC(j); out(j).seed = SS(j); out(j).rel = RR(j); end
save(fullfile(outDir, sprintf('screen_%s.mat', tag)), 'out', 'C', 'G', 'cfg', 'seedNums');

% ---- table: medians over seeds; measured medians on the first row -----------
md = @(v) median(v(~isnan(v)));
X = [G.x];
fprintf('\n%d seeds %s, drop %g m.  FLAT release vs yaw drop | PITCH release vs pitch drop\n', nS, mat2str(seedNums), dropH);
fprintf('%-18s | %5s %5s %5s %5s %5s | %5s %5s %5s %5s %6s | %5s\n', 'config', 'CDpl', 'lam', 'sense', 'tumb', 'nRot', ...
        'nTumb', 'S', 'CL', 'CD', 'spiral', 'score');
fprintf('%-18s | %5.2f %5.2f %5s %5.2f %5s | %5s %5.2f %5.2f %5.2f %6.0f | %5s\n', 'MEASURED', md([X.CDpl]), md([X.lam]), '', ...
        md([X.tumbFlat]), '', '', md([X.S]), md([X.CL]), md([X.CD]), md([X.spiral]), '');
summary = struct([]);
for c = 1:nC
    a = out([out.cfg] == c & [out.rel] == 1);  b = out([out.cfg] == c & [out.rel] == 2);
    gs = G([a.seed]);  xa = [gs.x];
    sense = mean([a.yawSgn] == [xa.yawSgn] | isnan([a.yawSgn]));
    rot  = ~isnan([a.CDpl]);                    % flat releases still (partly) a rotor at the end
    tumb = [b.tumbFrac] > 0.5;                  % pitch releases that tumble
    q.name = C{c,1};
    q.CDpl = md([a.CDpl]);  q.lam = md([a.lam]);  q.sense = sense;  q.tumbFlat = md([a.tumbFrac]);  q.nRot = nnz(rot);
    q.nTumb = nnz(tumb);    q.S = md([b(tumb).S]);  q.CL = md([b(tumb).CL]);  q.CD = md([b(tumb).CD]);  q.spiral = md(abs([b(tumb).spiral]));
    % score: mean |log(sim/measured)| over the five ratio targets; a missing state
    % (no rotor / no tumbling) counts as a factor-of-3 miss
    tgt = [md([X.CDpl]), md([X.lam]), md([X.S]), md([X.CL]), md([X.CD])];
    sim = [q.CDpl, q.lam, q.S, q.CL, q.CD];
    lr = abs(log(sim./tgt));  lr(isnan(lr) | isinf(lr)) = log(3);
    q.score = mean(lr);
    summary = [summary, q]; %#ok<AGROW>
    fprintf('%-18s | %5.2f %5.2f %5.2f %5.2f %3d/%d | %3d/%d %5.2f %5.2f %5.2f %6.0f | %5.2f\n', q.name, q.CDpl, q.lam, q.sense, ...
            q.tumbFlat, q.nRot, nS, q.nTumb, nS, q.S, q.CL, q.CD, q.spiral, q.score);
end
save(fullfile(outDir, sprintf('screen_%s.mat', tag)), 'summary', '-append');
fprintf(['\nCDpl = W/(planform area)/(0.5 rho Vd^2); lam = tip speed / descent; sense = share with the measured spin direction;\n' ...
         'tumb = share of the flat drop spent tumbling; nRot = flat releases with a rotor phase in the end window;\n' ...
         'nTumb = pitch releases that tumble for over half the drop; S = w c/2U; score = mean |log ratio| (0 is perfect).\n']);


% ===========================================================================
function r = oneRun(bsp, cfg, T, rel, g, dropH, tCap)
    r = struct('CDpl', NaN, 'lam', NaN, 'yawSgn', NaN, 'tumbFrac', NaN, 'S', NaN, 'CL', NaN, 'CD', NaN, ...
               'spiral', NaN, 'Vd', NaN, 'tFall', NaN, 'cfg', 0, 'seed', 0, 'rel', 0);
    try
        f = applyTuning(bsp, cfg, T);
        if rel == 1; q0 = [1;0;0;0]; w0 = [0;0;0];
        else;        q0 = axisAngleToQuat([0;0;1], deg2rad(135)); w0 = [0;0;2]; end
        x0  = [0; dropH; 0; q0(:); zeros(3,1); w0];
        opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'Events', @ground);
        sol = ode45(f, [0 tCap], x0, opt);
        dt = 0.002;  t = (0:dt:sol.x(end)).';  x = deval(sol, t).';  n = numel(t);
        if n < 400; return; end
        ang = zeros(n,1);  head = zeros(n,1);
        for i = 1:n
            R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));
            ang(i)  = atan2(R(2,1), R(2,2));        % "up" about the span axis
            head(i) = atan2(R(3,3), R(1,3));        % span-axis heading, + = counter-clockwise from below
                                                    % (sign fixed after the first screen, where the
                                                    %  baseline disagreed with the drops for 8/8 seeds
                                                    %  against 96% agreement through computeRateMetrics)
        end
        turns = unwrap(ang)/(2*pi);  hd = unwrap(head)/(2*pi);
        w = round(0.1/dt);  ii = (1+w:n-w).';
        pitchRpm = zeros(n,1);  yawRpm = zeros(n,1);
        pitchRpm(ii) = (turns(ii+w) - turns(ii-w))/(2*w*dt)*60;
        yawRpm(ii)   = (hd(ii+w)    - hd(ii-w))/(2*w*dt)*60;
        tumbling = abs(pitchRpm) > 300 & abs(pitchRpm) > 2*abs(yawRpm);
        valid = false(n,1);  valid(ii) = true;
        r.tumbFrac = mean(tumbling(valid));
        r.tFall = t(end);
        e  = valid & t >= prctile(t, 75);               % end window, as the drops use
        Vd = -x(:,9);  Vh = hypot(x(:,8), x(:,10));
        r.Vd = median(Vd(e));
        qd = @(V) 0.5*cfg.rhoFluid*V.^2;
        er = e & ~tumbling;                              % rotor part of the end window
        if nnz(er) > 0.2*nnz(e)
            Vr = median(Vd(er));
            r.CDpl   = g.WL*cfg.g/qd(Vr);
            r.lam    = abs(median(yawRpm(er)))*2*pi/60*(g.span/2)/Vr;
            r.yawSgn = sign(median(yawRpm(er)));
        end
        et = e & tumbling;                               % tumbling part of the end window
        if nnz(et) > 0.2*nnz(e)
            V = median(Vd(et));  H = median(Vh(et));  U = hypot(V, H);  gam = atan2(H, V);
            r.S  = median(abs(pitchRpm(et)))*2*pi/60*g.chord/(2*U);
            r.CD = g.WL*cfg.g*cos(gam)/qd(U);   r.CL = g.WL*cfg.g*sin(gam)/qd(U);
            r.spiral = median(yawRpm(et));
        end
    catch err
        warning('runScreen:runFailed', '%s', err.message);
    end
end

function [v, term, dir] = ground(~, x)
    v = x(2);  term = 1;  dir = -1;
end
