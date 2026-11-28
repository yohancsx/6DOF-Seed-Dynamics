% SWEEPPITCHTORQUE  How much extra pitching torque does the twisted flat seed need
% before the rotor gives way to sustained tumbling?
%
% KNOB  k in [0,1]: the fraction of each strip's in-section (2D) Munk moment that is
%       ADDED on top of the static centre-of-pressure torque.
%         k = 0  the model default  (addedMassMomentMode = 'residual')
%         k = 1  the phase-5 model  (addedMassMomentMode = 'full')
%       The state derivative is exactly affine in that term (it enters only the torque
%       right-hand side; the mass matrix is the same), so the blend is formed as
%           xdot(k) = (1-k)*xdot_residual + k*xdot_full
%       and no physics file is touched.
% SEED  as runTwistTransition.m: flat rectangle, real-seed median mass and inertia,
%       anti-symmetric twist.
% Outputs (this folder): pitch_torque_sweep.mat / .png and a printed table.

here = fileparts(mfilename('fullpath'));  outDir = here;
while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
addpath(here);  P = seedPaths(here);

S.span = 0.0492;  S.chord = 0.0139;  S.thick = 0.0005;
S.M    = 371.1e-6;
S.I    = diag([1.49e-8, 1.77e-8, 3.88e-9]);
S.numStrips = 20;
cfg = struct('rhoFluid', 1.225, 'g', 9.81);

if exist('kList', 'var') ~= 1;     kList = 0:0.1:1;   end
if exist('twistList', 'var') ~= 1; twistList = [4 10]; end
if exist('tag', 'var') ~= 1;       tag = 'coarse';    end
relList = {'flat', 'pitch'};
tEnd = 10;  dropMax = 25;

[KK, TT, RR] = ndgrid(1:numel(kList), 1:numel(twistList), 1:numel(relList));
n = numel(KK);  res = cell(1, n);
parfor j = 1:n
    c = struct('k', kList(KK(j)), 'twistDeg', twistList(TT(j)), 'release', relList{RR(j)}); %#ok<PFBNS>
    res{j} = runOne(c, S, cfg, tEnd, dropMax);
end
res = [res{:}];
save(fullfile(outDir, sprintf('pitch_torque_sweep_%s.mat', tag)), 'res', 'S', 'cfg', 'kList', 'twistList');

fprintf('\n%-6s %5s %5s | %7s %6s | %7s %7s %6s | %7s %6s %6s %7s | %s\n', 'rel', 'twist', 'k', ...
    'spinPk', 'lamPk', 'tOnset', 'zOnset', 'coneAt', 'tumbRpm', 'S_end', 'Vd_end', 'spiral', 'outcome');
[~, ord] = sortrows([RR(:), TT(:), KK(:)]);
for j = ord.'
    r = res(j);
    fprintf('%-6s %5.0f %5.2f | %7.0f %6.2f | %7.2f %7.1f %6.1f | %7.0f %6.2f %6.2f %7.0f | %s\n', r.release, r.twistDeg, r.k, ...
        r.spinPeakRpm, r.lamPeak, r.tOnset, r.zOnset, r.coneAtOnset, r.tumbleRpm, r.S_end, r.Vd_end, r.spiralRpm, r.outcome);
end

f = figure('Visible', 'off', 'Position', [50 50 1300 800]);
tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact');
flds = {'tumbleRpm', 'S_end', 'Vd_end', 'zOnset', 'spinPeakRpm', 'coneAtOnset'};
labs = {'end rate about span (rpm)', 'end \omega c / 2U', 'end descent speed (m/s)', ...
        'fall before sustained tumbling (m)', 'peak rotor spin before it (rpm)', 'cone angle just before it (deg)'};
sty = {'-o', '--s'};  col = lines(numel(twistList));
for p = 1:6
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
    for ir = 1:numel(relList)
        for it = 1:numel(twistList)
            m = strcmp({res.release}, relList{ir}) & [res.twistDeg] == twistList(it);
            rr = res(m);  [ks, o] = sort([rr.k]);  y = [rr.(flds{p})];
            plot(ax, ks, y(o), sty{ir}, 'Color', col(it,:), 'DisplayName', sprintf('%s, twist %g', relList{ir}, twistList(it)));
        end
    end
    xlabel(ax, 'k: fraction of the 2D Munk pitching moment added');  ylabel(ax, labs{p});
    if p == 1; legend(ax, 'Location', 'best'); end
end
title(tl, 'Flat twisted rectangle, real-seed median inertia: pitching-torque sweep');
exportgraphics(f, fullfile(outDir, sprintf('pitch_torque_sweep_%s.png', tag)), 'Resolution', 110);
close(f);


% ===========================================================================
function r = runOne(c, S, cfg, tEnd, dropMax)
    hs = S.span/2;  hc = S.chord/2;
    bsp.seedShape     = polyshape([-hs, hs, hs, -hs], [-hc, -hc, hc, hc]);
    bsp.seedDensity   = 0.1;                 % placeholder: mass is replaced below
    bsp.seedThickness = S.thick;
    bsp.numStrips     = S.numStrips;
    bsp.tSamples      = 0;
    bsp.nutMass_t     = 1e-4;
    bsp.nutPos_t      = [0; 0; 0];
    kt = deg2rad(c.twistDeg)/hs;
    bsp.twist         = @(z) kt .* z;
    sp = buildSeedParams(bsp, cfg);
    sp.massParams.M_total   = S.M;
    sp.massParams.com_t     = [0; 0; 0];
    sp.massParams.I_G_t     = S.I;
    sp.massParams.I_G_dot_t = zeros(3);
    spR = sp;  spR.addedMassMomentMode = 'residual';
    spF = sp;  spF.addedMassMomentMode = 'full';
    rhs = seedRHS(sp);
    k = c.k;
    if k == 0,     f = @(t,x) rhs(t, x, spR);
    elseif k == 1, f = @(t,x) rhs(t, x, spF);
    else,          f = @(t,x) (1-k)*rhs(t, x, spR) + k*rhs(t, x, spF);
    end

    switch c.release
        case 'flat'
            a  = deg2rad(2);
            q0 = quatMultiply(axisAngleToQuat([0;0;1], a), axisAngleToQuat([1;0;0], a));
            w0 = [0; 0; 0];
        case 'pitch'
            q0 = axisAngleToQuat([0;0;1], deg2rad(135));
            w0 = [0; 0; 2];
    end
    x0  = [zeros(3,1); q0(:); zeros(3,1); w0];
    opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'Events', @(t,x) stopAt(t, x, dropMax));
    [t, x] = ode45(f, 0:0.002:tEnd, x0, opt);

    n = numel(t);  cone = zeros(n,1);  ang = zeros(n,1);  head = zeros(n,1);
    for i = 1:n
        R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));
        cone(i) = acosd(min(1, abs(R(2,2))));
        ang(i)  = atan2(R(2,1), R(2,2));
        head(i) = atan2(R(3,3), R(1,3));                    % heading of the span axis
    end
    turns = (unwrap(ang) - ang(1))/(2*pi);
    Vd = -x(:,9);  Vh = hypot(x(:,8), x(:,10));  wn = x(:,12);  z = -x(:,2);

    r = c;
    % SUSTAINED tumbling onset: the last time the turn count was within one turn of
    % where it started, provided at least 5 more turns follow in one direction.
    r.tOnset = NaN; r.zOnset = NaN; r.coneAtOnset = NaN;
    sustained = abs(turns(end)) >= 6;
    if sustained
        iO = find(abs(turns) < 1, 1, 'last');
        r.tOnset = t(iO);  r.zOnset = z(iO);
        w = t > t(iO) - 0.4 & t <= t(iO) - 0.1;
        if any(w); r.coneAtOnset = median(cone(w)); end
        pre = t > 0.2 & t < t(iO) - 0.1;
    else
        pre = t > 0.2;
    end
    r.spinPeakRpm = NaN; r.lamPeak = NaN;
    if any(pre)
        ip = find(pre);  [pk, iP] = max(abs(wn(pre)));  ip = ip(iP);
        r.spinPeakRpm = pk*60/(2*pi);  r.lamPeak = pk*hs/Vd(ip);
    end
    e  = t > 0.75*t(end);  i0 = find(e, 1);
    U  = hypot(median(Vd(e)), median(Vh(e)));
    rate = abs(turns(end) - turns(i0))*2*pi/(t(end) - t(i0));
    r.tumbleRpm = rate*60/(2*pi);
    r.S_end  = rate*S.chord/(2*U);
    r.Vd_end = median(Vd(e));
    hu = unwrap(head);
    r.spiralRpm = (hu(end) - hu(i0))/(t(end) - t(i0))*60/(2*pi);
    spinEnd = median(abs(wn(e)))*60/(2*pi);
    if sustained && rate > 3*median(abs(wn(e)))
        r.outcome = 'TUMBLING';
    elseif abs(turns(end) - turns(i0)) >= 2
        r.outcome = sprintf('mixed (spin %.0f rpm)', spinEnd);
    else
        r.outcome = sprintf('rotor (spin %.0f rpm, cone %.0f deg)', spinEnd, median(cone(e)));
        r.spiralRpm = NaN;
    end
end

function [v, term, dir] = stopAt(~, x, dropMax)
    v = x(2) + dropMax;  term = 1;  dir = -1;
end
