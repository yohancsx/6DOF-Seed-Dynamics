% RUNTWISTTRANSITION  Does a flat (unbent), twisted rectangular seed with a realistic
% inertia go rotor -> coning -> tumbling?
%
% SEED  A rectangle with the measured seeds' median size, mass and inertia
%       (realSeedMedians.m): span 49.2 mm, chord 13.9 mm, 371 mg, and
%       I = diag(1.49e-8, 1.77e-8, 3.88e-9) kg m^2 about (chord, normal, span).
%       The CoM is at the geometric centre. The builder's point-mass nut model is
%       used only to make the strips; its mass and inertia are then REPLACED by the
%       values above, so the kernel's own inertia is represented.
% TWIST Linear and anti-symmetric (a propeller), tip value twistDeg. No curvature.
% RELEASES
%   'flat'   level, from rest, tilted tiltDeg about the span AND about the chord
%            (an exactly level, exactly symmetric seed can never start to cone);
%   'pitch'  135 deg about the span with 2 rad/s about the span (the tumbling drop).
% PHYSICS builder defaults (Kirchhoff added mass, residual Munk, edge drag, no LEV).
%
% Outputs (this folder): twist_transition.mat, one PNG per release, and a printed table.
% Body axes: x = chord, y = normal, z = span. World Y is up.

here = fileparts(mfilename('fullpath'));  outDir = here;
while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
addpath(here);  P = seedPaths(here);

% ---- seed -----------------------------------------------------------------
S.span = 0.0492;  S.chord = 0.0139;  S.thick = 0.0005;
S.M    = 371.1e-6;
S.I    = diag([1.49e-8, 1.77e-8, 3.88e-9]);
S.numStrips = 20;
cfg = struct('rhoFluid', 1.225, 'g', 9.81);
if exist('physLabel', 'var') ~= 1; physLabel = 'default'; end
if exist('cfgExtra', 'var') == 1
    fn = fieldnames(cfgExtra);
    for i = 1:numel(fn); cfg.(fn{i}) = cfgExtra.(fn{i}); end
end

% ---- cases ----------------------------------------------------------------
twistList = [2 4 7 10 15];                 % tip twist (deg); total range is twice this
cases = struct('release', {}, 'twistDeg', {}, 'tiltDeg', {});
for tw = twistList
    cases(end+1) = struct('release', 'flat',  'twistDeg', tw, 'tiltDeg', 2);  %#ok<SAGROW>
    cases(end+1) = struct('release', 'flat',  'twistDeg', tw, 'tiltDeg', 10); %#ok<SAGROW>
    cases(end+1) = struct('release', 'pitch', 'twistDeg', tw, 'tiltDeg', 0);  %#ok<SAGROW>
end
tEnd = 10;  dropMax = 25;                  % stop at 10 s or 25 m of fall

res = cell(1, numel(cases));
parfor k = 1:numel(cases)
    res{k} = runOne(cases(k), S, cfg, tEnd, dropMax);
end
res = [res{:}];
save(fullfile(outDir, sprintf('twist_transition_%s.mat', physLabel)), 'res', 'S', 'cfg', 'cases');

% ---- table ----------------------------------------------------------------
fprintf('\nPHYSICS: %s\n', physLabel);
fprintf(['%-6s %5s %5s | %6s %6s %6s %6s | %7s %7s %6s | %6s %6s | %s\n'], 'rel', 'twist', 'tilt', ...
    'spinPk', 'lamPk', 'VdRot', 'CDrot', 'tTumb', 'zTumb', 'coneAt', 'S_end', 'Vd_end', 'outcome');
for k = 1:numel(res)
    r = res(k);
    fprintf('%-6s %5.0f %5.0f | %6.0f %6.2f %6.2f %6.2f | %7.2f %7.1f %6.1f | %6.2f %6.2f | %s\n', ...
        r.release, r.twistDeg, r.tiltDeg, r.spinPeakRpm, r.lamPeak, r.VdRotor, r.CDrotor, ...
        r.tTumble, r.zTumble, r.coneBeforeTumble, r.S_end, r.Vd_end, r.outcome);
end

% ---- figures --------------------------------------------------------------
for rel = ["flat2", "flat10", "pitch"]
    switch rel
        case "flat2",  m = strcmp({res.release}, 'flat')  & [res.tiltDeg] == 2;
        case "flat10", m = strcmp({res.release}, 'flat')  & [res.tiltDeg] == 10;
        case "pitch",  m = strcmp({res.release}, 'pitch');
    end
    rr = res(m);  col = turbo(numel(rr) + 1);
    f = figure('Visible', 'off', 'Position', [50 50 1300 900]);
    tl = tiledlayout(f, 3, 2, 'TileSpacing', 'compact');
    names = {'spin about normal (rpm)', 'rate about span (rpm)', 'cone angle: normal from vertical (deg)', ...
             'descent speed (m/s)', 'horizontal distance from release (m)', 'whole turns about span'};
    for p = 1:6
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
        for i = 1:numel(rr)
            r = rr(i);
            switch p
                case 1, y = r.wn * 60/(2*pi);
                case 2, y = r.ws * 60/(2*pi);
                case 3, y = r.cone;
                case 4, y = r.Vd;
                case 5, y = r.rH;
                case 6, y = r.spanTurns;
            end
            plot(ax, r.t, y, 'Color', col(i,:), 'DisplayName', sprintf('tip twist %g deg', r.twistDeg));
        end
        ylabel(ax, names{p}); xlabel(ax, 't (s)');
        if p == 1; legend(ax, 'Location', 'best'); end
    end
    title(tl, sprintf('Flat twisted rectangle, real-seed median inertia. Release: %s. Physics: %s', rel, physLabel), 'Interpreter', 'none');
    exportgraphics(f, fullfile(outDir, sprintf('twist_transition_%s_%s.png', rel, physLabel)), 'Resolution', 110);
    close(f);
end
fprintf('\nwrote outputs to %s\n', outDir);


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
    k = deg2rad(c.twistDeg)/hs;
    bsp.twist         = @(z) k .* z;         % anti-symmetric
    sp = buildSeedParams(bsp, cfg);
    sp.massParams.M_total   = S.M;           % measured-seed median mass and inertia
    sp.massParams.com_t     = [0; 0; 0];
    sp.massParams.I_G_t     = S.I;
    sp.massParams.I_G_dot_t = zeros(3);

    switch c.release
        case 'flat'
            a  = deg2rad(c.tiltDeg);
            q0 = quatMultiply(axisAngleToQuat([0;0;1], a), axisAngleToQuat([1;0;0], a));
            w0 = [0; 0; 0];
        case 'pitch'
            q0 = axisAngleToQuat([0;0;1], deg2rad(135));
            w0 = [0; 0; 2];
    end
    x0  = [zeros(3,1); q0(:); zeros(3,1); w0];
    rhs = seedRHS(sp);
    opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'Events', @(t,x) stopAt(t, x, dropMax));
    [t, x] = ode45(@(t,x) rhs(t, x, sp), 0:0.002:tEnd, x0, opt);

    n = numel(t);  cone = zeros(n,1);  ang = zeros(n,1);
    for i = 1:n
        R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));
        cone(i) = acosd(min(1, abs(R(2,2))));               % plate normal from vertical
        ang(i)  = atan2(R(2,1), R(2,2));                    % "up" about the span axis
    end
    spanTurns = (unwrap(ang) - ang(1))/(2*pi);
    Vd = -x(:,9);  Vh = hypot(x(:,8), x(:,10));  wn = x(:,12);  ws = x(:,13);

    r = c;
    r.t = t; r.cone = cone; r.spanTurns = spanTurns; r.Vd = Vd; r.Vh = Vh; r.wn = wn; r.ws = ws;
    r.wc = x(:,11); r.rH = hypot(x(:,1), x(:,3)); r.z = -x(:,2);

    % first whole turn about the span, counted from the release attitude
    iT = find(abs(spanTurns - spanTurns(1)) >= 1, 1);
    if isempty(iT); r.tTumble = NaN; r.zTumble = NaN; else; r.tTumble = t(iT); r.zTumble = r.z(iT); end
    pre = true(n,1);  if ~isempty(iT); pre = t < t(iT) - 0.3; end
    pre = pre & t > 0.3;
    [r.spinPeakRpm, iP] = max(abs(wn(pre)) * 60/(2*pi));
    if isempty(iP); r.spinPeakRpm = NaN; r.lamPeak = NaN; r.VdRotor = NaN; r.CDrotor = NaN; r.coneBeforeTumble = NaN;
    else
        ip = find(pre);  ip = ip(iP);
        r.lamPeak = abs(wn(ip))*hs/Vd(ip);
        r.VdRotor = median(Vd(pre & t > 0.5*max(t(pre))));
        r.CDrotor = S.M*cfg.g/(S.span*S.chord) / (0.5*cfg.rhoFluid*r.VdRotor^2);
        w = pre & t > max(t(pre)) - 0.3;
        r.coneBeforeTumble = median(cone(w));
    end
    % end state: last 25% of the run
    e = t > 0.75*t(end);
    U = hypot(median(Vd(e)), median(Vh(e)));
    rateEnd = abs(spanTurns(end) - spanTurns(find(e,1)))*2*pi / (t(end) - t(find(e,1)));
    r.S_end  = rateEnd*S.chord/(2*U);
    r.Vd_end = median(Vd(e));
    turnsEnd = abs(spanTurns(end) - spanTurns(find(e,1)));
    spinEnd  = median(abs(wn(e)))*60/(2*pi);
    if turnsEnd >= 2 && rateEnd > 3*median(abs(wn(e)))
        r.outcome = sprintf('TUMBLING (%.0f rpm about span, spin %.0f rpm)', rateEnd*60/(2*pi), spinEnd);
    elseif turnsEnd >= 2
        r.outcome = sprintf('mixed: %.0f rpm about span with spin %.0f rpm', rateEnd*60/(2*pi), spinEnd);
    else
        r.outcome = sprintf('ROTOR (spin %.0f rpm, cone %.0f deg, %.1f turns about span)', spinEnd, median(cone(e)), turnsEnd);
    end
end

function [v, term, dir] = stopAt(~, x, dropMax)
    v = x(2) + dropMax;  term = 1;  dir = -1;
end
