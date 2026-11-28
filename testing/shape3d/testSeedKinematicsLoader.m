function res = testSeedKinematicsLoader()
% TESTSEEDKINEMATICSLOADER  The measured-drop import (loadSeedKinematics) and the
%   shared position-only metrics (computePathMetrics) used to compare simulation with
%   the real drops (runRealSeedSet3D, suite stage G).
%
% CASES
%   K1  Import: 29 seeds x 2 drops (1 = pitch, 2 = yaw); the uniform 59.94 fps camera
%       grid from the first to the last accepted point; z up (every drop falls);
%       .partial = the file's 'short' drops.
%   K2  Resampling: at accepted samples the grid holds the raw points exactly; only
%       the gaps are filled.
%   K3  The file's own descent / drift / horizontal-speed / glide / end-window numbers
%       are reproduced EXACTLY from the raw points by computeDropMetrics -- the port
%       of the file's definitions (alignToGravity / collateKinematics: middle window
%       prctile 25-75 of the accepted times, end window >= prctile 75, local quadratic
%       velocity) that the MODEL is measured with in stage G.
%   K4  The high-speed rates carried through unchanged (pitch / yaw / spiral rate,
%       bands, tumble fraction) against the file's dropTable.
%   T2  Synthetic helix + drift + tracking noise at the drops' own median 1-sigma:
%       descent speed, drift, helix radius, period and sense recovered.
%   T3  Synthetic glide (50 deg) with noise: glide angle recovered, class 'glide'.
%   T4  Synthetic straight descent with noise: no helix is claimed.
%   T5  Camera sampling: a simulated real-seed drop measured from its dense output and
%       from 59.94 fps samples gives the same metrics.
% Skipped with a WARN if the kinematics file is absent.
%
% OUTPUT
%   res : struct array (.name, .pass, .detail).

    here = fileparts(mfilename('fullpath'));
    while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
    addpath(here);  Pth = seedPaths(here);
    res = struct('name', {}, 'pass', {}, 'detail', {});
    if ~isfile(Pth.seedKinematics)
        res = item('seed kinematics loader', true, ['WARN skipped: ' Pth.seedKinematics ' not found']);
        report(res);  return
    end

    % ============================== K1 / K2 ======================================
    D = loadSeedKinematics(Pth.seedKinematics);
    ok = numel(D) == 58 && all(ismember([D.drop], [1 2])) && all([D([D.drop]==1).dropType] == "pitch") ...
         && all([D([D.drop]==2).dropType] == "yaw");
    maxStep = 0;  minFall = Inf;  eRaw = 0;  fillFrac = 0;
    for i = 1:numel(D)
        d = D(i);
        maxStep = max(maxStep, max(abs(diff(d.t) * d.fps - 1)));
        minFall = min(minFall, d.fallen);
        r = d.raw;  a = r.accepted(:) & all(isfinite(r.XYZ), 2);
        [tf, loc] = ismember(d.t(d.accepted), r.t(a));
        pa = r.XYZ(a, :);
        eRaw = max([eRaw, ~all(tf), max(max(abs(d.pos(d.accepted,:) - pa(loc,:))))]);
        fillFrac = max(fillFrac, mean(~d.accepted));
    end
    shortIds = [D(contains([D.flags], "short")).id];
    ok = ok && isequal([D([D.partial]).id], shortIds);
    res(end+1) = item('K1 import: 58 drops, 59.94 fps grid, z up', ok && maxStep < 1e-6 && minFall > 0.5, sprintf( ...
        '%d drops (%d pitch, %d yaw); grid step error %.1e; fallen >= %.2f m; partial = short: %s', numel(D), ...
        nnz([D.drop]==1), nnz([D.drop]==2), maxStep, minFall, strjoin(shortIds, ' ')));
    res(end+1) = item('K2 resampling keeps accepted points exactly', eRaw == 0, ...
        sprintf('max |grid - raw| at accepted samples %.1e m; filled (gap) fraction <= %.2f', eRaw, fillFrac));

    % ============================== K3 ===========================================
    E = zeros(numel(D), 6);
    for i = 1:numel(D)
        r = D(i).raw;   s = D(i).stored;
        dm = computeDropMetrics(r.t, r.XYZ, r.accepted);     % the port the model is measured with
        E(i,:) = abs([dm.descentMid - s.descentSpeedMid, dm.descentEnd - s.descentSpeedEnd, ...
                      dm.driftEnd - s.horizDriftEnd, dm.horizEnd - s.horizSpeedEnd, ...
                      dm.glideEnd - s.glideAngleEnd, max(abs(dm.endZ - s.endWindowZ))]);
    end
    res(end+1) = item('K3 file''s descent/glide reproduced exactly', max(E(:)) < 1e-12, sprintf( ...
        'max |err|: VdMid %.1e  VdEnd %.1e  drift %.1e  horizSpeed %.1e  glide %.1e  endZ %.1e', max(E)));

    % ============================== K4 ===========================================
    S = load(Pth.seedKinematics, 'dropTable');   T = S.dropTable;
    eR = 0;
    for i = 1:numel(D)
        r = T(T.Seed == D(i).seedNum & T.Drop == D(i).drop, :);   q = D(i).rates;
        a = [q.pitchRpm q.pitchP25 q.pitchP75 q.yawRpm q.yawP25 q.yawP75 q.spiralRpm q.tumbleFrac];
        b = [r.hs_pitchRate_rpm r.hs_pitchP25 r.hs_pitchP75 r.hs_yawRate_rpm r.hs_yawP25 r.hs_yawP75 ...
             r.hs_spiralRate_rpm r.hs_tumbleFrac];
        same = (isnan(a) & isnan(b)) | a == b;
        eR = eR + nnz(~same);
    end
    pr = [D.rates];
    res(end+1) = item('K4 high-speed rates carried unchanged', eR == 0, sprintf( ...
        '%d mismatches; pitch %d-%d rpm (%d drops), yaw %+d..%+d rpm (%d drops), spiral %+.0f..%+.0f rpm', eR, ...
        round(min([pr.pitchRpm])), round(max([pr.pitchRpm])), nnz(isfinite([pr.pitchRpm])), ...
        round(min([pr.yawRpm])), round(max([pr.yawRpm])), nnz(isfinite([pr.yawRpm])), ...
        min([pr.spiralRpm]), max([pr.spiralRpm])));

    % ============================== T2 / T3 / T4 =================================
    noise = median(arrayfun(@(d) d.stored.medSigma, D));
    rng(41);  fps = D(1).fps;  t = (0:1/fps:4).';
    Vd = 2.1;  R = 0.25;  Tp = 1.2;  drift = 0.2;  w = 2*pi/Tp;
    pos = [drift*t + R*cos(w*t), R*sin(w*t), 10 - Vd*t] + noise*randn(numel(t), 3);
    p = computePathMetrics(t, pos, struct('window', [1.5, 8]));
    h = p.helix;
    e2 = [abs(p.descentSpeed/Vd - 1), abs(p.driftSpeed/drift - 1), abs(h.radius/R - 1), abs(h.period/Tp - 1)];
    res(end+1) = item('T2 synthetic helix recovered', all(e2 < [0.02 0.15 0.15 0.10]) && h.turns > 0 && ...
        p.pathClass == "helix", sprintf('noise %.3f m; rel err Vd %.3f, drift %.3f, R %.3f, period %.3f; turns %+.2f; %s', ...
        noise, e2, h.turns, p.pathClass));

    gl = 50;  vh = Vd*tand(gl);
    pos = [vh*t, zeros(size(t)), 10 - Vd*t] + noise*randn(numel(t), 3);
    p = computePathMetrics(t, pos, struct('window', [1.5, 8]));
    res(end+1) = item('T3 synthetic glide recovered', abs(p.glideDeg - gl) < 2 && p.pathClass == "glide", ...
        sprintf('glide %.1f deg (true %d), class %s', p.glideDeg, gl, p.pathClass));

    pos = [zeros(numel(t), 2), 10 - Vd*t] + noise*randn(numel(t), 3);
    p = computePathMetrics(t, pos, struct('window', [1.5, 8]));
    res(end+1) = item('T4 straight descent: no helix claimed', ~p.helix.valid && p.pathClass ~= "helix", ...
        sprintf('class %s, helix rms %.3f m, explained %.2f', p.pathClass, p.helix.rms, p.helix.explained));

    % ============================== T5 ===========================================
    try
        s  = loadRealSeeds(Pth.seedMassShape, struct('seeds', 10));
        sp = buildSeedParams(s.bsp, struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true));
        x0 = [0; 6; 0; axisAngleToQuat([0;0;1], deg2rad(135)); zeros(6,1)];
        opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'Events', @ground);
        [ts, xs] = ode45(@(tt,xx) seed6DOFODE3D(tt,xx,sp), [0 20], x0, opt);
        toLab = @(X) [X(:,1), -X(:,3), X(:,2)];
        tD = (0:1/600:ts(end)).';   t6 = (0:1/fps:ts(end)).';
        pD = computePathMetrics(tD, toLab(interp1(ts, xs(:,1:3), tD)), struct('window', [1.5, 5.5]));
        p6 = computePathMetrics(t6, toLab(interp1(ts, xs(:,1:3), t6)), struct('window', [1.5, 5.5]));
        e5 = [abs(p6.descentSpeed/pD.descentSpeed - 1), abs(p6.glideDeg - pD.glideDeg), ...
              abs(p6.helix.rms/pD.helix.rms - 1)];
        res(end+1) = item('T5 camera sampling = dense output', all(e5 < [0.01 1 0.05]), sprintf( ...
            'Vd rel %.1e, glide %.2f deg, helix rms rel %.3f (seed 10, 135 deg release)', e5));
    catch err
        res(end+1) = item('T5 camera sampling = dense output', false, err.message);
    end

    report(res);
end

function q = prc(x, p)
% MATLAB's prctile (default method), without the Statistics Toolbox: sorted data at
% plotting positions 100*((1:n)-0.5)/n, linear in between, clamped at the ends.
    x = sort(x(:));  n = numel(x);  pos = 100*((1:n).' - 0.5)/n;
    if p <= pos(1); q = x(1); elseif p >= pos(end); q = x(end); else; q = interp1(pos, x, p); end
end
function [value, isterminal, direction] = ground(~, x)
    value = x(2);  isterminal = 1;  direction = -1;
end
function report(res)
    for k = 1:numel(res)
        if ~res(k).pass; tag = 'FAIL'; elseif startsWith(res(k).detail, 'WARN'); tag = 'WARN'; else; tag = 'PASS'; end
        fprintf('  %-44s %s  %s\n', res(k).name, tag, res(k).detail);
    end
end
function r = item(name, pass, detail)
    r = struct('name', name, 'pass', logical(pass), 'detail', char(detail));
end
