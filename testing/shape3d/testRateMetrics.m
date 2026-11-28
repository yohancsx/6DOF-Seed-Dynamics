function res = testRateMetrics()
% TESTRATEMETRICS  computeRateMetrics (the high-speed camera emulated on a simulated
%   attitude) and computeDropMetrics (the trajectory definitions) on motions with
%   known answers.
%
% CASES (world Y up; the seed starts with body x = chord along X, body y = normal
% up, body z = span along Z)
%   H1  Pure tumble about the horizontal span at 1500 rpm: pitch = 1500 rpm, no yaw,
%       tumbling throughout.
%   H2  Flat spin about the vertical at +600 rpm counter-clockwise SEEN FROM ABOVE:
%       no pitch, yaw = -600 rpm (the data's sign: + = CCW seen from below).
%   H3  Tumble at 1800 rpm while the tumbling plane turns at 30 rpm CCW from above:
%       pitch = 1800 rpm, spiral = -30 rpm.
%   H4  A yaw drop that spins for 1 s, then tumbles for 1 s: tumble fraction ~0.5,
%       yaw from the spinning part only.
%   D1  computeDropMetrics on a synthetic glide sampled at 59.94 fps: descent (mid and
%       end), drift and glide recovered; and the local velocity fit returns the true
%       horizontal speed.
%
% OUTPUT
%   res : struct array (.name, .pass, .detail).

    here = fileparts(mfilename('fullpath'));
    while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
    addpath(here);  seedPaths(here);
    res = struct('name', {}, 'pass', {}, 'detail', {});
    fs = 1000;  t = (0:1/fs:2).';  rpm = @(w) w*60/(2*pi);

    % H1
    w = 2*pi*25;   q = quatSeries(t, @(tt) axisAngleToQuat([0;0;1], w*tt));
    r = computeRateMetrics(t, q);
    res(end+1) = item('H1 tumble: pitch rate', abs(r.pitchRpm/1500 - 1) < 0.01 && r.tumbleFrac > 0.95 && ...
        (isnan(r.yawRpm) || abs(r.yawRpm) < 5), sprintf('pitch %.1f rpm (1500), yaw %.1f, tumbling %.2f', ...
        r.pitchRpm, r.yawRpm, r.tumbleFrac));

    % H2
    W = 2*pi*10;   q = quatSeries(t, @(tt) axisAngleToQuat([0;1;0], W*tt));
    r = computeRateMetrics(t, q);
    res(end+1) = item('H2 flat spin: yaw rate and sign', isnan(r.pitchRpm) && abs(r.yawRpm/(-600) - 1) < 0.01 && ...
        r.tumbleFrac == 0, sprintf('yaw %.1f rpm (expect -600: CCW from above), pitch %s, tumbling %.2f', ...
        r.yawRpm, num2str(r.pitchRpm), r.tumbleFrac));

    % H3
    w = 2*pi*30;   Ws = 2*pi*0.5;
    q = quatSeries(t, @(tt) quatMultiply(axisAngleToQuat([0;1;0], Ws*tt), axisAngleToQuat([0;0;1], w*tt)));
    r = computeRateMetrics(t, q);
    res(end+1) = item('H3 tumble + turning plane: spiral', abs(r.pitchRpm/1800 - 1) < 0.01 && ...
        abs(r.spiralRpm/(-30) - 1) < 0.05, sprintf('pitch %.1f rpm (1800), spiral %.2f rpm (-30)', r.pitchRpm, r.spiralRpm));

    % H4
    W = 2*pi*8;  w = 2*pi*25;
    f = @(tt) ifelse(tt < 1, axisAngleToQuat([0;1;0], W*tt), ...
          quatMultiply(axisAngleToQuat([0;1;0], W*1), axisAngleToQuat([0;0;1], w*(tt - 1))));
    q = quatSeries(t, f);
    r = computeRateMetrics(t, q);
    res(end+1) = item('H4 mixed yaw drop: tumble fraction', abs(r.tumbleFrac - 0.5) < 0.1 && ...
        abs(r.yawRpm/(-rpm(W)) - 1) < 0.02, sprintf('tumbling %.2f (~0.5), yaw %.1f rpm (%.1f)', ...
        r.tumbleFrac, r.yawRpm, -rpm(W)));

    % D1
    fp = 59.94;  tt = (0:1/fp:4).';  Vd = 2.0;  vh = 0.6;
    P = [vh*tt, 0.2*vh*tt, 10 - Vd*tt - 0.5*exp(-3*tt)];          % settles to Vd
    dm = computeDropMetrics(tt, P, true(size(tt)));
    e = [abs(dm.descentEnd/Vd - 1), abs(dm.driftEnd/hypot(vh, 0.2*vh) - 1), ...
         abs(dm.glideEnd - atan2d(hypot(vh, 0.2*vh), Vd)), abs(dm.horizEnd/hypot(vh, 0.2*vh) - 1)];
    res(end+1) = item('D1 drop metrics on a known glide', all(e < [1e-3 1e-9 0.05 1e-9]), sprintf( ...
        'rel err descentEnd %.1e, drift %.1e;  glide err %.2e deg;  horizEnd rel %.1e;  descentMid %.3f (transient)', ...
        e, dm.descentMid));

    for k = 1:numel(res)
        tag = 'PASS';  if ~res(k).pass; tag = 'FAIL'; end
        fprintf('  %-40s %s  %s\n', res(k).name, tag, res(k).detail);
    end
end

function q = quatSeries(t, f)
    q = zeros(numel(t), 4);
    for i = 1:numel(t); q(i,:) = f(t(i)).'; end
end
function v = ifelse(c, a, b)
    if c; v = a; else; v = b; end
end
function r = item(name, pass, detail)
    r = struct('name', name, 'pass', logical(pass), 'detail', char(detail));
end
