function res = testKinematicMode()
% TESTKINEMATICMODE  classifyKinematicMode on measured-quantity inputs with known
%   answers, plus one end-to-end check through computeRateMetrics.
%
% CASES
%   C1  Label table: pitch drops (tumbling / spiralling / wide orbit), yaw drops
%       (spinning tight / wide, mixed spin-and-tumble, none -> glide / parachute).
%   C2  End to end: a synthetic tumbling attitude through computeRateMetrics reads
%       as 'tumble'; a synthetic flat spin as 'autorotation' with the from-below sign.
%
% OUTPUT
%   res : struct array (.name, .pass, .detail).

    here = fileparts(mfilename('fullpath'));
    while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
    addpath(here);  seedPaths(here);
    res = struct('name', {}, 'pass', {}, 'detail', {});
    span = 0.05;
    base = struct('dropType', "yaw", 'pitchRpm', NaN, 'pitchFrac', 0, 'tumbleFrac', 0, 'yawRpm', NaN, 'spiralRpm', NaN, ...
                  'glideDeg', 2, 'helixValid', false, 'helixRadius', NaN, 'spanLength', span);
    cases = { ...
        'pitch, tumbling, no spiral',      struct('dropType', "pitch", 'pitchRpm', 1500, 'pitchFrac', 0.6, 'spiralRpm', 3), "tumble"; ...
        'pitch, tumbling, spiral, tight',  struct('dropType', "pitch", 'pitchRpm', 1500, 'pitchFrac', 0.6, 'spiralRpm', -40), "tightSpiralTumble"; ...
        'pitch, spiral, wide orbit',       struct('dropType', "pitch", 'pitchRpm', 1500, 'pitchFrac', 0.6, 'spiralRpm', 40, ...
                                                  'helixValid', true, 'helixRadius', 0.3), "spiralTumble"; ...
        'pitch, tumbling in 13% of frames', struct('dropType', "pitch", 'pitchRpm', 400, 'pitchFrac', 0.13, 'yawRpm', -1500), "mixed"; ...
        'pitch, no tumbling, gliding',     struct('dropType', "pitch", 'glideDeg', 50), "glide"; ...
        'yaw, spinning, tight',            struct('yawRpm', -500), "autorotation"; ...
        'yaw, spinning, wide orbit',       struct('yawRpm', 500, 'helixValid', true, 'helixRadius', 0.3), "spiralGlide"; ...
        'yaw, half tumbling',              struct('yawRpm', 500, 'tumbleFrac', 0.3), "mixed"; ...
        'yaw, mostly tumbling',            struct('yawRpm', 500, 'tumbleFrac', 0.6, 'pitchRpm', 1800), "tumble"; ...
        'yaw, nothing turning, steep',     struct('yawRpm', 20), "parachute"};
    bad = strings(0);
    for i = 1:size(cases, 1)
        k = base;  o = cases{i,2};
        for f = fieldnames(o).'; k.(f{1}) = o.(f{1}); end
        m = classifyKinematicMode(k);
        if m ~= cases{i,3}; bad(end+1) = sprintf('%s: %s (want %s)', cases{i,1}, m, cases{i,3}); end %#ok<AGROW>
    end
    res(end+1) = item(sprintf('C1 label table (%d cases)', size(cases,1)), isempty(bad), strjoin(bad, '; '));

    fs = 1000;  t = (0:1/fs:2).';
    q = zeros(numel(t), 4);  for i = 1:numel(t); q(i,:) = axisAngleToQuat([0;0;1], 2*pi*25*t(i)).'; end
    r = computeRateMetrics(t, q);
    k = base;  k.dropType = "pitch";  k.pitchRpm = r.pitchRpm;  k.pitchFrac = r.pitchFrac;  k.spiralRpm = r.spiralRpm;
    m1 = classifyKinematicMode(k);
    for i = 1:numel(t); q(i,:) = axisAngleToQuat([0;1;0], 2*pi*8*t(i)).'; end
    r = computeRateMetrics(t, q);
    k = base;  k.yawRpm = r.yawRpm;  k.tumbleFrac = r.tumbleFrac;
    [m2, p2] = classifyKinematicMode(k);
    res(end+1) = item('C2 end to end through the camera emulation', m1 == "tumble" && m2 == "autorotation" && ...
        p2.sense == -1, sprintf('tumble -> %s;  CCW-from-above spin -> %s, sense %+d (from below)', m1, m2, p2.sense));

    for kk = 1:numel(res)
        tag = 'PASS';  if ~res(kk).pass; tag = 'FAIL'; end
        fprintf('  %-44s %s  %s\n', res(kk).name, tag, res(kk).detail);
    end
end

function r = item(name, pass, detail)
    r = struct('name', name, 'pass', logical(pass), 'detail', char(detail));
end
