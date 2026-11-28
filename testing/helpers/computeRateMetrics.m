function rm = computeRateMetrics(t, q, opts)
% COMPUTERATEMETRICS  Pitch, yaw and spiral rates and tumble fraction of a SIMULATED
%   drop, measured the way the high-speed videos measured the real seeds.
%
% The real rates (seedKinematics.mat, hs_*) come from a 1000 fps camera LOOKING UP at
% the falling seed (Autotracking Code: trackSeed.m, plotHighSpeedSummary.m). This
% emulates that instrument on the simulated attitude, so both sides are the same
% measurement:
%   visible seed  a(t) = |n . up|, the projected area of the plate seen from below
%                 (n = the plate normal, body y). It dips twice per tumble.
%   pitch rate    dominant frequency f of a(t) in a sliding opts.pitchWindow (0.2 s)
%                 window, rpm = 60 f / 2; NaN where the window has no clear periodic
%                 peak (peak power < opts.peakRatio x the median of the band).
%                 (Zero-padded spectrum + parabolic peak interpolation, so the 5 Hz
%                 bin width of a 0.2 s window does not quantise the rate.)
%   yaw rate      rate of turn of the seed's long axis (body z, the span) in the
%                 image: its projection on the horizontal plane, an undirected line,
%                 unwrapped mod pi, derivative over opts.yawSmooth (31 ms). SIGNED:
%                 + = counter-clockwise as seen from BELOW (the camera's view), i.e.
%                 clockwise from above. NaN where the projected axis is short
%                 (|span_horizontal| < opts.minAxis): the "round blob" frames the
%                 tracker drops.
%   tumbling      frames with a pitch value that is > opts.minPitchToYaw (2) x |yaw|
%                 (or no yaw), gaps up to opts.tumbleGapFill (0.2 s) filled, then
%                 widened by half a pitch window each side.
%   per drop      pitch  = median (P25, P75) of pitch over the tumbling frames
%                 yaw    = median (P25, P75) of yaw over the NON-tumbling frames
%                 spiral = median of yaw over all frames (the pitch drop's slow yaw
%                          of the tumbling plane)
%                 tumbleFrac = share of frames tumbling
%                 a value needs opts.minTime (0.1 s = 100 frames at 1000 fps) of
%                 usable frames, else NaN with a note.
% Frames before opts.tStart are left out (the real clips start mid-fall; 0 = all).
%
% INPUTS
%   t    : Nx1 times (s), uniform -- sample the ODE solution at opts-like 1000 Hz.
%   q    : Nx4 body->world quaternions (scalar first), world Y up.
%   opts : optional fields above.
% OUTPUT
%   rm   : .pitchRpm .pitchP25 .pitchP75 .pitchFrac .pitchNote
%          .yawRpm .yawP25 .yawP75 .yawFrac .yawNote .spiralRpm .tumbleFrac
%          .trace (.t .area .pitch .yaw .tumbling)

    if nargin < 3; opts = struct(); end
    d = struct('pitchWindow', 0.2, 'peakRatio', 8, 'yawSmooth', 0.031, 'minAxis', 0.3, ...
               'minPitchToYaw', 2, 'tumbleGapFill', 0.2, 'minTime', 0.1, 'tStart', 0, 'pad', 8);
    for f = fieldnames(d).'
        if ~isfield(opts, f{1}); opts.(f{1}) = d.(f{1}); end
    end
    t = t(:);  N = numel(t);  dt = median(diff(t));  fs = 1/dt;

    % --- body axes in the world: normal (body y) and span (body z) ------------
    nW = zeros(N, 3);  sW = zeros(N, 3);
    for i = 1:N
        R = quatToRotm(q(i,:).' / norm(q(i,:)));
        nW(i,:) = R(:,2).';   sW(i,:) = R(:,3).';
    end
    area = abs(nW(:,2));                                   % world Y is up

    % --- pitch: dominant frequency of the visible-seed signal ----------------
    w  = max(8, round(opts.pitchWindow * fs));   hw = floor(w/2);
    nf = 2^nextpow2(w * opts.pad);   fr = (0:nf-1).' * fs / nf;
    band = fr >= 2/opts.pitchWindow & fr <= fs/2;          % at least two cycles per window
    pitch = nan(N, 1);
    win = 0.5*(1 - cos(2*pi*(0:w-1).'/(w-1)));            % Hann window (no toolbox)
    for i = 1:N
        j = i - hw : i - hw + w - 1;
        if j(1) < 1 || j(end) > N; continue; end
        s = area(j);  s = (s - mean(s)) .* win;
        if max(abs(s)) < 1e-6; continue; end
        F = abs(fft(s, nf)).^2;
        Fb = F(band);   fb = fr(band);
        [pk, k] = max(Fb);
        if pk < opts.peakRatio * median(Fb); continue; end
        % a clear periodic peak is an interior maximum: a maximum on the band's edge is
        % the tail of slower (or faster) content, not a tumbling frequency
        if k == 1 || k == numel(Fb); continue; end
        a = log(Fb(k-1));  b = log(Fb(k));  c = log(Fb(k+1));   % parabolic refinement
        dk = 0.5*(a - c)/(a - 2*b + c);   fpk = fb(k) + dk*(fb(2) - fb(1));
        pitch(i) = 60 * fpk / 2;
    end

    % --- yaw: turn of the projected long axis, + = CCW seen from below --------
    hx = sW(:,1);  hy = -sW(:,3);                          % lab (x, y) = (X, -Z), z up
    psi = unwrap(2*atan2(hy, hx)) / 2;                    % undirected axis: mod pi
    ns = max(5, 2*floor(opts.yawSmooth*fs/2) + 1);
    if N > ns; psiS = smoothdata(psi, 'sgolay', ns); else; psiS = psi; end
    yaw = -gradient(psiS, dt) * 60/(2*pi);                % CCW from above -> negative
    yaw(hypot(hx, hy) < opts.minAxis) = NaN;

    % --- tumbling frames ------------------------------------------------------
    hasP = ~isnan(pitch);
    spinLocked = hasP & ~isnan(yaw) & pitch <= opts.minPitchToYaw * abs(yaw);
    tum = fillGaps(hasP & ~spinLocked, round(opts.tumbleGapFill * fs));
    tum = conv(double(tum), ones(2*hw + 1, 1), 'same') > 0;
    rel = t >= opts.tStart;
    tum = tum & rel;

    % --- per-drop summaries ----------------------------------------------------
    minN = round(opts.minTime * fs);
    [pv, rm.pitchNote, rm.pitchFrac] = summarise(pitch, tum, rel, minN, true);
    [yv, rm.yawNote,   rm.yawFrac]   = summarise(yaw, ~tum, rel, minN, false);
    sv = summarise(yaw, true(N,1), rel, minN, false);
    rm.pitchRpm = pv(1);  rm.pitchP25 = pv(2);  rm.pitchP75 = pv(3);
    rm.yawRpm   = yv(1);  rm.yawP25   = yv(2);  rm.yawP75   = yv(3);
    rm.spiralRpm = sv(1);
    rm.tumbleFrac = sum(tum) / max(1, sum(rel));
    rm.trace = struct('t', t, 'area', area, 'pitch', pitch, 'yaw', yaw, 'tumbling', tum);
end

function [v, note, frac] = summarise(r, use, rel, minN, isPitch)
    vals = r(use & rel & ~isnan(r));
    frac = numel(vals) / max(1, sum(rel));
    v = [NaN NaN NaN];
    if numel(vals) < minN
        if isPitch && isempty(vals); note = "no tumbling detected";
        else; note = sprintf("only %d usable frames", numel(vals)); end
        return
    end
    v = [median(vals), prc(vals, 25), prc(vals, 75)];
    note = "ok";
end
function m = fillGaps(m, maxGap)
% set short false runs (<= maxGap) between true samples to true
    m = m(:);  d = diff([0; m; 0]);
    on = find(d == 1);  off = find(d == -1) - 1;
    for k = 1:numel(on) - 1
        g = on(k+1) - off(k) - 1;
        if g > 0 && g <= maxGap; m(off(k)+1 : on(k+1)-1) = true; end
    end
end
function q = prc(x, p)
    x = sort(x(:));  n = numel(x);  pos = 100*((1:n).' - 0.5)/n;
    if p <= pos(1); q = x(1); elseif p >= pos(end); q = x(end); else; q = interp1(pos, x, p); end
end
