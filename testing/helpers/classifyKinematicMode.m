function [mode, parts] = classifyKinematicMode(k, th)
% CLASSIFYKINEMATICMODE  A flight-mode label from what the drop experiments
%   MEASURE (high-speed rates + the stereo path), for a real drop or for the same
%   measurements made on a simulated one.
%
% The six-part classifier (classifySeedMode) needs the full attitude history, which
% the real drops do not have. This builds the parts that the measurements DO give,
% with the six-part thresholds and mode names where the two overlap, so real and
% simulated drops can be labelled side by side by one rule. Attitude (flat / steep /
% end-on) is NOT measured, so end-on falls and the non-physical labels cannot appear.
%
% PARTS
%   flip   'tumble' | 'partial' | 'none'  -- share of the drop spent tumbling:
%          yaw drop: the tumble fraction; tumble >= th.tumbleShare (0.5), partial
%          >= th.partialShare (0.1).
%          pitch drop: the high-speed summary gives no tumble fraction, only the
%          share of frames that gave a pitch rate (pitchFrac). Tumble if a pitch rate
%          exists from >= th.pitchConfidentFrac (0.25, the summary's own "ok"
%          threshold) of the frames; partial if one exists from fewer; else none.
%          The simulated pitch drop is read the same way.
%   spin   while not tumbling: 'spin' if |yaw| >= th.spinRpm (60 rpm), else 'none';
%          while tumbling: 'spiral' if |spiral| >= th.spiralRpm (10 rpm), else
%          'none'. .sense = sign of that rate (+ = counter-clockwise seen from below).
%   orbit  'tight' | 'wide' | 'none' -- the CoM helix (computePathMetrics) radius in
%          spans vs th.tightRadiusSpans (the six-part value); 'none' if no helix.
%   path   'glide' if the end glide angle >= th.glideDeg (20), else 'steep'.
%
% NAMES (first match)
%   flip tumble:   spiral & orbit wide -> 'spiralTumble';  spiral -> 'tightSpiralTumble';
%                  else 'tumble'
%   flip partial:  'mixed'  (spins, then tumbles, or the reverse; no six-part name)
%   flip none:     spin & orbit wide -> 'spiralGlide';  spin -> 'autorotation';
%                  path glide -> 'glide';  else 'parachute'
%
% INPUTS
%   k  : struct .dropType ("pitch" | "yaw"), .pitchRpm, .pitchFrac, .tumbleFrac, .yawRpm,
%        .spiralRpm, .glideDeg, .helixValid, .helixRadius (m), .spanLength (m)
%   th : (optional) thresholds; defaults above (tightRadiusSpans from
%        defaultSeedModeThresholds).
% OUTPUTS
%   mode  : string label.
%   parts : struct .flip .spin .sense .orbit .path .tumbleShare

    if nargin < 2 || isempty(th); th = struct(); end
    s6 = defaultSeedModeThresholds();
    d = struct('tumbleShare', 0.5, 'partialShare', 0.1, 'pitchConfidentFrac', 0.25, ...
               'spinRpm', 60, 'spiralRpm', 10, ...
               'glideDeg', 20, 'tightRadiusSpans', s6.tightRadiusSpans);
    for f = fieldnames(d).'
        if ~isfield(th, f{1}); th.(f{1}) = d.(f{1}); end
    end

    if string(k.dropType) == "pitch"
        tau = 0;
        if isfinite(k.pitchRpm); tau = k.pitchFrac;  if ~isfinite(tau); tau = 1; end; end
        if tau >= th.pitchConfidentFrac;  flip = "tumble";
        elseif tau > 0;                   flip = "partial";
        else;                             flip = "none";
        end
    else
        tau = k.tumbleFrac;   if ~isfinite(tau); tau = 0; end
        if tau >= th.tumbleShare;      flip = "tumble";
        elseif tau >= th.partialShare; flip = "partial";
        else;                          flip = "none";
        end
    end

    if flip == "tumble"
        r = k.spiralRpm;   lim = th.spiralRpm;   nm = "spiral";
    else
        r = k.yawRpm;      lim = th.spinRpm;     nm = "spin";
    end
    if isfinite(r) && abs(r) >= lim; spin = nm; sense = sign(r); else; spin = "none"; sense = 0; end

    if logical(k.helixValid) && isfinite(k.helixRadius)
        if k.helixRadius / k.spanLength < th.tightRadiusSpans; orbit = "tight"; else; orbit = "wide"; end
    else
        orbit = "none";
    end
    if isfinite(k.glideDeg) && k.glideDeg >= th.glideDeg; path = "glide"; else; path = "steep"; end

    switch flip
        case "tumble"
            if spin == "spiral" && orbit == "wide"; mode = "spiralTumble";
            elseif spin == "spiral";                mode = "tightSpiralTumble";
            else;                                   mode = "tumble";
            end
        case "partial"
            mode = "mixed";
        otherwise
            if spin == "spin" && orbit == "wide"; mode = "spiralGlide";
            elseif spin == "spin";                mode = "autorotation";
            elseif path == "glide";               mode = "glide";
            else;                                 mode = "parachute";
            end
    end
    parts = struct('flip', flip, 'spin', spin, 'sense', sense, 'orbit', orbit, 'path', path, ...
                   'tumbleShare', tau);
end
