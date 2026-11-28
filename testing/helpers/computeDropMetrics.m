function dm = computeDropMetrics(t, XYZ, acc, opts)
% COMPUTEDROPMETRICS  The measured drops' own descent / drift / glide numbers, for a
%   measured OR a simulated drop.
%
% A port of the definitions that produced seedKinematics.mat's numbers, so the model
% is measured exactly as the drops were (verified: on the raw drops this reproduces
% the stored values with zero error -- testSeedKinematicsLoader K3):
%   Reconstruction code/alignToGravity.m
%     fallHeight   top minus bottom accepted z
%     descentMid   -dz/dt, line fit over the accepted points with t in
%                  [prctile(t,25), prctile(t,75)]  (the middle 50% in time)
%     vel          local quadratic fit to the accepted points within +-halfWin frames
%                  (NaN unless at least max(5, ceil(minFitFrac*(2*halfWin+1))) of
%                  them are accepted)            -- localVelocity
%   Analysis code/collateKinematics.m (windowKinematics)
%     end window   accepted points with t >= prctile(t,75)  (the last 25% in time)
%     descentEnd   -dz/dt, line fit;  driftEnd = |(dx/dt, dy/dt)| from line fits of x, y
%     horizEnd     median |vel_xy| over the end window (includes looping)
%     glideEnd     atan2d(driftEnd, descentEnd);  endZ = z range of the end window
% prctile is written out (MATLAB's default method), so no toolbox is needed.
%
% For a simulated drop, sample its CoM path at the camera's own time stamps (and
% with its noise, if wanted) and pass acc = true there.
%
% INPUTS
%   t    : Nx1 times (s), on the camera's frame grid (the velocity fit counts frames).
%   XYZ  : Nx3 positions (m), z UP.
%   acc  : Nx1 logical, the accepted points (default all).
%   opts : .halfWin (frames, 7), .minFitFrac (0.6) -- the reconstruction's settings.
% OUTPUT
%   dm   : .fallHeight .descentMid .descentEnd .driftEnd .horizEnd .glideEnd .endZ
%          (m, m/s, deg; NaN if too few points: < 10 accepted, or < 5 in the end
%          window, as in the source), .vel (Nx3).

    if nargin < 3 || isempty(acc); acc = true(size(t)); end
    if nargin < 4; opts = struct(); end
    if ~isfield(opts, 'halfWin');    opts.halfWin    = 7;   end
    if ~isfield(opts, 'minFitFrac'); opts.minFitFrac = 0.6; end
    t = t(:);  acc = logical(acc(:)) & all(isfinite(XYZ), 2);
    dm = struct('fallHeight', NaN, 'descentMid', NaN, 'descentEnd', NaN, 'driftEnd', NaN, ...
                'horizEnd', NaN, 'glideEnd', NaN, 'endZ', [NaN NaN], 'vel', nan(numel(t), 3));
    dm.vel = localVelocity(t, XYZ, acc, opts.halfWin, opts.minFitFrac);
    ta = t(acc);  P = XYZ(acc, :);  V = dm.vel(acc, :);
    if numel(ta) < 10; return; end
    dm.fallHeight = max(P(:,3)) - min(P(:,3));
    mid = ta >= prc(ta, 25) & ta <= prc(ta, 75);
    p = polyfit(ta(mid), P(mid,3), 1);   dm.descentMid = -p(1);
    sel = ta >= prc(ta, 75);
    if nnz(sel) < 5; return; end
    tt = ta(sel);
    pz = polyfit(tt, P(sel,3), 1);  px = polyfit(tt, P(sel,1), 1);  py = polyfit(tt, P(sel,2), 1);
    dm.descentEnd = -pz(1);
    dm.driftEnd   = hypot(px(1), py(1));
    dm.horizEnd   = median(hypot(V(sel,1), V(sel,2)), 'omitnan');
    dm.glideEnd   = atan2d(dm.driftEnd, dm.descentEnd);
    dm.endZ       = [min(P(sel,3)) max(P(sel,3))];
end

function V = localVelocity(t, P, acc, h, minFrac)
% alignToGravity's localVelocity, unchanged.
    N = numel(t);  V = nan(N, 3);
    need = max(5, ceil(minFrac * (2*h + 1)));
    for i = find(acc).'
        j = (max(1, i-h):min(N, i+h)).';
        j = j(acc(j));
        if numel(j) < need; continue; end
        tau = t(j) - t(i);
        c = [ones(numel(j),1) tau tau.^2] \ P(j,:);
        V(i,:) = c(2,:);
    end
end

function q = prc(x, p)
% MATLAB's prctile, default method: sorted data at 100*((1:n)-0.5)/n, linear between.
    x = sort(x(:));  n = numel(x);  pos = 100*((1:n).' - 0.5)/n;
    if p <= pos(1); q = x(1); elseif p >= pos(end); q = x(end); else; q = interp1(pos, x, p); end
end
