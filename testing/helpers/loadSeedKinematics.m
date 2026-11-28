function drops = loadSeedKinematics(file, opts)
% LOADSEEDKINEMATICS  The measured drops (seedKinematics.mat): stereo trajectories
%   plus high-speed pitch / yaw / spiral rates, one record per seed and drop.
%
%   drops = loadSeedKinematics()                       all 58 drops, P.seedKinematics
%   drops = loadSeedKinematics(file, struct('seeds', [5 10], 'drops', 2))
%
% THE DATA (8-13-26 drops; real seeds only)
%   Two drops per seed:
%     drop 1 'pitch'  released to tumble end over end. In the model: released at
%                     135 deg about the span with a small pitch rate.
%     drop 2 'yaw'    dropped straight down, no spin and no initial angle. In the
%                     model: released flat from rest.
%   Trajectory (stereo GoPro, 59.94 fps): t = s since the marked camera-1 release;
%   XYZ in metres, gravity aligned, z UP, origin between the cameras (so z is not
%   height above the floor; releases sit near z = 10.5-11 m); `accepted` marks the
%   points that passed the reprojection/spike checks; sigma_m is the 1-sigma 3-D
%   uncertainty (median 2.3-4.5 cm per drop).
%   High-speed rates (rpm), with P25/P75 and the fraction of frames used:
%     pitch rate  |tumbling rate| -- pitch drop: the seed's tumble; yaw drop: any
%                 tumbling seen in it (NaN = none)
%     yaw rate    signed spin of the yaw drop, + = counter-clockwise SEEN FROM BELOW
%     spiral rate pitch drop only: signed yaw rate of the tumbling plane
%     tumbleFrac  yaw drop only: fraction of frames spent tumbling
%   The file's own descent, drift and glide numbers (line fits over the middle 50%
%   and last 25% of the accepted time) come along as .stored, so the model can be
%   measured with the same definitions (computePathMetrics) and checked against them.
%
% WHAT THIS DOES
%   - keeps the accepted points; puts them on the camera's own uniform time grid
%     from the first to the last accepted frame, linearly filling the gaps (marked
%     in .accepted), so the path metrics see uniform sampling;
%   - zDrop = z(first accepted) - z: height fallen since the first accepted point,
%     which is at t = .tFirst after release (0 to 0.7 s);
%   - .partial for a drop whose accepted track falls less than opts.minFall (the
%     file flags these 'short': seeds that glided out of view).
%
% INPUTS
%   file : (optional) default P.seedKinematics from seedPaths.
%   opts : (optional) .seeds (seed numbers; default all), .drops (subset of [1 2];
%          default both), .minFall (m; default 3).
% OUTPUT
%   drops : struct array, one per seed and drop, ordered by seed then drop:
%     .seedNum .drop .dropType .id .fps
%     .t (Nx1 s) .pos (Nx3 m, z up) .accepted (Nx1) .sigma (Nx1 m, NaN where filled)
%     .tFirst .zFirst .zDrop (Nx1) .fallen .partial .flags (string)
%     .rates  .pitchRpm .pitchP25 .pitchP75 .pitchFrac .pitchNote
%             .yawRpm .yawP25 .yawP75 .yawFrac .yawNote .spiralRpm .tumbleFrac
%     .stored .descentSpeedMid .descentSpeedEnd .horizDriftEnd .horizSpeedEnd
%             .glideAngleEnd .endWindowZ .tilt .releaseAccel .fallHeight
%             .medSigma .acceptFrac  (the file's own values)
%     .raw    .t .XYZ .vel .accepted .filled .sigma_m (the original arrays; vel is the
%             reconstruction's local quadratic fit, NaN where it had too few points)
%
% The file's own window definitions (Reconstruction code/alignToGravity.m and
% Analysis code/collateKinematics.m), for reproducing .stored:
%   middle window  accepted t in [prctile(t,25), prctile(t,75)]; descent = -slope of
%                  a line fit of z(t)
%   end window     accepted t >= prctile(t,75); descent and drift from line fits of
%                  z, x, y; horizSpeed = median |vel_xy|; glide = atan2(drift, descent)

    if nargin < 1 || isempty(file)
        here = fileparts(mfilename('fullpath'));
        while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
        P = seedPaths(here);  file = P.seedKinematics;
    end
    if nargin < 2 || isempty(opts); opts = struct(); end
    if ~isfield(opts, 'drops');   opts.drops   = [1 2]; end
    if ~isfield(opts, 'minFall'); opts.minFall = 3;     end
    if ~isfile(file)
        error('loadSeedKinematics:noFile', 'Seed kinematics file not found: %s', file);
    end

    S = load(file, 'seeds');   K = S.seeds;
    nums = [K.seed];
    if isfield(opts, 'seeds') && ~isempty(opts.seeds)
        missing = setdiff(opts.seeds, nums);
        if ~isempty(missing)
            error('loadSeedKinematics:unknownSeed', 'Seed(s) %s not in %s.', mat2str(missing), file);
        end
        idx = arrayfun(@(s) find(nums == s, 1), opts.seeds);
    else
        [~, idx] = sort(nums);
    end

    drops = struct([]);
    for k = idx(:).'
        for d = K(k).drop
            if ~ismember(d.drop, opts.drops); continue; end
            r = d.traj;
            a = r.accepted(:) & all(isfinite(r.XYZ), 2);
            ta = r.t(a);   pa = r.XYZ(a, :);
            g  = r.t >= ta(1) & r.t <= ta(end);              % camera grid, first..last accepted
            t  = r.t(g);
            pos = interp1(ta, pa, t, 'linear');
            acc = a(g);
            sig = r.sigma_m(g);   sig(~acc) = NaN;
            zDrop = pos(1,3) - pos(:,3);
            rec.seedNum  = d.seed;            rec.drop  = d.drop;
            rec.dropType = string(d.dropType); rec.id   = string(d.id);   rec.fps = d.fps;
            rec.t = t;   rec.pos = pos;   rec.accepted = acc;   rec.sigma = sig;
            rec.tFirst = t(1);   rec.zFirst = pos(1,3);   rec.zDrop = zDrop;
            rec.fallen = max(zDrop);
            rec.flags  = string(d.flags);
            rec.partial = rec.fallen < opts.minFall || contains(rec.flags, "short");
            rec.rates = struct('pitchRpm', d.hs_pitchRate_rpm, 'pitchP25', d.hs_pitchP25, ...
                'pitchP75', d.hs_pitchP75, 'pitchFrac', d.hs_pitchFrac, 'pitchNote', string(d.hs_pitchNote), ...
                'yawRpm', d.hs_yawRate_rpm, 'yawP25', d.hs_yawP25, 'yawP75', d.hs_yawP75, ...
                'yawFrac', d.hs_yawFrac, 'yawNote', string(d.hs_yawNote), ...
                'spiralRpm', d.hs_spiralRate_rpm, 'tumbleFrac', d.hs_tumbleFrac);
            rec.stored = struct('descentSpeedMid', d.descentSpeedMid_mps, 'descentSpeedEnd', d.descentSpeedEnd_mps, ...
                'horizDriftEnd', d.horizDriftEnd_mps, 'horizSpeedEnd', d.horizSpeedEnd_mps, ...
                'glideAngleEnd', d.glideAngleEnd_deg, 'endWindowZ', d.endWindowZ_m, 'tilt', d.tilt_deg, ...
                'releaseAccel', d.releaseAccel_mps2, 'fallHeight', d.fallHeight_m, ...
                'medSigma', d.medSigma_cm/100, 'acceptFrac', d.acceptFrac);
            rec.raw = struct('t', r.t, 'XYZ', r.XYZ, 'vel', r.vel, 'accepted', r.accepted, ...
                             'filled', r.filled, 'sigma_m', r.sigma_m);
            if isempty(drops); drops = rec; else; drops(end+1) = rec; end %#ok<AGROW>
        end
    end
end
