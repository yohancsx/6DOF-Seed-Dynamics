function out = runRealSeedSet3D(cfg, outDir)
% RUNREALSEEDSET3D  Fly the measured seeds and compare them with their tracked drops.
%
%   out = runRealSeedSet3D()                    all seeds, defaults, output to P.misc
%   out = runRealSeedSet3D(cfg, outDir)         as stage G of runSeedTestSuite3D
%
% VALIDATION ONLY. Nothing is fitted to the drops: the seeds are the CT-fitted
% plates and mass models (loadRealSeeds), flown with the model as it stands.
%
% WHAT IT DOES, per seed and release
%   1. Builds the seed (buildSeedParams on loadRealSeeds' stripGeom). For real seeds
%      the per-strip added-mass form is the default here (enableAddedMass3D = true;
%      the tips carry up to ~26 deg dihedral), unless cfg sets it.
%   2. Releases it from rest at cfg.realDropHeight (10 m) in each attitude of
%      cfg.realReleasesDeg about the SPAN axis, and integrates to the ground (ode45
%      event), capped at cfg.realTimeCap. Each release is compared with its own
%      measured drop, cfg.realReleaseDrop:
%        0 deg   flat, from rest            <->  drop 2, the YAW drop (dropped
%                                                straight down, no spin, no angle)
%        135 deg about the span             <->  drop 1, the PITCH drop (released
%                                                to tumble end over end)
%      ORIENTATION: every imported seed has its tips toward body +y (checked for all
%      29, testRealSeedLoader R7). So 0 deg (body y up) is CURVED SIDE UP, tips up --
%      the autorotation release -- and 135 deg puts body y 45 deg from straight down:
%      CURVED SIDE DOWN, tips down -- the tumbling release, with its spanwise rate.
%      The pitch drop also gets a small initial pitch rate (cfg.realReleaseOmega, rad/s
%      about the span, one per release; default [0 2]: the real value is unknown).
%   3. Labels the motion with the six-part classifier (the simulation has attitude).
%   4. Measures the simulation exactly as the drops were measured (loadSeedKinematics):
%      - TRAJECTORY (computeDropMetrics, the drops' own definitions, reproducing their
%        stored values exactly): the simulated CoM is sampled at the drop's own
%        accepted camera frames (time since release), in the lab frame (z up), with
%        the drop's own 1-sigma noise added (cfg.realAddNoise), and run through the
%        same middle / end windows: descent (middle, end), drift, horizontal speed,
%        glide angle. If the model lands before the drop ends, only its frames count.
%      - RATES (computeRateMetrics): the 1000 fps high-speed camera looking up is
%        emulated on the simulated attitude: pitch rate (tumbling, from the visible-
%        seed signal), yaw rate (signed, + = CCW seen from below), spiral rate, and
%        tumble fraction, with the same frame rules.
%      - PATH SHAPE (computePathMetrics): helix radius / period and a path class, on
%        the camera-rate CoM path (with the drop's median 1-sigma added) and the drop,
%        over a band of height fallen both cover.
%   5. Labels both sides with ONE rule from those measurements, classifyKinematicMode
%      (tumble / spiralTumble / autorotation / spiralGlide / glide / parachute /
%      mixed), so the real and simulated drops are compared label for label. The
%      simulation's six-part label (step 3) is reported beside it.
%
% LAB FRAME. Simulation world: Y up. Lab: z up. lab = [X, -Z, Y] (right-handed, so
% the sense of a helix -- its chirality -- is preserved).
%
% CFG FIELDS (defaults in brackets)
%   realSeedFile [P.seedMassShape]   trackFile [P.seedKinematics]   trackFps [59.94]
%   realSeeds [all]   realCalibration ['both']   realSubStrips [1]
%   realReleasesDeg [0 135]   realReleaseDrop [2 1]   realReleaseOmega [0 2] (rad/s)
%   realDropHeight [10]   realTimeCap [60]   realRateFps [1000]   realRateStart [0]
%   realAddNoise [true]   realNoiseSeed [7]   realVideoSeeds [] (seeds to animate, both
%   releases, with the measured drop overlaid)
%   realWindowStart [1.5]   realSeedVideos [false]   realPlots [true]
%   plus the usual rhoFluid, g, odeRelTol, odeAbsTol, metricOpts,
%   seedModeThresholds, and any physics switch overrides (passed to buildSeedParams).
%
% OUTPUTS
%   files in outDir: real_seeds_comparison.csv (one row per seed x release),
%                    real_seeds_3D.mat, summary_real_seeds.txt, and figures
%                    real_seeds_descent.png   descent (end, middle), glide, horizontal
%                                             speed: simulated vs measured
%                    real_seeds_rates.png     pitch and spiral (pitch drop), yaw and
%                                             tumble fraction (yaw drop), with P25-P75
%                    real_seeds_paths_side/top.png   every drop vs its simulation
%                    real_seeds_labels.png    kinematic labels, real vs simulated, per
%                                             drop, with the six-part label
%                    real_seeds_release_check.png    the video seeds at t = 0 / 0.3 s
%                    videos/                  cfg.realVideoSeeds animations
%   out : .T (the comparison table), .agg (headline numbers), .lines (summary text),
%         .tracked (the numbers for the suite's tracking history), .runs.

    here = fileparts(mfilename('fullpath'));
    while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
    addpath(here);  P = seedPaths(here);
    if nargin < 1 || isempty(cfg); cfg = struct(); end
    if nargin < 2 || isempty(outDir)
        outDir = fullfile(P.misc, 'Real Seeds', datestr(now, 'yyyy-mm-dd_HHMMSS')); %#ok<TNOW1,DATST>
    end
    d = struct('realSeedFile', P.seedMassShape, 'trackFile', P.seedKinematics, 'trackFps', 59.94, ...
               'realSeeds', [], 'realCalibration', 'both', 'realSubStrips', 1, ...
               'realReleasesDeg', [0 135], 'realReleaseDrop', [2 1], 'realReleaseOmega', [0 2], ...
               'realDropHeight', 10, 'realTimeCap', 60, 'realRateFps', 1000, 'realRateStart', 0, ...
               'realAddNoise', true, 'realNoiseSeed', 7, 'realVideoSeeds', [], ...
               'realWindowStart', 1.5, 'realSeedVideos', false, 'realPlots', true, ...
               'rhoFluid', 1.225, 'g', 9.81, 'odeRelTol', 1e-6, 'odeAbsTol', 1e-8, ...
               'metricOpts', struct('windowStartFrac', 0.5, 'convergeTol', 0.20), ...
               'seedModeThresholds', defaultSeedModeThresholds());
    for f = fieldnames(d).'
        if ~isfield(cfg, f{1}) || (isempty(cfg.(f{1})) && ~any(strcmp(f{1}, {'realSeeds', 'realVideoSeeds'})))
            cfg.(f{1}) = d.(f{1});
        end
    end
    if ~isfield(cfg, 'enableAddedMass3D'); cfg.enableAddedMass3D = true; end
    if ~exist(outDir, 'dir'); mkdir(outDir); end

    seeds  = loadRealSeeds(cfg.realSeedFile, struct('seeds', cfg.realSeeds, ...
                 'calibration', cfg.realCalibration, 'subStrips', cfg.realSubStrips));
    tracks = loadSeedKinematics(cfg.trackFile);
    tNums  = [tracks.seedNum];   tDrops = [tracks.drop];
    noModel = [];                                 % tracked seeds with no mass model
    if isempty(cfg.realSeeds); noModel = setdiff(unique(tNums), [seeds.seedNum]); end

    rel  = cfg.realReleasesDeg(:).';
    relDrop = cfg.realReleaseDrop(:).';   relOmega = cfg.realReleaseOmega(:).';
    if numel(relDrop) ~= numel(rel) || numel(relOmega) ~= numel(rel)
        error('runRealSeedSet3D:releaseDrop', ...
              'cfg.realReleaseDrop and cfg.realReleaseOmega need one value per release.');
    end
    jobs = [repelem((1:numel(seeds)).', numel(rel)), repmat((1:numel(rel)).', numel(seeds), 1)];
    nJ   = size(jobs, 1);
    runs = cell(nJ, 1);
    th   = cfg.seedModeThresholds;
    tic;
    parfor jj = 1:nJ
        runs{jj} = flyOne(seeds(jobs(jj,1)), rel(jobs(jj,2)), relDrop(jobs(jj,2)), ...
                          relOmega(jobs(jj,2)), tracks, tNums, tDrops, cfg, th);
    end
    fprintf('  real seeds: %d runs in %.0f s\n', nJ, toc);
    runs = [runs{:}];

    % --- comparison table --------------------------------------------------------
    T = struct2table(arrayfun(@rowOf, runs));
    writetable(T, fullfile(outDir, 'real_seeds_comparison.csv'));
    agg = aggregate(T, rel, relDrop);
    lines = summaryLines(T, agg, rel, cfg, noModel);
    fid = fopen(fullfile(outDir, 'summary_real_seeds.txt'), 'w');  fprintf(fid, '%s\n', lines);  fclose(fid);
    runsLite = rmfield(runs, {'x'});                 % the full state history is large
    save(fullfile(outDir, 'real_seeds_3D.mat'), 'T', 'agg', 'runsLite', 'cfg', '-v7.3');
    if cfg.realPlots
        try
            plotComparison(T, runs, tracks, tNums, tDrops, rel, relDrop, outDir);
        catch err
            warning('runRealSeedSet3D:plot', 'plotting failed: %s', err.message);
        end
    end
    vSeeds = cfg.realVideoSeeds;
    if cfg.realSeedVideos; vSeeds = [runs.seedNum]; end
    vSeeds = intersect(unique(vSeeds), [runs.seedNum]);
    if ~isempty(vSeeds)
        try
            plotReleaseCheck(runs, seeds, vSeeds, cfg, outDir);
        catch err
            warning('runRealSeedSet3D:releaseCheck', 'release check failed: %s', err.message);
        end
        vdir = fullfile(outDir, 'videos');  if ~exist(vdir, 'dir'); mkdir(vdir); end
        dn = ["pitch", "yaw"];
        for r = runs(ismember([runs.seedNum], vSeeds))
            if isempty(r.x); continue; end
            sp = buildSeedParams(seeds([seeds.seedNum] == r.seedNum).bsp, cfg);
            k  = find(tNums == r.seedNum & tDrops == r.drop, 1);
            ref = [];
            if ~isempty(k)                       % the measured drop, aligned at its first point
                tr = tracks(k);   W = [tr.pos(:,1), tr.pos(:,3), -tr.pos(:,2)];   % lab -> world
                x1 = interp1(r.t, r.x(:,1:3), min(max(tr.tFirst, 0), r.t(end)));
                ref = W - W(1,:) + x1;
            end
            nm = sprintf('seed%d_rel%03d_%sDrop', r.seedNum, r.releaseDeg, dn(r.drop));
            lab = sprintf('sim %s / kin %s | real %s', r.simLabel, r.kinSim.label, r.kinExp.label);
            animateCaseVideo(r.t, r.x, sp, nm, vdir, struct('modeLabel', lab, 'window', Inf, ...
                             'topPanel', 'groundTrack', 'refPath', ref));
        end
    end
    out = struct('T', T, 'agg', agg, 'lines', lines, 'runs', runsLite, 'tracked', agg.tracked);
end

% =========================================================================
function r = flyOne(seed, relDeg, dropNum, omegaSpan, tracks, tNums, tDrops, cfg, th)
    r = struct('seedNum', seed.seedNum, 'releaseDeg', relDeg, 'drop', dropNum, 'omega0', omegaSpan, ...
               'meta', seed.meta, 'ok', false, 'err', "", 'reachedGround', false, 't', [], 'x', [], ...
               'tq', [], 'pos', [], 'simLabel', "failed", 'simParts', "", 'physical', false, 'sm', [], ...
               'pmSim', [], 'pmExp', [], 'dmSim', [], 'dmExp', [], 'rmSim', [], 'rmExp', [], ...
               'hasTrack', false, 'trackPartial', false, 'window', [NaN NaN], ...
               'kinSim', struct('label', "", 'parts', ""), 'kinExp', struct('label', "", 'parts', ""));
    try
        if isfield(cfg, 'rhsFactory') && ~isempty(cfg.rhsFactory)
            % OPTIONAL HOOK (2026-11-20): a caller-supplied right-hand side, used to fly
            % the removable tuning layer of scratch/tuning_screen through this same
            % comparison. [f, sp] = cfg.rhsFactory(bsp, cfg), f(t, x). Absent -> the model.
            [fTuned, sp] = cfg.rhsFactory(seed.bsp, rmfield(cfg, 'rhsFactory'));
            rhs = @(tt, xx, ~) fTuned(tt, xx);
        else
            sp  = buildSeedParams(seed.bsp, cfg);
            rhs = seedRHS(sp);
        end
        if relDeg == 0; q0 = [1;0;0;0]; else; q0 = axisAngleToQuat([0;0;1], deg2rad(relDeg)); end
        x0  = [0; cfg.realDropHeight; 0; q0; zeros(3,1); 0; 0; omegaSpan];   % spin about body z = span
        opt = odeset('RelTol', cfg.odeRelTol, 'AbsTol', cfg.odeAbsTol, 'Events', @ground);
        sol = ode45(@(tt,xx) rhs(tt,xx,sp), [0 cfg.realTimeCap], x0, opt);
        t = sol.x(:);  x = sol.y.';
        r.t = t;  r.x = x;  r.reachedGround = ~isempty(sol.xe);
        so = cfg.metricOpts;  so.spanLength = seed.meta.span;  so.flipHysteresisTurns = th.flipHysteresisTurns;
        sm = computeSeedModeMetrics(t, x, so);
        [lbl, p] = classifySeedMode(sm, th);
        r.sm = sm;  r.simLabel = string(lbl);  r.physical = logical(p.physical);
        r.simParts = string(sprintf('%s/%s/%s/%s/%s', p.flip, p.revolution, p.attitude, p.path, p.regularity));

        % --- rates: the high-speed camera emulated on the attitude --------------
        tH = (0:1/cfg.realRateFps:t(end)).';
        XH = deval(sol, tH).';
        r.rmSim = rmfield(computeRateMetrics(tH, XH(:,4:7), struct('tStart', cfg.realRateStart)), 'trace');

        % --- the CoM path at the drop's camera rate (lab frame, z up) ----------
        k = find(tNums == seed.seedNum & tDrops == dropNum, 1);
        fps = cfg.trackFps;  t0 = 0;
        if ~isempty(k); fps = tracks(k).fps;  t0 = max(0, tracks(k).tFirst); end
        tq  = (t0:1/fps:t(end)).';
        X   = deval(sol, tq).';
        pos = [X(:,1), -X(:,3), X(:,2)];
        r.tq = tq;  r.pos = pos;
        simFall = pos(1,3) - min(pos(:,3));
        if ~isempty(k)
            tr = tracks(k);  r.hasTrack = true;  r.trackPartial = tr.partial;  r.rmExp = tr.rates;
            % drop metrics, both measured at the camera's own frames and windows
            rt  = tr.raw.t(:);   acc = tr.raw.accepted(:) & all(isfinite(tr.raw.XYZ), 2);
            r.dmExp = rmfield(computeDropMetrics(rt, tr.raw.XYZ, acc), 'vel');
            accS = acc & rt <= t(end);                      % the model may land first
            Ps = nan(numel(rt), 3);
            Xs = deval(sol, min(max(rt(accS), 0), t(end))).';
            Ps(accS,:) = [Xs(:,1), -Xs(:,3), Xs(:,2)];
            if cfg.realAddNoise                              % the drop's own 1-sigma
                rng(cfg.realNoiseSeed + 1000*seed.seedNum + dropNum);
                sg = tr.raw.sigma_m(:);   sg(~isfinite(sg)) = median(sg, 'omitnan');
                Ps(accS,:) = Ps(accS,:) + sg(accS) .* randn(nnz(accS), 3);
            end
            r.dmSim = rmfield(computeDropMetrics(rt, Ps, accS), 'vel');
            % path shape (helix, class) over a band of height fallen both cover
            wEnd = min(simFall, tr.fallen);
            win  = [min(cfg.realWindowStart, 0.25*wEnd), wEnd];
            r.window = win;
            r.pmExp = computePathMetrics(tr.t, tr.pos, struct('window', win));
        else
            win = [cfg.realWindowStart, simFall];  r.window = win;
        end
        if ~isempty(k) && cfg.realAddNoise      % the path shape sees the drop's noise too
            rng(cfg.realNoiseSeed + 1000*seed.seedNum + 10 + dropNum);
            sgm = median(tracks(k).raw.sigma_m(tracks(k).raw.accepted), 'omitnan');
            r.pmSim = computePathMetrics(tq, pos + sgm*randn(size(pos)), struct('window', win));
        else
            r.pmSim = computePathMetrics(tq, pos, struct('window', win));
        end
        dTypes = ["pitch", "yaw"];
        r.kinSim = kinOf(dTypes(dropNum), r.rmSim, r.dmSim, r.pmSim, seed.meta.span);
        if ~isempty(k); r.kinExp = kinOf(dTypes(dropNum), r.rmExp, r.dmExp, r.pmExp, seed.meta.span); end
        r.ok = true;
    catch err
        r.err = string(err.message);
    end
end

function [value, isterminal, direction] = ground(~, x)
    value = x(2);  isterminal = 1;  direction = -1;      % world Y reaches 0
end

function kin = kinOf(dropType, rm, dm, pm, span)
% classifyKinematicMode's input from one side's measurements
    g = NaN;  if ~isempty(dm); g = dm.glideEnd; end
    hv = false;  hr = NaN;
    if ~isempty(pm) && pm.valid; hv = pm.helix.valid; hr = pm.helix.radius; end
    k = struct('dropType', dropType, 'pitchRpm', rm.pitchRpm, 'pitchFrac', rm.pitchFrac, ...
               'tumbleFrac', rm.tumbleFrac, ...
               'yawRpm', rm.yawRpm, 'spiralRpm', rm.spiralRpm, 'glideDeg', g, ...
               'helixValid', hv, 'helixRadius', hr, 'spanLength', span);
    [lbl, p] = classifyKinematicMode(k);
    kin = struct('label', lbl, 'parts', p.flip + "/" + p.spin + "/" + p.orbit + "/" + p.path);
end

function row = rowOf(r)
    m = r.meta;
    row = struct('seed', r.seedNum, 'release_deg', r.releaseDeg, 'drop', r.drop, 'omega0_radps', r.omega0, ...
        'calibration', m.calibration, 'ok', r.ok, 'reachedGround', r.reachedGround, ...
        'simLabel', r.simLabel, 'simParts', r.simParts, 'physical', r.physical, ...
        'hasTrack', r.hasTrack, 'trackPartial', r.trackPartial);
    for side = {'sim', 'exp'}
        s = side{1};   S = [upper(s(1)) s(2:end)];
        dm = r.(['dm' S]);
        if isempty(dm); dm = struct('descentMid', NaN, 'descentEnd', NaN, 'driftEnd', NaN, ...
                                    'horizEnd', NaN, 'glideEnd', NaN, 'fallHeight', NaN); end
        row.(['VdMid_' s]) = dm.descentMid;   row.(['VdEnd_' s]) = dm.descentEnd;
        row.(['driftEnd_' s]) = dm.driftEnd;  row.(['horizEnd_' s]) = dm.horizEnd;
        row.(['glide_' s]) = dm.glideEnd;     row.(['fall_' s]) = dm.fallHeight;
        rm = r.(['rm' S]);
        if isempty(rm); rm = struct('pitchRpm', NaN, 'pitchP25', NaN, 'pitchP75', NaN, 'yawRpm', NaN, ...
                                    'spiralRpm', NaN, 'tumbleFrac', NaN, 'pitchNote', "", 'yawNote', ""); end
        row.(['pitch_' s]) = rm.pitchRpm;     row.(['pitchP25_' s]) = rm.pitchP25;
        row.(['pitchP75_' s]) = rm.pitchP75;  row.(['yaw_' s]) = rm.yawRpm;
        row.(['spiral_' s]) = rm.spiralRpm;   row.(['tumbleFrac_' s]) = rm.tumbleFrac;
        row.(['pitchNote_' s]) = string(rm.pitchNote);   row.(['yawNote_' s]) = string(rm.yawNote);
        pm = r.(['pm' S]);
        if isempty(pm) || ~pm.valid
            v = nan(1,4);  cls = "none";
        else
            h = pm.helix;  v = [h.radius, h.period, h.turns, h.valid];  cls = pm.pathClass;
        end
        row.(['helixR_' s]) = v(1);   row.(['helixT_' s]) = v(2);
        row.(['helixTurns_' s]) = v(3);   row.(['helixValid_' s]) = v(4);   row.(['class_' s]) = cls;
    end
    row.window0_m = r.window(1);   row.window1_m = r.window(2);
    row.VdRatio      = row.VdEnd_sim / row.VdEnd_exp;
    row.glideErr_deg = row.glide_sim - row.glide_exp;
    row.pitchRatio   = row.pitch_sim / row.pitch_exp;
    row.yawRatio     = abs(row.yaw_sim) / abs(row.yaw_exp);
    row.yawSignMatch    = sameSign(row.yaw_sim, row.yaw_exp);
    row.spiralSignMatch = sameSign(row.spiral_sim, row.spiral_exp);
    row.classMatch   = row.class_sim == row.class_exp;
    row.kin_sim = r.kinSim.label;   row.kinParts_sim = r.kinSim.parts;
    row.kin_exp = r.kinExp.label;   row.kinParts_exp = r.kinExp.parts;
    row.kinMatch = double(row.kin_exp ~= "" && row.kin_sim == row.kin_exp);
    row.massKg = m.M_total;  row.nutFrac = m.nutFrac;  row.span_m = m.span;  row.AR = m.AR;
    row.wingLoading = m.wingLoading;  row.twistRange_deg = m.twistRangeDeg;
    row.handedness = m.handedness;  row.confidence = m.confidence;  row.err = r.err;
end

function s = sameSign(a, b)
% 1 / 0 when both are finite and nonzero, NaN otherwise
    if isfinite(a) && isfinite(b) && a ~= 0 && b ~= 0; s = double(sign(a) == sign(b)); else; s = NaN; end
end

function agg = aggregate(T, rel, relDrop)
    ok = T.ok & T.hasTrack & isfinite(T.VdEnd_sim) & isfinite(T.VdEnd_exp);
    agg.nRuns = height(T);  agg.nFailed = nnz(~T.ok);  agg.nCompared = nnz(ok);
    agg.nonPhysical = mean(~T.physical(T.ok));
    agg.notGround = nnz(T.ok & ~T.reachedGround);
    agg.byRelease = struct('release', {}, 'drop', {}, 'VdLogErr', {}, 'VdBias', {}, 'VdRank', {}, ...
        'glideErr', {}, 'classAgree', {}, 'helixAgree', {}, 'nonPhysical', {}, ...
        'pitchRatio', {}, 'pitchLogErr', {}, 'nPitch', {}, 'spiralSignAgree', {}, 'nSpiral', {}, ...
        'yawSignAgree', {}, 'yawRatio', {}, 'nYaw', {}, 'tumbleFracErr', {}, 'kinAgree', {});
    for i = 1:numel(rel)
        a = rel(i);   w = ok & T.release_deg == a;   wa = T.ok & T.hasTrack & T.release_deg == a;
        pr = T.pitchRatio(wa);  pr = pr(isfinite(pr));
        yr = T.yawRatio(wa);    yr = yr(isfinite(yr));
        ys = T.yawSignMatch(wa);    ys = ys(isfinite(ys));
        ss = T.spiralSignMatch(wa); ss = ss(isfinite(ss));
        tf = abs(T.tumbleFrac_sim(wa) - T.tumbleFrac_exp(wa));  tf = tf(isfinite(tf));
        agg.byRelease(end+1) = struct('release', a, 'drop', relDrop(i), ...
            'VdLogErr', median(abs(log(T.VdRatio(w)))), 'VdBias', median(T.VdRatio(w)), ...
            'VdRank', rankCorr(T.VdEnd_sim(w), T.VdEnd_exp(w)), ...
            'glideErr', median(abs(T.glideErr_deg(w))), 'classAgree', mean(T.classMatch(w)), ...
            'helixAgree', mean(T.helixValid_sim(w) == T.helixValid_exp(w)), ...
            'nonPhysical', mean(~T.physical(T.ok & T.release_deg == a)), ...
            'pitchRatio', median(pr), 'pitchLogErr', median(abs(log(pr))), 'nPitch', numel(pr), ...
            'spiralSignAgree', mean(ss), 'nSpiral', numel(ss), ...
            'yawSignAgree', mean(ys), 'yawRatio', median(yr), 'nYaw', numel(ys), ...
            'tumbleFracErr', median(tf), 'kinAgree', mean(T.kinMatch(wa))); %#ok<AGROW>
    end
    % release sensitivity: same seed, different release -> different label / speed
    seedsAll = unique(T.seed(T.ok));  chg = false(size(seedsAll));  dv = nan(size(seedsAll));
    for i = 1:numel(seedsAll)
        w = T.ok & T.seed == seedsAll(i);
        chg(i) = numel(unique(T.simLabel(w))) > 1;
        v = T.VdEnd_sim(w);  if numel(v) > 1; dv(i) = (max(v) - min(v)) / mean(v); end
    end
    agg.releaseLabelChange = mean(chg);
    agg.releaseVdSpread = median(dv, 'omitnan');
    b = agg.byRelease;   bp = b([b.drop] == 1);   by = b([b.drop] == 2);
    pick = @(s, f) ifEmpty(s, f);
    agg.tracked = struct('real_VdLogErr', mean([b.VdLogErr]), 'real_VdBias', mean([b.VdBias]), ...
        'real_VdRank', mean([b.VdRank]), 'real_glideErr', mean([b.glideErr]), ...
        'real_classAgree', mean([b.classAgree]), 'real_nonPhysical', agg.nonPhysical, ...
        'real_releaseLabelChange', agg.releaseLabelChange, 'real_nCompared', agg.nCompared, ...
        'real_pitchRatio', pick(bp, 'pitchRatio'), 'real_spiralSignAgree', pick(bp, 'spiralSignAgree'), ...
        'real_yawSignAgree', pick(by, 'yawSignAgree'), 'real_yawRatio', pick(by, 'yawRatio'), ...
        'real_tumbleFracErr', pick(by, 'tumbleFracErr'), 'real_kinAgree', mean([b.kinAgree]));
end

function v = ifEmpty(s, f)
    if isempty(s); v = NaN; else; v = mean([s.(f)]); end
end

function rho = rankCorr(a, b)
% Spearman rank correlation (no toolbox): Pearson correlation of the ranks.
    a = a(:);  b = b(:);  n = numel(a);
    if n < 3; rho = NaN; return; end
    rk = @(v) localRank(v);
    ra = rk(a);  rb = rk(b);
    c  = corrcoef(ra, rb);  rho = c(1,2);
end
function r = localRank(v)
    [~, o] = sort(v);  r = zeros(size(v));  r(o) = 1:numel(v);
    [u, ~, g] = unique(v);                         % average ties
    if numel(u) < numel(v); r = accumarray(g, r, [], @mean); r = r(g); end
end

function L = summaryLines(T, agg, rel, cfg, noModel)
    L = strings(0,1);
    L(end+1) = sprintf(['REAL SEEDS vs MEASURED DROPS  (calibration %s, %d runs: %d seeds x releases %s deg ' ...
        '[initial pitch rate %s rad/s], from %g m)'], cfg.realCalibration, agg.nRuns, numel(unique(T.seed)), ...
        mat2str(rel), mat2str(cfg.realReleaseOmega), cfg.realDropHeight);
    L(end+1) = sprintf('  failed %d, did not reach the ground %d, compared with a drop %d;  non-physical labels %.0f%%', ...
        agg.nFailed, agg.notGround, agg.nCompared, 100*agg.nonPhysical);
    dn = ["pitch", "yaw"];
    for b = agg.byRelease
        L(end+1) = sprintf(['  release %3d deg vs %s drop: end descent sim/real median %.2f (|log| %.2f), rank corr %+.2f;  ' ...
            'glide err %.1f deg;  kinematic label agree %.0f%%;  non-physical (six-part) %.0f%%'], b.release, dn(b.drop), ...
            b.VdBias, b.VdLogErr, b.VdRank, b.glideErr, 100*b.kinAgree, 100*b.nonPhysical); %#ok<AGROW>
        if b.drop == 1
            L(end+1) = sprintf(['      pitch rate sim/real median %.2f (|log| %.2f, %d drops with both);  ' ...
                'spiral sense agrees %.0f%% (%d)'], b.pitchRatio, b.pitchLogErr, b.nPitch, ...
                100*b.spiralSignAgree, b.nSpiral); %#ok<AGROW>
        else
            L(end+1) = sprintf(['      yaw sense agrees %.0f%% (%d drops with both);  |yaw| sim/real median %.2f;  ' ...
                'tumble fraction error median %.2f'], 100*b.yawSignAgree, b.nYaw, b.yawRatio, b.tumbleFracErr); %#ok<AGROW>
        end
    end
    L(end+1) = sprintf('  release sensitivity: label changes with release for %.0f%% of seeds; end-descent spread median %.0f%%', ...
        100*agg.releaseLabelChange, 100*agg.releaseVdSpread);
    if ~isempty(noModel); L(end+1) = sprintf('  measured but no mass model (not flown): seed %s', mat2str(noModel)); end
    L(end+1) = ["  seed rel | sim label            | VdEnd sim real | glide sim real | pitch rpm sim  real " + ...
                "| yaw rpm sim  real | spiral sim  real | tumble sim real | kinematic label sim / real"];
    for i = 1:height(T)
        r = T(i,:);
        flag = "";  if r.trackPartial; flag = " (drop partial)"; end
        if ~r.ok; flag = " FAILED: " + r.err; end
        L(end+1) = sprintf(['  %4d %3d | %-20s | %5.2f %5.2f    | %5.1f %5.1f    | %6.0f %6.0f      ' ...
            '| %6.0f %6.0f    | %5.1f %5.1f     | %4.2f %4.2f       | %s / %s%s'], ...
            r.seed, r.release_deg, r.simLabel, r.VdEnd_sim, r.VdEnd_exp, r.glide_sim, r.glide_exp, ...
            r.pitch_sim, r.pitch_exp, r.yaw_sim, r.yaw_exp, r.spiral_sim, r.spiral_exp, ...
            r.tumbleFrac_sim, r.tumbleFrac_exp, r.kin_sim, r.kin_exp, flag); %#ok<AGROW>
    end
end

function plotComparison(T, runs, tracks, tNums, tDrops, rel, relDrop, outDir)
    col = lines(max(numel(rel), 2));
    % --- descent and glide (trajectory definitions): simulated vs measured ----
    f = figure('Visible', 'off', 'Position', [100 100 1600 420]);
    tl = tiledlayout(f, 1, 4, 'TileSpacing', 'compact');
    names = {'VdEnd', 'VdMid', 'glide', 'horizEnd'};
    labs  = {'end descent (m/s)', 'middle descent (m/s)', 'end glide angle (deg)', 'end horizontal speed (m/s)'};
    for p = 1:4
        ax = nexttile(tl);  hold(ax, 'on');  grid(ax, 'on');
        a = T.([names{p} '_exp']);  b = T.([names{p} '_sim']);
        lim = [0, max([a; b; 0.1], [], 'omitnan')*1.1];
        plot(ax, lim, lim, 'k:', 'HandleVisibility', 'off');
        for i = 1:numel(rel)
            w = T.release_deg == rel(i);
            scatter(ax, a(w), b(w), 28, col(i,:), 'filled', 'DisplayName', relName(rel(i), relDrop(i)));
        end
        xlim(ax, lim);  ylim(ax, lim);  axis(ax, 'square');
        xlabel(ax, ['measured ' labs{p}]);  ylabel(ax, ['simulated ' labs{p}]);
        if p == 1; legend(ax, 'Location', 'northwest'); end
    end
    title(tl, 'Real seeds: simulation vs measured drop, same definitions (validation only)');
    exportgraphics(f, fullfile(outDir, 'real_seeds_descent.png'), 'Resolution', 130);  close(f);

    % --- rates: the high-speed measurements, simulated vs measured -------------
    f = figure('Visible', 'off', 'Position', [100 100 1300 1150]);
    tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact');
    panels = {1, 'pitch', 'pitch rate, pitch drop (rpm)', true;
              1, 'spiral', 'spiral rate, pitch drop (rpm, +CCW from below)', false;
              2, 'yaw', 'yaw rate, yaw drop (rpm, +CCW from below)', true;
              2, 'tumbleFrac', 'tumble fraction, yaw drop', false};
    for p = 1:4
        ax = nexttile(tl);  hold(ax, 'on');  grid(ax, 'on');
        dr = panels{p,1};   nm = panels{p,2};   i = find(relDrop == dr, 1);
        if isempty(i); title(ax, [panels{p,3} ': not run']); continue; end
        w = T.release_deg == rel(i);
        a = T.([nm '_exp'])(w);  b = T.([nm '_sim'])(w);
        if panels{p,4} && strcmp(nm, 'pitch')
            ea = [a - T.pitchP25_exp(w), T.pitchP75_exp(w) - a];
            eb = [b - T.pitchP25_sim(w), T.pitchP75_sim(w) - b];
            errorbar(ax, a, b, eb(:,1), eb(:,2), ea(:,1), ea(:,2), 'o', 'Color', col(i,:), ...
                     'MarkerFaceColor', col(i,:), 'CapSize', 3);
        else
            scatter(ax, a, b, 30, col(i,:), 'filled');
        end
        v = [a; b];  v = v(isfinite(v));  if isempty(v); v = 1; end
        if any(v < 0) || any(strcmp(nm, {'yaw', 'spiral'}))
            m = max(abs(v))*1.1;  lim = [-m m];
        else
            lim = [0, max(v)*1.1 + eps];
        end
        if strcmp(nm, 'tumbleFrac'); lim = [0 1]; end
        plot(ax, lim, lim, 'k:');   xlim(ax, lim);  ylim(ax, lim);  axis(ax, 'square');
        if any(strcmp(nm, {'yaw', 'spiral'})); plot(ax, lim, [0 0], 'k-', lim*0, lim, 'k-', 'LineWidth', 0.3); end
        nb = nnz(isfinite(a) & isfinite(b));
        xlabel(ax, 'measured');  ylabel(ax, 'simulated');
        title(ax, sprintf('%s  (%d seeds with both)', panels{p,3}, nb));
    end
    title(tl, sprintf('High-speed rates: simulated (camera emulated) vs measured; %s', relLegend(rel, relDrop)));
    exportgraphics(f, fullfile(outDir, 'real_seeds_rates.png'), 'Resolution', 120);  close(f);

    % --- paths, side (height vs time) and top views, one tile per seed ---------
    sNums = unique([runs.seedNum]);
    for view = {'side', 'top'}
        f = figure('Visible', 'off', 'Position', [50 50 1500 1100]);
        tl = tiledlayout(f, 'flow', 'TileSpacing', 'tight');
        for s = sNums
            ax = nexttile(tl);  hold(ax, 'on');  box(ax, 'on');
            for i = 1:numel(rel)
                k = find(tNums == s & tDrops == relDrop(i), 1);     % this release's measured drop
                if ~isempty(k)
                    tr = tracks(k);  pale = 0.45*col(i,:) + 0.55;
                    if strcmp(view{1}, 'side'); plot(ax, tr.t, tr.pos(:,3), '.', 'Color', pale, 'MarkerSize', 4);
                    else; plot(ax, tr.pos(:,1) - tr.pos(1,1), tr.pos(:,2) - tr.pos(1,2), '.', 'Color', pale, 'MarkerSize', 4); end
                end
                r = runs([runs.seedNum] == s & [runs.releaseDeg] == rel(i));
                if isempty(r) || isempty(r.pos); continue; end
                z0 = r.pos(1,3);  zt = z0;  if ~isempty(k); zt = tracks(k).pos(1,3); end
                if strcmp(view{1}, 'side'); plot(ax, r.tq, r.pos(:,3) - z0 + zt, '-', 'Color', col(i,:), 'LineWidth', 1);
                else; plot(ax, r.pos(:,1) - r.pos(1,1), r.pos(:,2) - r.pos(1,2), '-', 'Color', col(i,:), 'LineWidth', 1); end
            end
            if strcmp(view{1}, 'top'); axis(ax, 'equal'); else; ylim(ax, [0, Inf]); end
            title(ax, sprintf('seed %d', s), 'FontSize', 8);  ax.FontSize = 7;
        end
        if strcmp(view{1}, 'side')
            title(tl, sprintf(['Lab z (m) vs time since release (s): measured drop (pale dots), simulated ' ...
                '(line, placed at the drop''s first point); %s'], relLegend(rel, relDrop)));
        else
            title(tl, sprintf('Horizontal path from the first point (m): measured (pale dots), simulated (line); %s', ...
                relLegend(rel, relDrop)));
        end
        exportgraphics(f, fullfile(outDir, sprintf('real_seeds_paths_%s.png', view{1})), 'Resolution', 110);
        close(f);
    end

    % --- kinematic labels: real vs simulated, per drop --------------------------
    pal  = seedModePalette();
    cols = {};  hdr = strings(0);
    for i = 1:numel(rel)
        cols(end+1, :) = {i, 'exp'};  hdr(end+1) = sprintf('%s drop: real', dnOf(relDrop(i))); %#ok<AGROW>
        cols(end+1, :) = {i, 'sim'};  hdr(end+1) = sprintf('sim (%d deg)', rel(i));            %#ok<AGROW>
    end
    f = figure('Visible', 'off', 'Position', [100 100 260*size(cols,1) 980]);
    ax = axes(f);  hold(ax, 'on');
    for a = 1:numel(sNums)
        for c = 1:size(cols, 1)
            r = T(T.seed == sNums(a) & T.release_deg == rel(cols{c,1}), :);
            if isempty(r); continue; end
            lbl = r.(['kin_' cols{c,2}])(1);
            j = find(strcmp(pal.names, char(lbl)), 1);
            if ~isempty(j); cc = pal.colors(j,:); elseif lbl == "mixed"; cc = [0.70 0.55 0.80]; else; cc = [0.9 0.9 0.9]; end
            rectangle(ax, 'Position', [c-0.5, a-0.5, 1, 1], 'FaceColor', cc, 'EdgeColor', 'w');
            txt = char(lbl);
            if strcmp(cols{c,2}, 'sim'); txt = sprintf('%s  (%s)', txt, r.simLabel(1)); end
            if strcmp(cols{c,2}, 'exp') && r.trackPartial(1); txt = [txt ' *']; end
            text(ax, c, a, txt, 'HorizontalAlignment', 'center', 'FontSize', 6.5, 'Interpreter', 'none');
        end
        if any(T.seed == sNums(a) & T.kinMatch == 1)
            text(ax, size(cols,1) + 0.6, a, char(strjoin(compose('%d', rel(arrayfun(@(i) ...
                any(T.seed == sNums(a) & T.release_deg == rel(i) & T.kinMatch == 1), 1:numel(rel)))), ',')), ...
                'FontSize', 6.5);
        end
    end
    set(ax, 'YDir', 'reverse', 'XTick', 1:size(cols,1), 'XTickLabel', hdr, ...
        'YTick', 1:numel(sNums), 'YTickLabel', compose('seed %d', sNums), 'FontSize', 8);
    xlim(ax, [0.5 size(cols,1) + 1.2]);  ylim(ax, [0.5 numel(sNums)+0.5]);
    title(ax, {'Kinematic label (classifyKinematicMode, same rule both sides)', ...
               'sim cells: (six-part label);  * = partial drop;  right: releases whose labels agree'});
    exportgraphics(f, fullfile(outDir, 'real_seeds_labels.png'), 'Resolution', 130);  close(f);
end

function s = dnOf(d)
    n = ["pitch", "yaw"];  s = n(d);
end
function s = relName(a, d)
    s = sprintf('%d deg vs %s drop', a, dnOf(d));
end

function plotReleaseCheck(runs, seeds, vSeeds, cfg, outDir)
% The video seeds drawn in the world at t = 0 and t = 0.3 s, each release: a check
% that the release attitude and the start of the drop are what was asked for.
    times = [0 0.3];   rel = unique([runs.releaseDeg]);
    f = figure('Visible', 'off', 'Position', [60 60 330*numel(rel)*numel(times) 300*numel(vSeeds)]);
    tl = tiledlayout(f, numel(vSeeds), numel(rel)*numel(times), 'TileSpacing', 'compact');
    for s = vSeeds(:).'
        sp = buildSeedParams(seeds([seeds.seedNum] == s).bsp, cfg);
        st = sp.strips;   com = sp.massParams.com_t(:,1);
        for a = rel
            r = runs([runs.seedNum] == s & [runs.releaseDeg] == a);
            for tt = times
                ax = nexttile(tl);  hold(ax, 'on');  grid(ax, 'on');  box(ax, 'on');
                if isempty(r) || isempty(r.x); continue; end
                x = interp1(r.t, r.x, min(tt, r.t(end)));
                q = x(4:7).' / norm(x(4:7));   R = quatToRotm(q);   p0 = x(1:3).';
                for i = 1:numel(st.chord)
                    c = [st.xgc_body(i); st.ygc_body(i); st.zgc_body(i)] - com;
                    cd = st.chordDir(:,i) * st.chord(i)/2;   sd = st.spanDir(:,i) * st.dz(i)/2;
                    Cb = [c-cd-sd, c+cd-sd, c+cd+sd, c-cd+sd];
                    Cw = R*Cb + p0;
                    fill3(ax, Cw(1,:), Cw(3,:), Cw(2,:), [0.55 0.7 0.85], 'EdgeColor', [0.2 0.2 0.3]);
                end
                nW = R*[0;1;0];   L = 0.6*sum(st.dz);
                quiver3(ax, p0(1), p0(3), p0(2), nW(1)*L/2, nW(3)*L/2, nW(2)*L/2, 0, 'r', 'LineWidth', 1.2);
                axis(ax, 'equal');  view(ax, 30, 18);
                xlim(ax, p0(1) + [-1 1]*L);  ylim(ax, p0(3) + [-1 1]*L);  zlim(ax, p0(2) + [-1 1]*L);
                w = r.x(1, 11:13);
                title(ax, sprintf('seed %d, %d deg, t = %.1f s  (w0 = [%g %g %g] rad/s)', s, a, tt, w), ...
                      'FontSize', 7);
                xlabel(ax, 'X');  ylabel(ax, 'Z');  zlabel(ax, 'Y up');  ax.FontSize = 7;
            end
        end
    end
    title(tl, 'Release check: the seed at t = 0 and 0.3 s (red = plate normal, body y)');
    exportgraphics(f, fullfile(outDir, 'real_seeds_release_check.png'), 'Resolution', 110);  close(f);
end

function s = relLegend(rel, relDrop)
    names = {'blue', 'orange', 'yellow', 'purple', 'green', 'cyan', 'red'};
    dn = {'pitch drop', 'yaw drop'};
    s = strjoin(arrayfun(@(i) sprintf('%d deg vs %s = %s', rel(i), dn{relDrop(i)}, names{min(i, numel(names))}), ...
                1:numel(rel), 'UniformOutput', false), ', ');
end
