%% Seed dynamics test suite (3D MODEL) -- one-click sweep runner
% THE one-click run: after ANY change to the model, edit the configuration block
% below and run the file, and every output is regenerated in one timestamped,
% git-stamped run folder. (It began as the shape3d counterpart of the planar suite,
% now archived in archive/planar/testing/runSeedTestSuite.m.)
%
% PROFILES: cfg.profile = 'full' (every stage at full resolution, with videos: the
% baselines) or 'quick' (no videos, coarse grids and sweeps, same physics and
% tolerances: a fast look after a change). Quick and full numbers are not
% comparable; the profile is in the run-folder name and the tracking history.
%
% WHAT IT RUNS (each stage can be switched off in section 1):
%   0. REGRESSION TESTS -- testing/runRegressionTests: every pass/fail check
%                          (minimal_imp equivalence, planar-core equivalence,
%                          curved mass, the physics terms, the paper metrics, the
%                          archive guard). ALWAYS ONLY WARNS: a failure is reported
%                          at the top of summary_3D.txt and the run carries on.
%   A. TWIST sweep      -- spanwise geometric pitch, 0..35 deg tip, centred nut,
%                          released LEVEL (cfg.q0Twist) so the spin-up is the
%                          shape's doing and not the release tilt's.
%                          One ANIMATION per case.
%   B. CURVATURE sweep  -- spanwise dihedral, two families, centred nut, released
%                          at cfg.q0. One ANIMATION per case.
%   C. SWEEP SUITE      -- the same nine groups the 2D suite runs (nut mass, nut
%                          chord/span/diagonal position, initial pitch, initial
%                          roll, initial yaw spin, one-sided lift/drag asymmetry,
%                          strip-count convergence), through the SAME
%                          seedTestCases / runOneSeedCase helpers, only with
%                          shapeModel = 'shape3d'. Per-case .fig/.png/.mat and a
%                          per-group overlay, exactly as in 2D, so a group can be
%                          laid next to its planar twin.
%   D. CoM MOVEMENT     -- the three scripted moving-nut scenarios, exercising the
%                          time-varying mass path (nutPos_t -> com_t, I_G_t,
%                          I_G_dot_t) under the 3D model. One ANIMATION each.
%   E. MODE GRID        -- chord x span nut-position map on OUR seed, 3D model.
%                          Open it with testing/tools/pickModeGridRuns.m to click
%                          cells and animate them.
%   F. PAPER COMPARISON -- ON BY DEFAULT. Hou et al. (2025): their plate, their
%                          parameter window, their release, the five published
%                          anchor cases and the phase map, scored against the
%                          digitised Fig. 2a.
%   G. REAL SEEDS       -- the 29 CT-fitted seeds (loadRealSeeds: fitted plates +
%                          fitted mass, CoM and inertia), each released from 10 m,
%                          flat and at 135 deg about the span, no spin, and compared
%                          with its measured drop (loadSeedKinematics: flat <-> the
%                          yaw drop, 135 deg <-> the pitch drop; 59.94 fps) through
%                          one position-only metric function (computePathMetrics):
%                          descent speed, glide angle, helix radius/period, path
%                          class. runRealSeedSet3D does the work; outputs in
%                          <run>/real_seeds/. Validation only -- nothing is fitted.
%                          Skipped with a warning if either data file is absent.
%
% MODE LABELS: the six-part classifier (classifySeedMode; definitions in
% testing/classifier/MODE_DEFINITIONS.md) is the label in every stage. Stage F
% also scores the paper-vocabulary classifier (classifyPaperMode) as a cross-check.
%
% TRACKED NUMBERS (stages 0, E, F and G): regression pass count, paper agreement,
% non-physical fraction, the span-tilt distribution of revolvers, and the real-seed
% comparison (descent-speed error and rank correlation, glide error, path-class
% agreement, release sensitivity). Written to
% <run>/tracking_3D.txt, and one row per run is merged into
% <outPath>/tracking_history_3D.csv (appendTrackingRow) so runs can be compared.
% Run folders are named <timestamp>_<githash>_3D_<label>_<profile>, under model_test_results/
% (git-ignored outputs). Stage F also writes paper_comparison_3D.png: ours vs the
% digitised Fig. 2a, with every disagreeing cell outlined.
%
% WHY IT EXISTS: to turn physics terms off and see what happens. Every stage runs
% with the SAME switch overrides, applied through cfg so buildSeedParams warns if
% a switch does not exist in this model rather than silently ignoring it. Give
% each configuration a label and the run folders can be diffed directly.
%
% COST: the animations dominate the wall clock, not the integrations. Stages A/B/D
% render ~35 videos; cfg.animWindow keeps each one to the last few seconds of the
% flight (where the settled behaviour is) rather than the whole drop. Set
% cfg.animate = false for a numbers-only run.
%
% Body axes: x = chord, y = normal, z = span.
% Section-organised and free of local functions, so it saves as an .mlx cleanly.

%% 1. Configuration  -- EDIT HERE
% Paths: find the repo root (the folder holding seedPaths.m) above this file;
% seedPaths puts the model code on the path. See seedPaths.m.
here = fileparts(mfilename('fullpath'));  if isempty(here); here = pwd; end
while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
addpath(here);  P = seedPaths(here);
root = P.root;
% Run folders (and tracking_history_3D.csv) go beside the baseline snapshots, in
% the repo's git-ignored model_test_results/ (P.results). The Outputs folder beside the
% repo is for paper/presentation material only.
outPath = string(P.results);

% --- Profile: 'full' (baselines, with videos) or 'quick' (fast check) -------
cfg.profile = 'full';

% --- Label this configuration (goes in the run folder name) ---------------
cfg.label = 'all_enabled';           % e.g. 'noKirchhoff', 'LEVon', 'noEdgeDrag'

% --- PHYSICS SWITCHES -- the point of this suite --------------------------
% Set a field to override the builder default; COMMENT IT OUT to use the default.
% Whatever is left at default is recorded in the manifest, read off a built seed,
% so a run always says which physics it actually used.
sw = struct();
% sw.enableAddedMassRate   = false;   % Adot*v      (APW eqs. 6.1-6.2 cross terms)
% sw.enableAddedMassMoment = false;   % v x (A v)   (APW eq. 6.3, the Munk moment)
% sw.addedMassMomentMode   = 'full';  % default 'residual': minus the in-section part
% sw.enableAddedMassCoupling = false; % off-centre added-mass coupling (Kirchhoff 6x6)
% sw.addedMassCouplingForm = 'oneSided'; % minimal_imp's form; default 'symmetric'
% sw.enableEdgeDrag        = false;   % tip crossflow drag
sw.enableLEV             = true;    % leading-edge-vortex vortex lift
sw.levApplicationPoint   = 'forward';
% sw.lev = struct('rossbyDefinition','geometric');

% --- Which stages to run --------------------------------------------------
cfg.runRegression = true;      % stage 0: the pass/fail regression tests (warn only)
cfg.runTwist      = true;
cfg.runCurvature  = true;
cfg.runSweeps     = true;      % the nine 2D-parity groups
cfg.runComMove    = true;      % moving-nut scenarios
cfg.runModeGrid   = true;
cfg.runPaperGrid  = true;      % ON by default -- the comparison that matters
cfg.runRealSeeds  = true;      % stage G: the measured seeds vs their tracked drops

% --- Animations (stages A, B, D) ------------------------------------------
cfg.animate           = true;
cfg.animWindow        = Inf;     % seconds animated, counted back from the END (Inf = all)
cfg.animFps           = 20;
cfg.animPlaybackSpeed = 0.25;  % <1 = slow motion, so a fast spin is actually visible
cfg.animShowVels      = false; % per-strip wind arrows in the zoom panel (slow)

% --- Baseline seed geometry / material (our working seed) -----------------
cfg.spanLength  = 0.050;   cfg.chordLength = 0.015;   cfg.thickness = 0.002;
cfg.bulkDensity = 65;      cfg.numStrips   = 10;      cfg.tSamples  = 0;
cfg.nutMass     = 75e-6;   cfg.nutPos      = [0;0;0];
cfg.rhoFluid    = 1.225;   cfg.g = 9.81;
cfg.shapeModel  = 'shape3d';

% --- Simulation -----------------------------------------------------------
cfg.tspan = [0 12];   cfg.odeRelTol = 1e-6;   cfg.odeAbsTol = 1e-8;
cfg.metricOpts.windowStartFrac = 0.5;   cfg.metricOpts.convergeTol = 0.20;
cfg.seedModeThresholds = defaultSeedModeThresholds();  % six-part classifier (of record)
% Every mode-grid run appends one row of tracked numbers (paper agreement,
% non-physical fraction, revolver span tilt) to this file, so runs can be compared
% over time:
cfg.trackingFile = fullfile(char(outPath), 'tracking_history_3D.csv');

% --- Shape sweep settings (stages A, B) -----------------------------------
cfg.tipDeg    = [0 5 10 15 20 25 30 35];      % twist / curvature tip angle (deg)
cfg.q0        = axisAngleToQuat([0;0;1], pi/6);  % release for curvature, CoM move, our grid
% TWIST releases LEVEL. A twisted seed already carries a built-in geometric angle
% of attack that varies along the span, so adding a pitched release confounds the
% two: the spin-up would be partly the shape and partly the initial tilt, and the
% 0 deg row would not be the flat reference it is meant to be.
cfg.q0Twist   = [1;0;0;0];
cfg.omega0    = [0;0;0];

% --- Sweep-suite settings (stage C) -- same values as the 2D suite ---------
cfg.sweepTspan    = [0 5];      % 2D suite uses 5 s; kept so groups compare directly
cfg.nIncr         = 5;          % increments per numeric sweep
cfg.nutMassFrac   = 0.20;       % nut mass +/- 20%
cfg.nutPosMaxFrac = 1.20;       % nut position 0 .. 120% of half-dimension
cfg.tiltMaxDeg    = 45;         % pitch / roll release tilt, -45 .. +45 deg
cfg.yawSpinMin    = 1;          % initial spin about the plate normal (rad/s)
cfg.yawSpinMax    = 5;
cfg.asymFactor    = 0.5;        % one-sided lift/drag multiplier
cfg.stripCounts   = [1 5 10 20];% strip-convergence counts
cfg.groups = struct('nutMass',true, 'nutChord',true, 'nutSpan',true, 'nutDiag',true, ...
                    'pitch',true, 'roll',true, 'yawSpin',true, 'asymmetry',true, ...
                    'stripConv',true);
cfg.savePng = true;   cfg.saveOverlay = true;

% --- CoM movement settings (stage D) --------------------------------------
cfg.comDwell    = 1.0;    % pause held at each nut waypoint (s)
cfg.comMove     = 0.8;    % transition time between waypoints (s)
cfg.comDt       = 0.02;   % dense nut-path / mass-sample step (s)
cfg.comSpanMax  = 1.0;    % scenario 1 amplitude, x half-span
cfg.comChordMax = 1.0;    % scenario 2 amplitude, x half-chord

% --- Mode grid + paper grid (stages E, F) ---------------------------------
cfg.gridN     = 20;                            % mode grid is gridN x gridN
cfg.gridMax   = 1.5;                           % nut offset range, in chord/span units
cfg.paperNX   = 13;   cfg.paperNY = 8;         % paper-window grid resolution

% --- Real seeds (stage G) ---------------------------------------------------
cfg.realSeedFile    = P.seedMassShape;   % CT-fitted plates + mass/CoM/inertia per seed
cfg.trackFile       = P.seedKinematics;  % measured pitch and yaw drops (stereo + high speed)
cfg.trackFps        = 59.94;             % camera frame rate (each drop carries its own)
cfg.realSeeds       = [];                % [] = all; the quick profile uses a subset
cfg.realCalibration = 'both';            % 'both' (nut + wing scaled to measured mass);
                                         % run 'nutOnly' as a SEPARATE labelled run
cfg.realSubStrips   = 1;                 % strips per plate (1 is converged to 0.25%)
cfg.realReleasesDeg = [0 135];           % release attitude about the span (deg)
cfg.realReleaseDrop = [2 1];             % ...compared with: 0 deg -> yaw drop (2), 135 deg -> pitch drop (1)
cfg.realReleaseOmega = [0 2];            % initial pitch rate about the span per release (rad/s);
                                         % the pitch drop's real value is unknown
cfg.realAddNoise    = true;              % add each drop's own 1-sigma to the model's samples
cfg.realDropHeight  = 10;                % release height (m)
cfg.realTimeCap     = 60;                % s; a drop that has not landed by then stops
cfg.realWindowStart = 1.5;               % m fallen before the comparison window
cfg.realSeedVideos  = false;             % true = animate EVERY seed (slow)
cfg.realVideoSeeds  = [10 9 5 24];      % animated at both releases with the measured drop
                                         % overlaid (+ a release-check figure); full profile only

%% 2. Apply the switch overrides and the profile, build the run folder
fn = fieldnames(sw);
for k = 1:numel(fn);  cfg.(fn{k}) = sw.(fn{k});  end

% QUICK profile: the same physics, tolerances and run lengths (so labels still
% mean the same), on fewer cases and coarser grids, and no videos.
switch lower(cfg.profile)
    case 'full'
    case 'quick'
        cfg.animate     = false;
        cfg.tipDeg      = [0 10 20 30];
        cfg.nIncr       = 3;
        cfg.stripCounts = [5 10];
        cfg.gridN       = 8;
        cfg.paperNX     = 7;    cfg.paperNY = 4;
        cfg.realSeeds   = [10 18 9 20 5 24];   % 2 helix, 2 near-straight, 2 gliders
        cfg.realVideoSeeds = [];
    otherwise
        error('runSeedTestSuite3D:profile', 'cfg.profile must be ''full'' or ''quick''.');
end

timestamp = char(datetime('now','Format','yyyy-MM-dd_HHmmss'));
[gst, gh] = system(sprintf('git -C "%s" rev-parse --short HEAD', root));
gh = strtrim(gh);  if gst ~= 0 || isempty(gh) || contains(gh, ' '); gh = 'nogit'; end
[~, gd] = system(sprintf('git -C "%s" status --porcelain --untracked-files=no', root));
if ~isempty(strtrim(gd)); gh = [gh '-dirty']; end
% <timestamp>_<githash>_3D_<label>_<profile>: the hash pins the code
runDir = fullfile(char(outPath), sprintf('%s_%s_3D_%s_%s', timestamp, gh, cfg.label, ...
                                         lower(cfg.profile)));
mkdir(runDir);

% Mode labels: the six-part classifier (classifySeedMode) everywhere.
so = cfg.metricOpts;   so.spanLength = cfg.spanLength;
so.flipHysteresisTurns = cfg.seedModeThresholds.flipHysteresisTurns;

xh = cfg.spanLength/2;   yh = cfg.chordLength/2;   hs = xh;   hc = yh;
baseBsp.seedShape     = polyshape([-xh, xh, xh, -xh], [-yh, -yh, yh, yh]);
baseBsp.seedDensity   = cfg.bulkDensity * cfg.thickness;
baseBsp.seedThickness = cfg.thickness;
baseBsp.numStrips     = cfg.numStrips;

aopt = struct('window',cfg.animWindow, 'fps',cfg.animFps, ...
              'playbackSpeed',cfg.animPlaybackSpeed, 'showSeedVels',cfg.animShowVels);

% Record the physics ACTUALLY in force, read off a built seed rather than assumed.
bspProbe = baseBsp;  bspProbe.tSamples = 0;
bspProbe.nutPos_t = [0;0;0];  bspProbe.nutMass_t = cfg.nutMass;
spProbe = buildSeedParams(bspProbe, cfg);
effSwitches = struct('enableEdgeDrag', spProbe.enableEdgeDrag, ...
                     'enableAddedMassRate', spProbe.enableAddedMassRate, ...
                     'enableAddedMassMoment', spProbe.enableAddedMassMoment, ...
                     'addedMassMomentMode', spProbe.addedMassMomentMode, ...
                     'enableAddedMassCoupling', spProbe.enableAddedMassCoupling, ...
                     'addedMassCouplingForm', spProbe.addedMassCouplingForm, ...
                     'enableLEV', spProbe.enableLEV, ...
                     'levApplicationPoint', spProbe.levApplicationPoint, ...
                     'rossbyDefinition', spProbe.lev.rossbyDefinition);
fprintf('\n=== 3D test suite: %s ===\n', runDir);
fprintf('physics in force: edgeDrag %d, addedMassRate %d, addedMassMoment %d (%s), coupling %d (%s), LEV %d (%s, %s)\n', ...
        effSwitches.enableEdgeDrag, effSwitches.enableAddedMassRate, ...
        effSwitches.enableAddedMassMoment, effSwitches.addedMassMomentMode, ...
        effSwitches.enableAddedMassCoupling, effSwitches.addedMassCouplingForm, effSwitches.enableLEV, ...
        effSwitches.levApplicationPoint, effSwitches.rossbyDefinition);

summary = strings(0,1);
summary(end+1) = sprintf('3D test suite  %s  git %s  label=%s  profile=%s', timestamp, gh, ...
                         cfg.label, lower(cfg.profile)); %#ok<*SAGROW>
summary(end+1) = "mode labels: six-part classifier (classifySeedMode) [flip/revolution/attitude/path/regularity]";
summary(end+1) = sprintf('physics: edgeDrag %d, rate %d, moment %d (%s), coupling %d (%s), LEV %d (%s, %s)', ...
        effSwitches.enableEdgeDrag, effSwitches.enableAddedMassRate, ...
        effSwitches.enableAddedMassMoment, effSwitches.addedMassMomentMode, ...
        effSwitches.enableAddedMassCoupling, effSwitches.addedMassCouplingForm, effSwitches.enableLEV, ...
        effSwitches.levApplicationPoint, effSwitches.rossbyDefinition);

%% 2b. Stage 0 -- REGRESSION TESTS (always only WARNS)
% Every pass/fail check, first, so a run's summary opens with whether the model
% still passes them. A failure is a warning, never a stop: a test that starts to
% fail after a physics change may be exactly the point (e.g. the minimal_imp
% offset cases, which WARN until the added-mass coupling is in).
regress = struct('nPass', NaN, 'nTotal', NaN, 'nWarn', NaN);
if cfg.runRegression
    fprintf('\n--- 0. regression tests ---\n');
    addpath(fullfile(root, 'testing'));
    [regT, regress] = runRegressionTests();
    writetable(regT, fullfile(runDir, 'regression_3D.csv'));
    fid = fopen(fullfile(runDir, 'regression_3D.txt'), 'w');
    fprintf(fid, '%s\n', regress.lines);   fclose(fid);
    if regress.nPass < regress.nTotal
        warning('runSeedTestSuite3D:regression', ...
                '%d of %d regression checks FAIL -- see regression_3D.txt. Continuing.', ...
                regress.nTotal - regress.nPass, regress.nTotal);
    end
    summary = [summary(:); ""; regress.lines];
end

%% 3. Stage A -- TWIST sweep (+ one animation per case)
twist = struct('tipDeg',[], 'mode',strings(0,1), 'descent',[], 'vSpin',[], 'cone',[]);
if cfg.runTwist
    fprintf('\n--- A. twist sweep ---\n');
    twDir = fullfile(runDir, 'twist_3D');   mkdir(twDir);
    nT = numel(cfg.tipDeg);
    tw_mode = strings(nT,1);  tw_parts = strings(nT,1);
    tw_desc = nan(nT,1);  tw_vs = nan(nT,1);  tw_cone = nan(nT,1);
    for j = 1:nT
        kt = deg2rad(cfg.tipDeg(j))/hs;
        bb = baseBsp;  bb.twist = @(z) kt .* z;      % anti-symmetric twist
        nm = sprintf('twist_%02ddeg', cfg.tipDeg(j));
        r = runSingleMode(nm, [0;0;0], cfg.q0Twist, cfg.omega0, cfg, bb);
        tw_mode(j) = string(r.mode);   tw_parts(j) = string(r.parts);
        tw_desc(j) = r.metrics.descentSpeed;
        tw_vs(j)   = r.metrics.verticalSpinMag;  tw_cone(j) = r.metrics.coneAngleDeg;
        if cfg.animate
            ao = aopt;  ao.modeLabel = sprintf('%s [%s]', r.mode, r.parts);
            animateCaseVideo(r.t, r.x, r.seedParams, nm, twDir, ao);
        end
    end
    twist = struct('tipDeg',cfg.tipDeg, 'mode',tw_mode, 'parts',tw_parts, ...
                   'descent',tw_desc, 'vSpin',tw_vs, 'cone',tw_cone);
    save(fullfile(runDir,'twist_sweep_3D.mat'), 'twist', 'cfg', 'effSwitches');
    summary(end+1) = "";
    summary(end+1) = "TWIST sweep (tip deg -> mode [parts], descent, vSpin, cone)";
    for j = 1:nT
        summary(end+1) = sprintf('  %2d  %-18s [%-12s] %6.2f %7.2f %6.1f', cfg.tipDeg(j), ...
                                 tw_mode(j), tw_parts(j), tw_desc(j), tw_vs(j), tw_cone(j));
    end
end

%% 4. Stage B -- CURVATURE sweep, two families (+ one animation per case)
curv = struct();
if cfg.runCurvature
    fprintf('\n--- B. curvature sweep ---\n');
    cvDir = fullfile(runDir, 'curvature_3D');   mkdir(cvDir);
    nC = numel(cfg.tipDeg);
    cv_mode = strings(nC,2);  cv_parts = strings(nC,2);
    cv_desc = nan(nC,2);  cv_vs = nan(nC,2);  cv_comY = nan(nC,2);
    famName = {'bowl','oneSide'};
    for fam = 1:2
        for j = 1:nC
            kc = deg2rad(cfg.tipDeg(j))/hs;
            bb = baseBsp;
            if fam == 1
                bb.curvature = @(s) kc .* s;                 % symmetric bowl
            else
                bb.curvature = @(s) (s > 0) .* kc .* s;      % one side only
            end
            nm = sprintf('%s_%02ddeg', famName{fam}, cfg.tipDeg(j));
            r = runSingleMode(nm, [0;0;0], cfg.q0, cfg.omega0, cfg, bb);
            cv_mode(j,fam) = string(r.mode);   cv_parts(j,fam) = string(r.parts);
            cv_desc(j,fam) = r.metrics.descentSpeed;
            cv_vs(j,fam)   = r.metrics.verticalSpinMag;
            cv_comY(j,fam) = r.seedParams.massParams.com_t(2,1);
            if cfg.animate
                ao = aopt;  ao.modeLabel = sprintf('%s [%s]', r.mode, r.parts);
                animateCaseVideo(r.t, r.x, r.seedParams, nm, cvDir, ao);
            end
        end
    end
    curv = struct('tipDeg',cfg.tipDeg, 'family',{famName}, 'mode',cv_mode, ...
                  'parts',cv_parts, 'descent',cv_desc, 'vSpin',cv_vs, 'comY',cv_comY);
    save(fullfile(runDir,'curvature_sweep_3D.mat'), 'curv', 'cfg', 'effSwitches');
    summary(end+1) = "";
    summary(end+1) = "CURVATURE sweep (tip deg -> bowl mode [parts] descent | oneSide mode [parts] descent)";
    for j = 1:nC
        summary(end+1) = sprintf('  %2d  %-18s [%-28s] %6.2f | %-18s [%-28s] %6.2f', ...
            cfg.tipDeg(j), cv_mode(j,1), cv_parts(j,1), cv_desc(j,1), ...
            cv_mode(j,2), cv_parts(j,2), cv_desc(j,2));
    end
end

%% 5. Stage C -- SWEEP SUITE: the nine groups the 2D suite runs
% Built from the SAME seedTestCases / runOneSeedCase helpers as
% testing/planar/runSeedTestSuite.m -- the only difference is cfg.shapeModel, so
% any divergence from the planar run is the 3D physics and nothing else. Output
% layout mirrors the 2D suite (per-group subfolder, per-case .mat/.fig/.png, a
% group overlay) so the two runs can be opened side by side.
if cfg.runSweeps
    fprintf('\n--- C. sweep suite (2D-parity groups) ---\n');
    swDir = fullfile(runDir, 'sweeps_3D');   mkdir(swDir);
    scfg = cfg;   scfg.tspan = cfg.sweepTspan;
    [cases, swBsp] = seedTestCases(scfg);
    swBaseSp = buildSeedParams(swBsp, scfg);
    fprintf('  %d cases across enabled groups\n', numel(cases));
    swResults = [];
    for k = 1:numel(cases)
        cs = cases(k);
        fprintf('  [%2d/%2d] %-10s %-24s ... ', k, numel(cases), cs.group, cs.label);
        r = runOneSeedCase(cs, swBaseSp, swBsp, scfg);
        fprintf('%s\n', r.status);
        caseDir = fullfile(swDir, r.group);
        if ~exist(caseDir,'dir'); mkdir(caseDir); end
        result = r; %#ok<NASGU>
        save(fullfile(caseDir, [r.label '.mat']), 'result');
        if ~isempty(r.x)
            fig = plotSeedCaseTrajectory(r, 'off');
            savefig(fig, fullfile(caseDir, [r.label '.fig']));
            if cfg.savePng
                exportgraphics(fig, fullfile(caseDir, [r.label '.png']), 'Resolution',150);
            end
            close(fig);
        end
        swResults = [swResults; r]; %#ok<AGROW>
    end
    if cfg.saveOverlay
        gNames = unique({swResults.group}, 'stable');
        for gi = 1:numel(gNames)
            gRes = swResults(strcmp({swResults.group}, gNames{gi}));
            fig  = plotGroupOverlay(gRes, gNames{gi}, 'off');
            savefig(fig, fullfile(swDir, gNames{gi}, '_overlay.fig'));
            if cfg.savePng
                exportgraphics(fig, fullfile(swDir, gNames{gi}, '_overlay.png'), 'Resolution',150);
            end
            close(fig);
        end
    end
    sweepSummary = struct('group',{swResults.group}, 'label',{swResults.label}, ...
                          'status',{swResults.status}, 'sweepVal',{swResults.sweepVal}, ...
                          'descended',{swResults.descended});
    save(fullfile(runDir,'sweep_suite_3D.mat'), 'sweepSummary', 'scfg', 'effSwitches');
    nBad = sum(~strcmp({swResults.status}, 'OK'));
    fprintf('  %d cases, %d not OK\n', numel(swResults), nBad);
    summary(end+1) = "";
    summary(end+1) = sprintf('SWEEP SUITE -- %d cases, %d not OK', numel(swResults), nBad);
    summary(end+1) = sprintf('  %-11s %-24s %-10s %s', 'group','label','status','descended');
    for k = 1:numel(swResults)
        summary(end+1) = sprintf('  %-11s %-24s %-10s %d', swResults(k).group, ...
                                 swResults(k).label, swResults(k).status, swResults(k).descended);
    end
end

%% 6. Stage D -- CoM MOVEMENT scenarios (+ one animation each)
% The only stage that exercises the TIME-VARYING mass path under the 3D model:
% a dense nutPos_t schedule drives com_t / I_G_t / I_G_dot_t, and the I_G_dot*w
% term in rotationDynamics goes live. Each dwell is classified once the seed has
% settled into it (the last 55% of the dwell), so the scenario reads as a
% sequence of modes rather than one averaged blur.
%
% CAVEAT (unchanged from the planar version): sliding an internal mass on a
% free-flying body is not momentum-rigorous here -- the model prescribes where the
% CoM sits in the body, but adds no reaction from the internal mass's motion.
if cfg.runComMove
    fprintf('\n--- D. CoM movement ---\n');
    cmDir = fullfile(runDir, 'com_movement_3D');   mkdir(cmDir);
    clear scen
    scen(1) = struct('name','S1_spanwise_sweep', ...
        'pos',{{[0;0;0],[0;0;+cfg.comSpanMax*hs],[0;0;0],[0;0;-cfg.comSpanMax*hs],[0;0;0]}});
    scen(2) = struct('name','S2_chordwise_sweep', ...
        'pos',{{[0;0;0],[+cfg.comChordMax*hc;0;0],[0;0;0],[-cfg.comChordMax*hc;0;0],[0;0;0]}});
    scen(3) = struct('name','S3_glide_spin_dive', ...
        'pos',{{[0.8*hc;0;0],[0;0;0],[0;0;1.2*hs],[1.5*hc;0;0]}});
    cmOde = odeset('RelTol',cfg.odeRelTol,'AbsTol',cfg.odeAbsTol);
    summary(end+1) = "";
    summary(end+1) = "CoM MOVEMENT (scenario -> settled mode at each nut waypoint)";
    for si = 1:numel(scen)
        posList = [scen(si).pos{:}];
        dwell   = cfg.comDwell * ones(1, size(posList,2));
        [tD, nutPos, eventT, dwellInt] = buildComPath(posList, dwell, cfg.comMove, cfg.comDt);
        bb = baseBsp;  bb.tSamples = tD;  bb.nutPos_t = nutPos;
        bb.nutMass_t = cfg.nutMass * ones(size(tD));
        sp  = buildSeedParams(bb, cfg);
        rhs = seedRHS(sp);
        x0  = [zeros(3,1); cfg.q0; zeros(3,1); cfg.omega0];
        [t, x] = ode45(@(tt,xx) rhs(tt,xx,sp), [tD(1) tD(end)], x0, cmOde);
        dwellModes = strings(size(dwellInt,1),1);
        soD = so;  soD.windowStartFrac = 0;          % the dwell slice IS the window
        for i = 1:size(dwellInt,1)
            sel = t >= dwellInt(i,1)+0.45*(dwellInt(i,2)-dwellInt(i,1)) & t <= dwellInt(i,2);
            if nnz(sel) >= 8
                dwellModes(i) = string(classifySeedMode( ...
                    computeSeedModeMetrics(t(sel), x(sel,:), soD), cfg.seedModeThresholds));
            else
                dwellModes(i) = "(short)";
            end
        end
        save(fullfile(cmDir,[scen(si).name '.mat']), 't','x','tD','nutPos','eventT', ...
             'dwellInt','dwellModes','cfg','effSwitches');
        fprintf('  %-20s %.1f s, final height %+.3f m, modes: %s\n', scen(si).name, ...
                tD(end), x(end,2), strjoin(cellstr(dwellModes),' -> '));
        summary(end+1) = sprintf('  %-20s %s', scen(si).name, strjoin(cellstr(dwellModes),' -> '));
        if cfg.animate
            ao = aopt;  ao.window = Inf;  ao.eventTimes = eventT;   % the whole scripted motion
            ao.modeLabel = strjoin(cellstr(dwellModes), ' -> ');
            animateCaseVideo(t, x, sp, scen(si).name, cmDir, ao);
        end
    end
end

%% 7. Stage E -- MODE GRID on our seed (3D model), six-part classifier
% Labels: classifySeedMode (testing/classifier/MODE_DEFINITIONS.md). Tracked
% numbers (summarizeModeGrid): non-physical fraction and the span tilt of revolvers.
gridTrack = [];
if cfg.runModeGrid
    fprintf('\n--- E. mode grid (our seed, 3D) ---\n');
    chordFrac = linspace(0, cfg.gridMax, cfg.gridN);
    spanFrac  = linspace(0, cfg.gridMax, cfg.gridN);
    c = cfg.chordLength;  S = cfg.spanLength;
    pal = seedModePalette();
    modeList = pal.names;   modeCol = pal.colors;
    ths = cfg.seedModeThresholds;
    odeOpts = odeset('RelTol',cfg.odeRelTol,'AbsTol',cfg.odeAbsTol);
    total = cfg.gridN^2;  nXg = cfg.gridN;
    gLab = repmat({'failed'}, total, 1);  gParts = repmat({''}, total, 1);
    gTilt = nan(total,1);  gRev = false(total,1);
    gDesc = nan(total,1);  gVs = nan(total,1);  gCone = nan(total,1);
    try if isempty(gcp('nocreate')); parpool('local'); end; catch; end
    tGrid = tic;
    parfor k = 1:total
        iz = floor((k-1)/nXg)+1;   ix = mod(k-1,nXg)+1;
        b = baseBsp;  b.tSamples = 0;
        b.nutPos_t = [chordFrac(ix)*c; 0; spanFrac(iz)*S];  b.nutMass_t = cfg.nutMass;
        lbl = 'failed';  prt = '';  tilt = NaN;  rev = false;
        d = NaN;  v = NaN;  cn = NaN;
        try
            sp  = buildSeedParams(b, cfg);
            rhs = seedRHS(sp);
            x0  = [zeros(3,1); cfg.q0; zeros(3,1); cfg.omega0];
            [t, x] = ode45(@(tt,xx) rhs(tt,xx,sp), cfg.tspan, x0, odeOpts);
            if all(isfinite(x(:)))
                sm = computeSeedModeMetrics(t, x, so);
                [lbl, p] = classifySeedMode(sm, ths);
                prt  = sprintf('%s/%s/%s/%s/%s', p.flip, p.revolution, p.attitude, ...
                               p.path, p.regularity);
                tilt = sm.absSpanTiltDeg;   rev = ~strcmp(p.revolution, 'none');
                d = sm.descentSpeed;  v = sm.verticalSpinMag;  cn = sm.coneAngleDeg;
            end
        catch
        end
        gLab{k} = lbl;  gParts{k} = prt;  gTilt(k) = tilt;  gRev(k) = rev;
        gDesc(k) = d;   gVs(k) = v;     gCone(k) = cn;
    end
    rs = @(v) reshape(v, nXg, cfg.gridN).';
    modeName  = string(rs(gLab));
    partsGrid = string(rs(gParts));
    [~, modeIdx]    = ismember(modeName, string(modeList));
    gridMetrics = struct('descentSpeed',rs(gDesc), 'verticalSpinMag',rs(gVs), ...
                         'coneAngleDeg',rs(gCone), 'absSpanTiltDeg',rs(gTilt), ...
                         'revolving',rs(gRev));
    fprintf('  %d cells in %.0f s\n', total, toc(tGrid));

    gridTrack = summarizeModeGrid(modeName, gridMetrics.absSpanTiltDeg, gridMetrics.revolving);
    % q0/omega0 saved top-level too: the form planar/pickModeGridRuns.m reads, so
    % this file can be handed straight to the picker. modeList/modeCol are saved
    % so the picker draws the six-part classifier's names and colours.
    q0 = cfg.q0;   omega0 = cfg.omega0; %#ok<NASGU>
    save(fullfile(runDir,'mode_grid_3D.mat'), 'modeIdx','modeName','modeList','modeCol', ...
         'partsGrid','gridMetrics','gridTrack','chordFrac', ...
         'spanFrac','cfg','effSwitches','q0','omega0');

    summary(end+1) = "";
    summary(end+1) = "MODE GRID, our seed -- six-part classifier (rows = span offset desc, cols = chord offset)";
    summary(end+1) = "  codes: " + strjoin(compose('%s=%s', string(pal.codes(:)), ...
                                           string(modeList(:))), '  ');
    for iz = cfg.gridN:-1:1
        summary(end+1) = sprintf('  span %5.2f | %s', spanFrac(iz), pal.codes(modeIdx(iz,:)));
    end
    summary = [summary(:); gridTrack.lines];

    f = figure('Name','Mode grid 3D','Color','w','Visible','off','Position',[60 60 1500 650]);
    tl = tiledlayout(f, 1, 2, 'TileSpacing','compact');
    title(tl, sprintf('3D mode grid -- %s   (git %s)', cfg.label, gh), 'Interpreter','none');
    ax = nexttile(tl);
    imagesc(ax, spanFrac, chordFrac, modeIdx.');  set(ax,'YDir','normal');
    colormap(ax, modeCol);  caxis(ax, [0.5 numel(modeList)+0.5]);
    colorbar(ax, 'Ticks',1:numel(modeList), 'TickLabels',modeList);
    xlabel(ax,'spanwise nut offset (x span)');  ylabel(ax,'chordwise nut offset (x chord)');
    title(ax, sprintf('non-physical %.0f%%', 100*gridTrack.nonPhysicalFrac));
    ax = nexttile(tl);
    histogram(ax, 'BinEdges', gridTrack.tiltEdges, 'BinCounts', gridTrack.tiltHist);
    xline(ax, 30, 'k--', 'flat < 30');  xline(ax, 70, 'r--', 'end-on > 70');
    xline(ax, 11.4, 'b:', 'Hou AR 11.4');
    xlabel(ax, 'revolver |span tilt| from horizontal (deg)');  ylabel(ax, 'cells');
    title(ax, sprintf('%d revolvers, median %.1f deg', gridTrack.revolverCount, gridTrack.tiltMedian));
    drawnow;  exportgraphics(f, fullfile(runDir,'mode_grid_3D.png'), 'Resolution',150);
    close(f);
end

%% 8. Stage F -- PAPER COMPARISON (Hou et al. 2025)  [ON by default]
% Two labels per cell: the six-part classifier (of record, scored by
% summarizeModeGrid against the digitised Fig. 2a) and the paper-vocabulary
% classifier (classifyPaperMode, Hou et al.'s own definitions, with the
% 2026-10-03 sign fix) as a cross-check.
paperTrack = [];  agreeFrac = NaN;
if cfg.runPaperGrid
    fprintf('\n--- F. paper comparison ---\n');
    [pcfg, pbsp, toNutPos, pinfo] = paperSeedConfig();
    for k = 1:numel(fn);  pcfg.(fn{k}) = sw.(fn{k});  end     % same overrides
    pcfg.tspan = cfg.tspan;  pcfg.odeRelTol = cfg.odeRelTol;  pcfg.odeAbsTol = cfg.odeAbsTol;
    pcfg.metricOpts = cfg.metricOpts;
    pmo = pcfg.metricOpts;
    pmo.refLength = pinfo.L;  pmo.sigma = pinfo.sigma;
    pmo.g = pcfg.g;  pmo.rhoFluid = pcfg.rhoFluid;
    pmo.spanLength = pinfo.L;                                 % their long axis = our span
    pmo.flipHysteresisTurns = cfg.seedModeThresholds.flipHysteresisTurns;
    pOde = odeset('RelTol',pcfg.odeRelTol,'AbsTol',pcfg.odeAbsTol);
    pq0 = pcfg.releaseQuat;  pw0 = pcfg.releaseOmega;
    ths = cfg.seedModeThresholds;

    % --- the five published anchors ---------------------------------------
    anch = { 'AR ', 0.39, 0.17, -11.4,  4.2; ...
             'CST', 0.06, 0.04, -38.2,  2.3; ...
             'SST', 0.10, 0.10, -38.3, 13.0; ...
             'CH ', 0.18, 0.08,   NaN,  NaN; ...
             'FA ', 0.35, 0.08,   NaN,  NaN };
    summary(end+1) = "";
    summary(end+1) = "PAPER ANCHORS  (case | ours | paper-vocab | theta model | theta paper | V_d)";
    aLab = strings(size(anch,1),1);  aNew = aLab;
    for i = 1:size(anch,1)
        b = pbsp;  b.tSamples = 0;
        b.nutPos_t = toNutPos(anch{i,2}, anch{i,3});  b.nutMass_t = pcfg.nutMass;
        sp  = buildSeedParams(b, pcfg);
        rhs = seedRHS(sp);
        [t,x] = ode45(@(tt,xx) rhs(tt,xx,sp), pcfg.tspan, ...
                      [zeros(3,1); pq0; zeros(3,1); pw0], pOde);
        pm  = computeSeedModeMetrics(t, x, pmo);
        aLab(i) = string(classifyPaperMode(pm));
        aNew(i) = string(classifySeedMode(pm, ths));
        if isnan(anch{i,4}); tp = '(not reported)'; else; tp = sprintf('%+.1f+/-%.1f',anch{i,4},anch{i,5}); end
        summary(end+1) = sprintf('  %-4s | %-18s | %-4s | %+6.1f+/-%4.1f | %-14s | %.2f', ...
                                 anch{i,1}, aNew(i), aLab(i), pm.spanAxisTiltDeg, ...
                                 pm.spanAxisTiltStd, tp, pm.descentSpeed);
        fprintf('  anchor %-4s -> %-18s (%-4s)  theta %+.1f  V_d %.2f\n', anch{i,1}, aNew(i), ...
                aLab(i), pm.spanAxisTiltDeg, pm.descentSpeed);
    end

    % --- the phase map over their window ----------------------------------
    xaGrid = linspace(0.01, 0.41, cfg.paperNX);
    ybGrid = linspace(0.01, 0.20, cfg.paperNY);
    pTot = cfg.paperNX * cfg.paperNY;   pnX = cfg.paperNX;
    pLab = repmat({'failed'}, pTot, 1);  nLab = pLab;
    pVd = nan(pTot,1);  pTh = nan(pTot,1);  pTilt = nan(pTot,1);  pRev = false(pTot,1);
    tP = tic;
    parfor k = 1:pTot
        iy = floor((k-1)/pnX)+1;   ix = mod(k-1,pnX)+1;
        b = pbsp;  b.tSamples = 0;
        b.nutPos_t = toNutPos(xaGrid(ix), ybGrid(iy));  b.nutMass_t = pcfg.nutMass;
        lab = 'failed';  nw = 'failed';
        vd = NaN;  thv = NaN;  tilt = NaN;  rev = false;
        try
            sp  = buildSeedParams(b, pcfg);
            rhs = seedRHS(sp);
            [t,x] = ode45(@(tt,xx) rhs(tt,xx,sp), pcfg.tspan, ...
                          [zeros(3,1); pq0; zeros(3,1); pw0], pOde);
            if all(isfinite(x(:)))
                pm  = computeSeedModeMetrics(t, x, pmo);
                lab = classifyPaperMode(pm);
                [nw, p] = classifySeedMode(pm, ths);
                vd = pm.descentSpeed;  thv = pm.spanAxisTiltDeg;
                tilt = pm.absSpanTiltDeg;   rev = ~strcmp(p.revolution, 'none');
            end
        catch
        end
        pLab{k} = lab;  nLab{k} = nw;
        pVd(k) = vd;  pTh(k) = thv;  pTilt(k) = tilt;  pRev(k) = rev;
    end
    rp = @(v) reshape(v, pnX, cfg.paperNY).';
    paperMode = string(rp(pLab));   newMode = string(rp(nLab));
    pVd = rp(pVd);   pTh = rp(pTh);   pTilt = rp(pTilt);   pRev = rp(pRev);
    refMode = strings(cfg.paperNY, pnX);
    for iy = 1:cfg.paperNY
        for ix = 1:pnX
            refMode(iy,ix) = string(paperModeReference(xaGrid(ix), ybGrid(iy)));
        end
    end
    % paper-vocabulary classifier agreement (kept for continuity with phase 5)
    fam = paperMode;  fam(fam=="CST" | fam=="SST") = "ST";
    valid = fam ~= "failed";
    agreeFrac = sum(fam(valid) == refMode(valid)) / max(nnz(valid),1);
    % six-part classifier: the tracked agreement, non-physical fraction, tilt
    paperTrack = summarizeModeGrid(newMode, pTilt, pRev, refMode);
    fprintf(['  %d cells in %.0f s -- agreement %.0f%% (six-part, of record), ' ...
             '%.0f%% (paper-vocabulary classifier, cross-check)\n'], ...
            pTot, toc(tP), 100*paperTrack.paperAgreeFrac, 100*agreeFrac);
    save(fullfile(runDir,'paper_mode_grid_3D.mat'), 'xaGrid','ybGrid','newMode','paperMode', ...
         'refMode','pVd','pTh','pTilt','pRev','agreeFrac','paperTrack', ...
         'pcfg','pinfo','effSwitches');
    % At-a-glance comparison: ours (six-part), ours mapped to their families with
    % disagreements outlined in red, and the digitised Fig. 2a.
    f = plotPaperComparison(xaGrid, ybGrid, newMode, refMode, paperTrack, ...
                            sprintf('[%s, git %s]', cfg.label, gh));
    drawnow;  exportgraphics(f, fullfile(runDir,'paper_comparison_3D.png'), 'Resolution',150);
    close(f);

    pal = seedModePalette();
    refOf = containers.Map({'AR','ST','CH','FA'}, {'A','T','X','F'});
    summary(end+1) = "";
    summary(end+1) = "PAPER GRID -- six-part classifier vs digitised Fig. 2a";
    summary = [summary(:); paperTrack.lines];
    summary(end+1) = sprintf(['  AGREEMENT: six-part (of record) %.1f%%  |  paper-vocabulary ' ...
                              'classifier (cross-check) %.1f%%'], 100*paperTrack.paperAgreeFrac, ...
                             100*agreeFrac);
    % Where the two scorings part company: each one against the other and against
    % the digitised map (the paper-vocab ST is split into CST/SST in the first).
    summary = [summary(:); ...
        crossTabLines(newMode, paperMode, 'six-part (rows) x paper-vocabulary (cols)'); ...
        crossTabLines(fam,     refMode,   'paper-vocabulary family (rows) x Fig. 2a (cols)'); ...
        crossTabLines(newMode, refMode,   'six-part (rows) x Fig. 2a (cols)')];
    summary(end+1) = "  OURS (six-part codes)  THEIRS (A=AR T=ST X=CH F=FA)";
    for iy = cfg.paperNY:-1:1
        ro = blanks(pnX);  rr = blanks(pnX);
        for ix = 1:pnX
            j = find(strcmp(pal.names, newMode(iy,ix)), 1);
            ro(ix) = pal.codes(j);
            rr(ix) = refOf(char(refMode(iy,ix)));
        end
        summary(end+1) = sprintf('  y=%.3f | %-14s  | %s', ybGrid(iy), ro, rr);
    end
    summary(end+1) = "  six-part codes: " + strjoin(compose('%s=%s', string(pal.codes(:)), ...
                                                    string(pal.names(:))), '  ');
    summary(end+1) = sprintf('  descent %.2f-%.2f m/s (%.2f-%.2f x scale %.3f)', ...
        min(pVd(:)), max(pVd(:)), min(pVd(:))/pinfo.Vscale, max(pVd(:))/pinfo.Vscale, pinfo.Vscale);
end

%% 8c. Stage G -- REAL SEEDS vs their tracked drops
% The measured seeds, flown with the physics of this run (same switch overrides),
% against their tracked drops. All the work is in runRealSeedSet3D.
realTrack = [];
if cfg.runRealSeeds
    fprintf('\n--- G. real seeds ---\n');
    if ~isfile(cfg.realSeedFile) || ~isfile(cfg.trackFile)
        warning('runSeedTestSuite3D:noRealSeedData', ...
                'Stage G skipped: real-seed data not found (%s, %s).', cfg.realSeedFile, cfg.trackFile);
        summary(end+1) = "";
        summary(end+1) = "REAL SEEDS: skipped (data files not found)";
    else
        addpath(fullfile(P.root, 'testing', 'shape3d'));   % runRealSeedSet3D lives there
        realOut   = runRealSeedSet3D(cfg, fullfile(runDir, 'real_seeds'));
        realTrack = realOut.tracked;
        summary(end+1) = "";
        summary = [summary(:); realOut.lines(:)];
    end
end

%% 8b. Tracked numbers -- this run's file, plus one row in the running history
% tracking_3D.txt holds this run's numbers; tracking_history_3D.csv (in outPath)
% gets one row per run, so physics changes can be compared over time.
if ~isempty(gridTrack) || ~isempty(paperTrack) || ~isempty(realTrack) || cfg.runRegression
    tr = strings(0,1);
    tr(end+1) = sprintf('3D test suite tracking  %s  git %s  label=%s  profile=%s', ...
                        timestamp, gh, cfg.label, lower(cfg.profile));
    if cfg.runRegression
        tr(end+1) = sprintf('regression: %d/%d pass, %d warn', regress.nPass, regress.nTotal, ...
                            regress.nWarn);
    end
    tr(end+1) = sprintf('physics: edgeDrag %d, rate %d, moment %d (%s), coupling %d (%s), LEV %d', ...
        effSwitches.enableEdgeDrag, effSwitches.enableAddedMassRate, ...
        effSwitches.enableAddedMassMoment, effSwitches.addedMassMomentMode, ...
        effSwitches.enableAddedMassCoupling, effSwitches.addedMassCouplingForm, effSwitches.enableLEV);
    if ~isempty(gridTrack); tr = [tr(:); ""; "MODE GRID (our seed)"; gridTrack.lines]; end
    if ~isempty(paperTrack); tr = [tr(:); ""; "PAPER GRID (Hou et al. window)"; paperTrack.lines]; end
    if ~isempty(realTrack)
        tr = [tr(:); ""; "REAL SEEDS vs TRACKED DROPS (calibration " + string(cfg.realCalibration) + ")"; ...
              compose('  %s = %.4g', string(fieldnames(realTrack)), cellfun(@(f) realTrack.(f), fieldnames(realTrack)))];
    end
    fid = fopen(fullfile(runDir,'tracking_3D.txt'), 'w');
    fprintf(fid, '%s\n', tr);   fclose(fid);

    row = table(string(timestamp), string(gh), string(cfg.label), string(lower(cfg.profile)), ...
        effSwitches.enableEdgeDrag, effSwitches.enableAddedMassRate, ...
        effSwitches.enableAddedMassMoment, effSwitches.enableLEV, ...
        regress.nPass, regress.nTotal, regress.nWarn, ...
        string(effSwitches.addedMassMomentMode), effSwitches.enableAddedMassCoupling, ...
        string(effSwitches.addedMassCouplingForm), ...
        'VariableNames', {'timestamp','git','label','profile','edgeDrag','addedMassRate', ...
                          'addedMassMoment','LEV','regress_pass','regress_total','regress_warn', ...
                          'munkMode','coupling','couplingForm'});
    if ~isempty(gridTrack)
        row.grid_cells = gridTrack.nValid;            row.grid_nonPhysical = gridTrack.nonPhysicalFrac;
        row.grid_revolverFrac = gridTrack.revolverFrac; row.grid_tiltMedian = gridTrack.tiltMedian;
        row.grid_flatRevolverFrac = gridTrack.flatRevolverFrac;
    else
        row.grid_cells = NaN;  row.grid_nonPhysical = NaN;  row.grid_revolverFrac = NaN;
        row.grid_tiltMedian = NaN;  row.grid_flatRevolverFrac = NaN;
    end
    if ~isempty(paperTrack)
        row.paper_agreement = paperTrack.paperAgreeFrac;   row.paper_agreementPaperVocab = agreeFrac;
        row.paper_nonPhysical = paperTrack.nonPhysicalFrac; row.paper_tiltMedian = paperTrack.tiltMedian;
        row.paper_flatRevolverFrac = paperTrack.flatRevolverFrac;
    else
        row.paper_agreement = NaN;  row.paper_agreementPaperVocab = NaN;
        row.paper_nonPhysical = NaN;  row.paper_tiltMedian = NaN;  row.paper_flatRevolverFrac = NaN;
    end
    realFields = {'real_VdLogErr', 'real_VdBias', 'real_VdRank', 'real_glideErr', ...
                  'real_classAgree', 'real_nonPhysical', 'real_releaseLabelChange', 'real_nCompared', ...
                  'real_pitchRatio', 'real_spiralSignAgree', 'real_yawSignAgree', 'real_yawRatio', ...
                  'real_tumbleFracErr', 'real_kinAgree'};
    for k = 1:numel(realFields)
        if isempty(realTrack); row.(realFields{k}) = NaN; else; row.(realFields{k}) = realTrack.(realFields{k}); end
    end
    row.real_calibration = string(cfg.realCalibration);
    if isempty(realTrack); row.real_calibration = ""; end
    appendTrackingRow(cfg.trackingFile, row);    % merges new columns into the history
    fprintf('tracked numbers -> %s (+1 row in %s)\n', fullfile(runDir,'tracking_3D.txt'), ...
            cfg.trackingFile);
end

%% 9. Manifest + summary
save(fullfile(runDir,'manifest_3D.mat'), 'cfg', 'sw', 'effSwitches', 'timestamp', 'gh', ...
     'gridTrack', 'paperTrack', 'realTrack', 'regress');
fid = fopen(fullfile(runDir,'summary_3D.txt'), 'w');
for k = 1:numel(summary);  fprintf(fid, '%s\n', summary(k));  end
fclose(fid);
fprintf('\n%s\n', strjoin(cellstr(summary), newline));
fprintf('\nWritten to %s\n', runDir);
