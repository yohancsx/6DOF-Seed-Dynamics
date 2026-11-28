% CFDCASETABLE  Numbers for the CFD test list: geometry of the chosen seeds, their measured
% spin and descent, and the working model's predictions for the rotor torque test.
here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  P = seedPaths(root);  addpath(here);
B = load(fullfile(here, 'rotor_spin_budget_work.mat'));
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
drops = readtable(fullfile(fileparts(P.seedMassShape), 'seedKinematics_combined_drops.csv'));
pick = [5 10 16 26 27 19];
lamList = [0 0.25 0.5 1 2];
fprintf('seed  span(mm) chord(mm) area(mm2) mass(mg) twist bow | flat drops: rpm  descent(m/s) lam | pitch drops: tumbling rpm  speed(m/s)  S\n');
for sn = pick
    sd = loadRealSeeds([], struct('seeds', sn));  sp = buildSeedParams(sd.bsp, cfg);  st = sp.strips;
    b = sum(st.dz);  A = sum(st.chord.*st.dz);  c = A/b;  mp = getMassProperties(0, sp);
    k = find(B.res.seed == sn);
    d = drops(drops.Seed == sn & strcmp(drops.condition, 'yaw'), :);  ok = ~isnan(d.hs_yawRate_rpm) & ~(d.hs_tumbleFrac >= 0.2);
    dp = drops(drops.Seed == sn & strcmp(drops.condition, 'pitch'), :);  okp = ~isnan(dp.hs_pitchRate_rpm);
    Up = hypot(dp.descentSpeedEnd_mps(okp), dp.horizSpeedEnd_mps(okp));
    fprintf('%3d   %5.1f    %5.1f     %6.0f    %5.0f   %4.1f %4.1f | %5.0f  %5.2f  %5.2f | %5.0f  %5.2f  %5.2f\n', sn, 1e3*b, 1e3*c, 1e6*A, 1e6*mp.M, B.res.twistDeg(k), B.res.bowDeg(k), ...
        median(abs(d.hs_yawRate_rpm(ok))), median(d.descentSpeedEnd_mps(ok)), abs(B.res.lamMeasured(k)), median(abs(dp.hs_pitchRate_rpm(okp))), median(Up), median(abs(dp.hs_pitchRate_rpm(okp))*2*pi/60*c/2./Up));
end
fprintf('\nWorking model, seed held level and spun about its normal: torque coefficient CQ (and axial force coefficient) at lam = tip speed / stream speed.\n');
fprintf('lam is signed in the sense the seed spins in the drops (+ = its natural sense).\n seed   natural sense about +normal |'); fprintf('   lam %+5.2f      ', [-fliplr(lamList(2:end)) lamList]); fprintf('\n');
for sn = pick
    k = find(B.res.seed == sn);  sg = sign(B.res.CQ0(k));  if sg == 0; sg = 1; end
    ll = [-fliplr(lamList(2:end)) lamList];
    fprintf('%3d    %+d                           |', sn, sg);
    for l = ll; fprintf(' %+7.4f (%4.2f) ', sg*interp1(B.lam, B.CQ(:,k), sg*l), interp1(B.lam, B.CD(:,k), sg*l)); end
    fprintf('\n');
end
