% ROTORSPINBUDGET  What sets the rotor spin rate in the model?
%
% Each real seed is held level in an upward stream and spun about its plate normal at a
% fixed rate (fixedPlateLoads, no flight). The torque about the spin axis against
%     lam = tip speed / descent speed = Omega*(span/2)/V
% shows where the rotor can sit: torque zero, and braking if spun faster ("rest state").
% Printed per seed: the rest states, the spin of the model in free flight, the measured
% spin (median over the flat drops that did not tumble), and the torque at the MEASURED
% spin split into its parts. Measured values are for comparison only.
%   CQ = torque about the normal / (q * area * span/2); lam and CQ are + about the body normal
%   (which points up). The drop tables and the flight runs report heading rate with the
%   opposite sign, so their values are flipped here.
% The torque is split into: strips (forces at their centres of pressure, incl. edge drag),
% added mass (what the model keeps of the ideal-fluid moment), and the layer's new terms.
% Set T (applyTuning struct) and tag before running; default = the working model.

here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  P = seedPaths(root);  addpath(here);  addpath(fullfile(root, 'scratch', 'fixed_plate'));
if exist('T', 'var') ~= 1
    T = struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 3, 'munkRollX', 0, 'copShift', 1, ...
               'stallShape', 0.45, 'turnDrag', 1, 'turnS0', 0.16, 'turnPow', 4);
end
if exist('tag', 'var') ~= 1; tag = 'work'; end
if exist('flightDir', 'var') ~= 1; flightDir = fullfile(P.misc, 'Real Seeds', '2026-11-21_corrected_turnSharp_CR3stall_spin30'); end
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
seeds = loadRealSeeds([], struct());
drops = readtable(fullfile(fileparts(P.seedMassShape), 'seedKinematics_combined_drops.csv'));
fl = readtable(fullfile(flightDir, 'real_seeds_comparison.csv'));
lam = -3:0.02:3;  V = 2.7;  nS = numel(seeds);
CQ = zeros(numel(lam), nS);  CD = CQ;  parts = zeros(numel(lam), nS, 3);
res = table('Size', [nS 9], 'VariableTypes', repmat({'double'}, 1, 9), ...
    'VariableNames', {'seed', 'lamMeasured', 'lamFlight', 'lamRestNear', 'nRest', 'CQatMeasured', 'CQstrips', 'CQextra', 'twistDeg'});
res.CQam = zeros(nS, 1);  res.slopeStrips = zeros(nS, 1);  res.slopeAm = zeros(nS, 1);  res.bowDeg = zeros(nS, 1);  res.CQ0 = zeros(nS, 1);
restAll = cell(nS, 1);
for s = 1:nS
    [~, sp] = applyTuning(seeds(s).bsp, cfg, T);
    st = sp.strips;  b = sum(st.dz);  A = sum(st.chord.*st.dz);
    for i = 1:numel(lam)
        L = fixedPlateLoads(sp, [0; V; 0], [0; lam(i)*V/(b/2); 0]);
        den = L.q*A*b/2;
        CQ(i,s) = L.M(2)/den;  CD(i,s) = L.F(2)/(L.q*A);
        parts(i,s,:) = [L.M_strips(2), L.M_am(2), L.M_extra(2)]/den;
    end
    i1 = find(abs(lam - 0.5) < 1e-9);  i0 = find(abs(lam + 0.5) < 1e-9);  iz = find(abs(lam) < 1e-9);
    res.slopeStrips(s) = parts(i1,s,1) - parts(i0,s,1);  res.slopeAm(s) = parts(i1,s,2) - parts(i0,s,2);  res.CQ0(s) = CQ(iz,s);
    mpc = sp.massParams.com_t(:,1);  w = st.chord.*st.dz;
    res.bowDeg(s) = sum(w(:).'.*asind(st.spanDir(2,:)).*sign(st.zgc_body(:).' - mpc(3)))/sum(w);   % + = tips above the middle
    % rest states
    q = CQ(:,s);  r = [];
    for i = 1:numel(lam)-1
        if q(i) > 0 && q(i+1) <= 0; r(end+1) = lam(i) + (lam(i+1) - lam(i))*q(i)/(q(i) - q(i+1)); end %#ok<AGROW>
    end
    restAll{s} = r;
    % measured: flat drops that did not tumble
    d = drops(drops.Seed == seeds(s).seedNum & strcmp(drops.condition, 'yaw'), :);
    okd = ~isnan(d.hs_yawRate_rpm) & ~(d.hs_tumbleFrac >= 0.2);
    lm = -d.hs_yawRate_rpm(okd)*2*pi/60*(b/2)./d.descentSpeedEnd_mps(okd);   % sign: see note below
    f1 = fl(fl.seed == seeds(s).seedNum & fl.drop == 2, :);
    res.seed(s) = seeds(s).seedNum;
    res.lamMeasured(s) = median(lm);
    res.lamFlight(s) = -f1.yaw_sim*2*pi/60*(b/2)/f1.VdEnd_sim;
    res.nRest(s) = numel(r);
    if ~isempty(r) && ~isnan(res.lamFlight(s)); [~, k] = min(abs(r - res.lamFlight(s))); res.lamRestNear(s) = r(k); else; res.lamRestNear(s) = NaN; end
    if ~isnan(res.lamMeasured(s))
        res.CQatMeasured(s) = interp1(lam, CQ(:,s), res.lamMeasured(s));
        res.CQstrips(s) = interp1(lam, parts(:,s,1), res.lamMeasured(s));
        res.CQextra(s)  = interp1(lam, parts(:,s,3), res.lamMeasured(s));
        res.CQam(s)     = interp1(lam, parts(:,s,2), res.lamMeasured(s));
    else
        res.CQatMeasured(s) = NaN;  res.CQstrips(s) = NaN;  res.CQextra(s) = NaN;  res.CQam(s) = NaN;
    end
    res.twistDeg(s) = f1.twistRange_deg;
end
fprintf('\nROTOR SPIN BUDGET (%s). lam = tip speed / descent speed, signed (+ = counter-clockwise from above).\n', tag);
fprintf('seed  twist  bow   measured  flight   held-level rest states      torque at lam = 0   torque per unit lam: strips  added mass | at the measured spin: total = strips + added mass + new terms\n');
for s = 1:nS
    fprintf('%3d   %4.1f  %+5.1f   %+5.2f    %+5.2f    %-26s  %+7.4f             %+7.4f   %+7.4f           | %+7.4f = %+7.4f %+7.4f %+7.4f\n', res.seed(s), res.twistDeg(s), res.bowDeg(s), res.lamMeasured(s), res.lamFlight(s), ...
        sprintf('%+.2f  ', restAll{s}), res.CQ0(s), res.slopeStrips(s), res.slopeAm(s), res.CQatMeasured(s), res.CQstrips(s), res.CQam(s), res.CQextra(s));
end
fprintf('\nmedian size of the torque per unit lam: strips %.3f, added mass %.3f, their sum %.3f;  torque at rest (twist drive) %.3f\n', ...
    median(abs(res.slopeStrips)), median(abs(res.slopeAm)), median(abs(res.slopeStrips + res.slopeAm)), median(abs(res.CQ0)));
fprintf('rank correlation with bow: strips slope %.2f, added-mass slope %.2f\n', corr(res.bowDeg, res.slopeStrips, 'Type', 'Spearman'), corr(res.bowDeg, res.slopeAm, 'Type', 'Spearman'));
g = ~isnan(res.lamMeasured) & ~isnan(res.lamFlight);
fprintf('\n|lam|: measured median %.2f, model in flight %.2f, nearest held-level rest state %.2f (n = %d)\n', ...
    median(abs(res.lamMeasured(g))), median(abs(res.lamFlight(g))), median(abs(res.lamRestNear(g)), 'omitnan'), nnz(g));
fprintf('held-level rest state vs model flight: rank correlation %.2f;  vs measured: %.2f\n', ...
    corr(abs(res.lamRestNear(g)), abs(res.lamFlight(g)), 'Type', 'Spearman', 'Rows', 'complete'), corr(abs(res.lamRestNear(g)), abs(res.lamMeasured(g)), 'Type', 'Spearman', 'Rows', 'complete'));
save(fullfile(here, sprintf('rotor_spin_budget_%s.mat', tag)), 'lam', 'CQ', 'CD', 'parts', 'res', 'restAll', 'T');

f = figure('Visible', 'off', 'Color', 'w', 'Position', [40 40 1600 900]);
tl = tiledlayout(f, 4, 8, 'TileSpacing', 'tight', 'Padding', 'compact');
for s = 1:nS
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, lam, CQ(:,s), 'r-', 'LineWidth', 1.3);
    yline(ax, 0, 'k-');
    if ~isnan(res.lamMeasured(s)); xline(ax, res.lamMeasured(s), 'b-', 'LineWidth', 1.5); end
    if ~isnan(res.lamFlight(s)); xline(ax, res.lamFlight(s), 'r--', 'LineWidth', 1.2); end
    ylim(ax, [-0.06 0.06]); xlim(ax, [-3 3]); title(ax, sprintf('seed %d (twist %.0f deg)', res.seed(s), res.twistDeg(s)), 'FontSize', 8);
    set(ax, 'FontSize', 7);
end
title(tl, sprintf('Spin torque of each seed held level in an upward stream (%s). Red curve: model torque vs tip speed / descent speed. Blue line: measured spin. Red dashes: model in flight.', tag), 'FontSize', 10);
exportgraphics(f, fullfile(here, sprintf('rotor_spin_budget_%s.png', tag)), 'Resolution', 120);  close(f);
