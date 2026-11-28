% IVERSENVSSEEDS  Iversen's (1979) autorotation formula against the measured tumbling
% rate of each real seed, as a presentation figure.
%
% FORMULA  as written out in Martinez-Vazquez et al. (2010), eqs. (1a)-(1d):
%     v/U = f(A) * f(tau) * f(K),      v = chord * (turn rate) / 2
%     f(A)   = [ A/(2 + sqrt(4 + A^2)) * (2 - (A/(A + 0.595))^0.76) ]^(2/3)
%     f(tau) = 0.33 ln(1/tau) - 0.025 (ln(1/tau))^2
%     f(K)   ~ 0.8 + 0.2 (ln K - ln 0.1)/(ln 10 - ln 0.1)       (their fit of Iversen's inertia effect)
%   A = span/chord,  tau = thickness/chord,  K = I/(rho * chord^4 * span), I about the span axis.
% SEEDS    A, K from the CT-fitted shape and mass model; tau from the area-weighted plate
%          thickness (bsp.seedThickness). Nothing is fitted to the drops.
% MEASURED per-seed mean of the pitch drops: omega*chord/(2U), U = total flight speed in
%          the end window (seedKinematics_combined_seeds.csv).
% Output: iversen_vs_seeds.png / .csv in this folder.

here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  P = seedPaths(root);
rho = 1.225;

fA = @(A) ((A./(2 + sqrt(4 + A.^2))).*(2 - (A./(A + 0.595)).^0.76)).^(2/3);
fT = @(tau) 0.33*log(1./tau) - 0.025*log(1./tau).^2;
fK = @(K) 0.8 + 0.2*(log(K) - log(0.1))/(log(10) - log(0.1));

seeds = loadRealSeeds();
E = readtable(fullfile(fileparts(P.seedMassShape), 'seedKinematics_combined_seeds.csv'), 'VariableNamingRule', 'preserve');
n = numel(seeds);  T = table('Size', [n 9], 'VariableTypes', repmat({'double'}, 1, 9), ...
    'VariableNames', {'seed', 'A', 'tau', 'K', 'fA', 'fTau', 'fK', 'S_iversen', 'S_measured'});
for k = 1:n
    sg = seeds(k).bsp.stripGeom;
    span = sum(sg.strips.dz);  area = sum(sg.strips.chord.*sg.strips.dz);  chord = area/span;
    Is = sg.massParams.I_G_t(3,3,1);
    e  = E(E.Seed == seeds(k).seedNum, :);
    U  = hypot(e.descentSpeedEnd_mps_pitchDrop, e.horizSpeedEnd_mps_pitchDrop);
    T.seed(k) = seeds(k).seedNum;  T.A(k) = span/chord;  T.tau(k) = seeds(k).bsp.seedThickness/chord;
    T.K(k) = Is/(rho*chord^4*span);
    T.fA(k) = fA(T.A(k));  T.fTau(k) = fT(T.tau(k));  T.fK(k) = fK(T.K(k));
    T.S_iversen(k)  = T.fA(k)*T.fTau(k)*T.fK(k);
    T.S_measured(k) = e.PitchRate_rpm*2*pi/60*chord/(2*U);
end
writetable(T, fullfile(here, 'iversen_vs_seeds.csv'));
disp(T);
ok = ~isnan(T.S_measured);
r  = T.S_iversen(ok)./T.S_measured(ok);
cc = corrcoef(T.S_iversen(ok), T.S_measured(ok));
fprintf('seeds: A %.2f-%.2f (median %.2f), tau %.3f-%.3f (median %.3f), K %.2f-%.2f (median %.2f)\n', ...
    min(T.A), max(T.A), median(T.A), min(T.tau), max(T.tau), median(T.tau), min(T.K), max(T.K), median(T.K));
fprintf('measured  : median %.3f, range %.2f-%.2f\n', median(T.S_measured(ok)), min(T.S_measured(ok)), max(T.S_measured(ok)));
fprintf('Iversen   : median %.3f, range %.2f-%.2f\n', median(T.S_iversen), min(T.S_iversen), max(T.S_iversen));
fprintf('prediction/measured: median %.2f, range %.2f-%.2f; within 10%%: %d of %d; correlation r = %.2f\n', ...
    median(r), min(r), max(r), nnz(abs(r-1) < 0.10), nnz(ok), cc(1,2));
% sensitivity to the thickness used
for sc = [0.5 1 2]
    fprintf('  thickness x %.1f -> median Iversen %.3f\n', sc, median(fA(T.A).*fT(sc*T.tau).*fK(T.K)));
end

% ---- figure ---------------------------------------------------------------------------
f = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1500 640]);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
A = linspace(1, 5, 200);  Km = median(T.K);  tm = median(T.tau);
fill(ax, [A fliplr(A)], [fA(A)*fT(2*tm)*fK(Km), fliplr(fA(A)*fT(0.5*tm)*fK(Km))], [0.75 0.83 0.95], 'EdgeColor', 'none', ...
     'DisplayName', 'Iversen, thickness halved to doubled');
plot(ax, A, fA(A)*fT(tm)*fK(Km), '-', 'Color', [0.1 0.25 0.6], 'LineWidth', 2.2, 'DisplayName', ...
     sprintf('Iversen (1979) formula at the seeds'' median thickness and inertia'));
plot(ax, T.A(ok), T.S_measured(ok), 'o', 'MarkerSize', 8, 'MarkerFaceColor', [0.9 0.45 0.1], 'MarkerEdgeColor', 'k', ...
     'DisplayName', sprintf('measured, %d seeds (mean of pitch drops)', nnz(ok)));
xlabel(ax, 'aspect ratio (span / chord)');  ylabel(ax, 'tumbling rate   \omega c / 2U');
xlim(ax, [1 5]);  ylim(ax, [0 0.8]);  set(ax, 'FontSize', 13);
legend(ax, 'Location', 'southeast', 'FontSize', 11);
title(ax, 'Tumbling rate of real seeds vs a flat-plate formula');

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
plot(ax, [0.3 0.7], [0.3 0.7], 'k-', 'LineWidth', 1, 'DisplayName', 'exact agreement');
plot(ax, [0.3 0.7], 1.1*[0.3 0.7], 'k:', 'HandleVisibility', 'off');  plot(ax, [0.3 0.7], 0.9*[0.3 0.7], 'k:', 'DisplayName', '\pm 10%');
plot(ax, T.S_measured(ok), T.S_iversen(ok), 'o', 'MarkerSize', 8, 'MarkerFaceColor', [0.9 0.45 0.1], 'MarkerEdgeColor', 'k', ...
     'DisplayName', 'one point per seed');
xlabel(ax, 'measured  \omega c / 2U');  ylabel(ax, 'Iversen formula, from each seed''s shape and inertia');
xlim(ax, [0.3 0.7]);  ylim(ax, [0.3 0.7]);  set(ax, 'FontSize', 13);
legend(ax, 'Location', 'southeast', 'FontSize', 11);
title(ax, sprintf('Seed by seed: prediction / measured = %.2f (median)', median(r)));
exportgraphics(f, fullfile(here, 'iversen_vs_seeds.png'), 'Resolution', 200);  close(f);
