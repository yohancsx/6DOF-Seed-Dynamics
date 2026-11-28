% PLOTREFERENCEDATA  One picture of the published data each planned fixed-plate test
% will be compared against, with the model's own section law drawn in for scale.
%
% Reads digitised/*.csv (digitiseFigures.m, digitiseByEye.m) and the formulas read from
% the papers' text. The "model" curves here are only the strip section law the model is
% built from, evaluated by hand for a flat rectangle; the fixed-plate evaluator will
% replace them. Output: digitised/reference_for_tests.png

here = fileparts(mfilename('fullpath'));  dg = fullfile(here, 'digitised');
root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  seedPaths(root);

rd = @(n) readtable(fullfile(dg, n));
S2 = rd('R10_fig2_CN_SR2.csv');  S4 = rd('R10_fig2_CN_SR4.csv');  S1 = rd('R10_fig2_CN_SR1.csv');
F3 = rd('R10_fig3_slope.csv');   R8 = rd('R08_fig3d_CN.csv');
CP = rd('R08_fig4d_CoP.csv');    MV = rd('MV10_fig1_CN.csv');
aD = 0:1:90;  a = deg2rad(aD);
c  = computeAeroCoeffs(a);                         % the model's section law
CNmodel = c.CT.*cos(a) + c.CD.*sin(a);
mk = {'MarkerSize', 5, 'LineWidth', 1};  mcol = [0.85 0.1 0.1];

f = figure('Visible', 'off', 'Position', [30 30 1900 1050]);
tl = tiledlayout(f, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- Test 1 ---------------------------------------------------------------------------
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
AR = linspace(0.25, 9, 200);
plot(ax, AR, 1.11 + 0.02*(AR + 1./AR), 'k-', 'DisplayName', 'ESDU 70015 formula (in Ortiz 2015)');
plot(ax, AR, 1.07 + 0.021*(AR + 1./AR), 'k--', 'DisplayName', 'Ortiz 2015 fit');
plot(ax, [1 2 4], [1.17 1.18 1.25], 'bs', mk{:}, 'MarkerFaceColor', 'b', 'DisplayName', 'Richards 2010, table 1');
plot(ax, [1 4], [1.18 1.21], 'g^', mk{:}, 'MarkerFaceColor', 'g', 'DisplayName', 'Hoerner (quoted by Richards)');
yline(ax, 1.9, '-', 'Color', mcol, 'LineWidth', 1.5, 'DisplayName', 'model: 1.9 at any aspect ratio');
xlabel(ax, 'aspect ratio'); ylabel(ax, 'normal force, plate facing the wind'); ylim(ax, [1 2]);
title(ax, 'Test 1: facing the wind'); legend(ax, 'Location', 'east', 'FontSize', 7);

% --- Test 2 ---------------------------------------------------------------------------
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
ARs = linspace(0.2, 5, 200);
plot(ax, ARs, 2*pi./(1 + 2./(0.6*ARs)), 'k-', 'DisplayName', 'Richards 2010 eq. 2');
plot(ax, ARs, 2*pi./(1 + 2./ARs), 'k:', 'DisplayName', 'lifting line (Richards 2008 eq. 6)');
sy = {'SR1', 'ro'; 'SR2', 'g^'; 'SR4', 'bd'};
for k = 1:3
    m = strcmp(F3.series, sy{k,1});
    plot(ax, F3.aspectRatio(m), F3.slope_per_rad(m), sy{k,2}, mk{:}, 'DisplayName', ['Richards 2010 fig. 3, side ratio ' sy{k,1}(3)]);
end
yline(ax, 5.2, '-', 'Color', mcol, 'LineWidth', 1.5, 'DisplayName', 'model, flow across the chord: 5.2');
yline(ax, 0, '--', 'Color', mcol, 'LineWidth', 1.5, 'DisplayName', 'model, flow along the span: 0');
xlabel(ax, 'effective aspect ratio for the flow direction'); ylabel(ax, 'small-angle slope of normal force (per rad)');
title(ax, 'Test 2: small-angle slope'); legend(ax, 'Location', 'east', 'FontSize', 7); ylim(ax, [-0.3 5.6]);

% --- Test 3 ---------------------------------------------------------------------------
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
plot(ax, S4.alpha_deg, S4.tilt90, 'bd-', mk{:}, 'DisplayName', 'Richards 2010, side ratio 4');
plot(ax, S2.alpha_deg, S2.tilt90, 'g^-', mk{:}, 'DisplayName', 'Richards 2010, side ratio 2');
plot(ax, R8.alpha_deg, R8.CN_AR4, 'ks', mk{:}, 'DisplayName', 'Richards 2008, aspect ratio 4');
plot(ax, aD, CNmodel, '-', 'Color', mcol, 'LineWidth', 1.5, 'DisplayName', 'model section law');
xlabel(ax, 'angle of attack (deg)'); ylabel(ax, 'normal force coefficient'); xlim(ax, [0 90]); ylim(ax, [0 2]);
title(ax, 'Test 3: force vs angle, flow across the chord'); legend(ax, 'Location', 'southeast', 'FontSize', 7);

% --- Test 6 ---------------------------------------------------------------------------
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
plot(ax, S4.alpha_deg, S4.tilt0, 'bd-', mk{:}, 'DisplayName', 'Richards 2010, side ratio 4, along span');
plot(ax, S4.alpha_deg, S4.tilt30, 'b.:', mk{:}, 'DisplayName', 'same, 30 deg off the span');
plot(ax, S2.alpha_deg, S2.tilt0, 'g^-', mk{:}, 'DisplayName', 'Richards 2010, side ratio 2, along span');
plot(ax, R8.alpha_deg, R8.CN_AR025, 'ks', mk{:}, 'DisplayName', 'Richards 2008, aspect ratio 0.25');
plot(ax, aD, 1.9*sin(a).^2, '-', 'Color', mcol, 'LineWidth', 1.5, 'DisplayName', 'model: 1.9 sin^2 (strips see no span flow)');
xlabel(ax, 'angle of attack (deg)'); ylabel(ax, 'normal force coefficient'); xlim(ax, [0 90]); ylim(ax, [0 2]);
title(ax, 'Test 6: force vs angle, flow along the span'); legend(ax, 'Location', 'southeast', 'FontSize', 7);

% --- Tests 4 and 5 --------------------------------------------------------------------
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
g = @(s) CP(strcmp(CP.series, s), :);
t = g('Average');  plot(ax, t.alpha_deg, t.CoP_shift_over_chord, 'ko-', mk{:}, 'DisplayName', 'Richards 2008, average of all cases');
t = g('AR4_tilt90_flowAcrossLongSide');  plot(ax, t.alpha_deg, t.CoP_shift_over_chord, 'bs', mk{:}, 'MarkerFaceColor', 'b', 'DisplayName', 'side ratio 4, flow across the chord');
plot(ax, aD, 0.25*(1 - aD/90), 'k--', 'DisplayName', 'Richards 2008 eq. 9: 0.25(1 - angle/90)');
plot(ax, aD, abs(c.l_cp_frac), '-', 'Color', mcol, 'LineWidth', 1.5, 'DisplayName', 'model section law');
xlabel(ax, 'angle of attack (deg)'); ylabel(ax, 'force acts this far upwind of centre (chords)'); xlim(ax, [0 90]); ylim(ax, [0 0.35]);
title(ax, 'Test 4: where the force acts along the chord'); legend(ax, 'Location', 'northeast', 'FontSize', 7);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
t = g('AR4_tilt0_flowAlongLongSide');  plot(ax, t.alpha_deg, t.CoP_shift_over_chord, 'go', mk{:}, 'MarkerFaceColor', 'g', 'DisplayName', 'Richards 2008, side ratio 4, flow along span');
plot(ax, aD, 0.25*(1 - aD/90), 'k--', 'DisplayName', 'Richards 2008 eq. 9');
yline(ax, 0, '-', 'Color', mcol, 'LineWidth', 1.5, 'DisplayName', 'model: 0 (force at mid-span)');
xlabel(ax, 'angle of attack (deg)'); ylabel(ax, 'force acts this far toward the leading tip (spans)'); xlim(ax, [0 90]); ylim(ax, [-0.02 0.35]);
title(ax, 'Test 5: where the force acts along the span'); legend(ax, 'Location', 'northeast', 'FontSize', 7);

% --- Test 7 ---------------------------------------------------------------------------
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
u = @(s) MV(strcmp(MV.series, s), :);
t = u('solid_static5');          plot(ax, t.pitch_deg, t.CN, 'ko-', mk{:}, 'DisplayName', 'solid line: held still, 5 m/s');
t = u('shortDash_upperRising');  plot(ax, t.pitch_deg, t.CN, 'g^--', mk{:}, 'DisplayName', 'short-dash line (legend: rotating, 5 m/s)');
t = u('dashDot_lowerRising');    plot(ax, t.pitch_deg, t.CN, 'bd-.', mk{:}, 'DisplayName', 'dash-dot line (legend: held still, 10 m/s ?)');
plot(ax, aD, CNmodel, '-', 'Color', mcol, 'LineWidth', 1.5, 'DisplayName', 'model section law (static)');
xlabel(ax, 'pitch angle (deg)'); ylabel(ax, 'normal force coefficient'); xlim(ax, [0 90]); ylim(ax, [0 3]);
title(ax, 'Test 7a: square plate, still vs autorotating (M-V 2010)'); legend(ax, 'Location', 'northwest', 'FontSize', 7);

ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
fA = @(A) ((A./(2 + sqrt(4 + A.^2))).*(2 - (A./(A + 0.595)).^0.76)).^(2/3);
fT = @(tau) 0.33*log(1./tau) - 0.025*log(1./tau).^2;
fK = @(K) 0.8 + 0.2*(log(K) - log(0.1))/(log(10) - log(0.1));
A = linspace(0.5, 4, 100);  K = 1.7;
for tau = [0.02 0.05 0.1]
    plot(ax, A, fA(A)*fT(tau)*fK(K), '-', 'DisplayName', sprintf('Iversen formula, thickness/chord %.2f, inertia K %.1f', tau, K));
end
plot(ax, 3.5, 0.48, 'p', 'MarkerSize', 13, 'MarkerFaceColor', [1 0.8 0], 'MarkerEdgeColor', 'k', 'DisplayName', 'seed drops (validation only): 0.48');
yline(ax, 0, '-', 'Color', mcol, 'LineWidth', 1.5, 'DisplayName', 'model as it stands: does not tumble');
xlabel(ax, 'aspect ratio'); ylabel(ax, 'edge speed / flow speed in steady autorotation'); ylim(ax, [-0.05 0.8]);
title(ax, 'Test 7b: autorotation rate (Iversen 1979, as given in M-V 2010)'); legend(ax, 'Location', 'southeast', 'FontSize', 7);

title(tl, 'Published data for each planned fixed-plate test (red = the model''s section law, for scale)');
exportgraphics(f, fullfile(dg, 'reference_for_tests.png'), 'Resolution', 120);  close(f);

% numbers worth printing
tau = 0.05;  fprintf('Iversen for a seed-like plate (A 3.5, K 1.7): tau 0.02 -> %.2f, 0.05 -> %.2f, 0.10 -> %.2f\n', ...
    fA(3.5)*fT(0.02)*fK(1.7), fA(3.5)*fT(0.05)*fK(1.7), fA(3.5)*fT(0.1)*fK(1.7));
fprintf('model section law: CN(90) = %.2f, CN peak %.2f at %d deg, l_cp(0) = %.2f, l_cp(45) = %.3f\n', CNmodel(end), max(CNmodel(1:40)), aD(find(CNmodel(1:40) == max(CNmodel(1:40)), 1)), abs(c.l_cp_frac(1)), abs(c.l_cp_frac(46)));
