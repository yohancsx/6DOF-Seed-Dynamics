% RUNFIXEDPLATETESTS  The model's loads on a held plate against published measurements.
%
% Uses fixedPlateLoads.m (the model, unchanged, on a plate held in a stream) and the
% digitised data in digitised/. Reports and plots; never tunes. Tests:
%   1  drag facing the wind, vs side ratio
%   2  small-angle slope of normal force, for every flow direction
%   3  normal force vs angle of attack, flow across the chord
%   6  normal force vs angle of attack, every flow direction (incl. along the span)
%   4  where the force acts along the chord
%   5  where the force acts along the span when the flow has a spanwise part
%   7  plate turning about its span at a fixed rate: mean torque, and force while turning
%   8  symmetry: mirrored seed gives mirrored loads; rotating the whole set-up changes nothing
%   9  plate turning steadily about its span: mean lift and drag over a turn (Iversen 1979)
% ANGLES (Richards 2008/2010): angle of attack = angle between the wind and the plate's
% plane; tilt = direction of the wind within that plane, 0 = along the long side (span),
% 90 = across it (along the chord).
% Set T (an applyTuning struct) before running to test a tuned model; default untuned.
% Output: fixed_plate_tests.png, fixed_plate_scorecard.csv, printed tables.

here = fileparts(mfilename('fullpath'));  dg = fullfile(here, 'digitised');  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  P = seedPaths(root);  addpath(here);  addpath(fullfile(root, 'scratch', 'tuning_screen'));
if exist('T', 'var') ~= 1; T = struct(); end
if exist('tag', 'var') ~= 1; tag = 'untuned'; end
cfg = struct('rhoFluid', 1.225, 'g', 9.81);
ref = fixedPlateReference();
rd  = @(n) readtable(fullfile(dg, n));
score = {};                                   % {test, quantity, published, model, note}

alphaList = [0.5 5:5:90];  tiltList = 0:15:90;  SRlist = [1 2 4];
plates = cell(1, 3);  R = struct([]);
for s = 1:3
    plates{s} = makePlate(SRlist(s), cfg, T);
    for it = 1:numel(tiltList)
        for ia = 1:numel(alphaList)
            c = staticCase(plates{s}, alphaList(ia), tiltList(it));
            R(s).CN(ia, it) = c.CN;  R(s).cpChord(ia, it) = c.cpChordUp;  R(s).cpSpan(ia, it) = c.cpSpanUp;
            R(s).cpNet(ia, it) = c.cpNetOverC;  R(s).CS(ia, it) = c.CS;
        end
    end
end

%% Test 1: facing the wind
fprintf('\nTEST 1  normal force with the plate facing the wind\n   side ratio   published (Richards 2010)   ESDU formula   model\n');
pub = [1.17 1.18 1.25];
for s = 1:3
    m = R(s).CN(end, end);
    fprintf('   %6d        %6.2f                      %6.2f        %6.2f\n', SRlist(s), pub(s), ref.broadside.esdu(SRlist(s)), m);
    score(end+1,:) = {'1', sprintf('drag facing the wind, side ratio %d', SRlist(s)), pub(s), m, ''}; %#ok<SAGROW>
end

%% Test 2: small-angle slope, every flow direction
F3 = rd('R10_fig3_slope.csv');
fprintf('\nTEST 2  small-angle slope of normal force (per rad), model from 0 to 5 deg\n   side ratio  tilt  eff. aspect ratio   published point   Richards eq.2   model\n');
t2 = [];
for s = 1:3
    for it = 1:numel(tiltList)
        ARe = ref.slope.effectiveAR(SRlist(s), tiltList(it));
        mSlope = R(s).CN(2, it)/deg2rad(5);
        pts = F3(strcmp(F3.series, sprintf('SR%d', SRlist(s))), :);
        [d, j] = min(abs(pts.aspectRatio - ARe));
        if d < 0.09; pubPt = pts.slope_per_rad(j); else; pubPt = NaN; end
        fprintf('   %6d     %3d     %6.2f            %6.2f          %6.2f        %6.2f\n', SRlist(s), tiltList(it), ARe, pubPt, ref.slope.dCNdalpha(ARe), mSlope);
        t2(end+1,:) = [SRlist(s), tiltList(it), ARe, pubPt, ref.slope.dCNdalpha(ARe), mSlope]; %#ok<SAGROW>
    end
end
m4 = t2(t2(:,1) == 4, :);
score(end+1,:) = {'2', 'slope, side ratio 4, flow across the chord (per rad)', m4(end,4), m4(end,6), ''};
score(end+1,:) = {'2', 'slope, side ratio 4, flow along the span (per rad)',   m4(1,4),   m4(1,6),   ''};
ok = ~isnan(t2(:,4));
score(end+1,:) = {'2', 'slope, RMS error over all 21 directions (per rad)', 0, sqrt(mean((t2(ok,6) - t2(ok,4)).^2)), sprintf('%d published points', nnz(ok))};

%% Tests 3 and 6: normal force vs angle of attack, every flow direction
fprintf('\nTESTS 3 and 6  normal force vs angle of attack: RMS difference model - Richards 2010, by flow direction\n   side ratio |');
fprintf(' tilt %2d', tiltList);  fprintf(' |  all\n');
D = {rd('R10_fig2_CN_SR1.csv'), rd('R10_fig2_CN_SR2.csv'), rd('R10_fig2_CN_SR4.csv')};
aPub = D{1}.alpha_deg;  [~, ia] = ismember(aPub(2:end), alphaList);          % skip 0 deg
for s = 1:3
    fprintf('   %6d     |', SRlist(s));  allE = [];
    for it = 1:numel(tiltList)
        pubv = D{s}.(sprintf('tilt%d', tiltList(it)));  pubv = pubv(2:end);
        e = R(s).CN(ia, it) - pubv;  e = e(~isnan(e));  allE = [allE; e]; %#ok<AGROW>
        fprintf('  %5.2f ', sqrt(mean(e.^2)));
        if SRlist(s) == 4 && any(tiltList(it) == [0 90])
            nm = {'along the span', '', '', '', '', '', 'across the chord'};
            score(end+1,:) = {num2str(3 + 3*(tiltList(it) == 0)), sprintf('force vs angle, side ratio 4, flow %s: RMS error', nm{it}), 0, sqrt(mean(e.^2)), sprintf('published values up to %.2f', max(pubv))}; %#ok<SAGROW>
        end
    end
    fprintf(' | %5.2f\n', sqrt(mean(allE.^2)));
end

%% Test 3b: is the force normal to the plate once stalled?
% Ortiz et al. (2015): drag/lift = tan(angle of attack) for virtually all cases, i.e.
% no force along the chord. A forward chordwise force would drive a rotor by itself.
iHi = alphaList >= 30 & alphaList <= 80;
inPl = R(3).CS(iHi, end)./R(3).CN(iHi, end);
fprintf('\nTEST 3b  force along the chord / normal force, flow across the chord, side ratio 4, 30-80 deg: largest %.3f (published: about 0)\n', max(inPl));
score(end+1,:) = {'3', 'force along the chord / normal force once stalled (largest, 30-80 deg)', 0, max(inPl), 'published: force is normal to the plate'};

%% Tests 4 and 5: where the force acts
CP = rd('R08_fig4d_CoP.csv');  g = @(sname) CP(strcmp(CP.series, sname), :);
fprintf('\nTEST 4  distance of the force upwind of centre, flow across the chord (chords). Side ratio 4.\n   angle   published (R08, side ratio 4)   R08 eq.9   model\n');
p4 = g('AR4_tilt90_flowAcrossLongSide');  e4 = [];
for j = 1:height(p4)
    i = find(alphaList == p4.alpha_deg(j));
    fprintf('   %4d        %6.3f                    %6.3f    %6.3f\n', p4.alpha_deg(j), p4.CoP_shift_over_chord(j), ref.cop.shiftFrac(p4.alpha_deg(j)), R(3).cpChord(i, end));
    e4(end+1) = R(3).cpChord(i, end) - p4.CoP_shift_over_chord(j); %#ok<SAGROW>
end
score(end+1,:) = {'4', 'force position along the chord, side ratio 4: RMS error (chords)', 0, sqrt(mean(e4.^2)), 'published values 0.04 to 0.16'};
fprintf('\nTEST 5  distance of the force toward the leading tip, flow along the span (spans). Side ratio 4.\n   angle   published (R08, side ratio 4)   R08 eq.9   model\n');
p5 = g('AR4_tilt0_flowAlongLongSide');  e5 = [];
for j = 1:height(p5)
    i = find(alphaList == p5.alpha_deg(j));
    fprintf('   %4d        %6.3f                    %6.3f    %6.3f\n', p5.alpha_deg(j), p5.CoP_shift_over_chord(j), ref.cop.shiftFrac(p5.alpha_deg(j)), R(3).cpSpan(i, 1));
    e5(end+1) = R(3).cpSpan(i, 1) - p5.CoP_shift_over_chord(j); %#ok<SAGROW>
end
score(end+1,:) = {'5', 'force position along the span, side ratio 4, flow along span: RMS error (spans)', 0, sqrt(mean(e5.^2)), 'published values 0.03 to 0.24'};
i30 = find(alphaList == 30);
fprintf('   in between (angle of attack 30 deg, side ratio 4): spanwise shift toward the leading tip, in spans\n   tilt:      '); fprintf('%6d', tiltList);
fprintf('\n   R08 eq.9:  '); fprintf('%6.3f', arrayfun(@(tl) eq9span(ref, 4, tl, 30), tiltList));
fprintf('\n   model:     '); fprintf('%6.3f', R(3).cpSpan(i30, :));  fprintf('\n');
% The same thing as a ROLL MOMENT (about the chord axis, per q*area*span) = normal force
% x spanwise distance. A position can look wrong only because the force is wrong.
fprintf('\nTEST 5b  roll moment coefficient = normal force x spanwise distance. Side ratio 4, flow along the span.\n   angle   published (R10 force x R08 position)   model   model/published\n');
r5 = [];
for j = 1:height(p5)
    i = find(alphaList == p5.alpha_deg(j));  ip = find(D{3}.alpha_deg == p5.alpha_deg(j));
    if isempty(ip) || isnan(D{3}.tilt0(ip)); continue; end
    pubM = D{3}.tilt0(ip)*p5.CoP_shift_over_chord(j);  modM = R(3).CN(i,1)*R(3).cpSpan(i,1);
    fprintf('   %4d        %6.3f                            %6.3f     %5.2f\n', p5.alpha_deg(j), pubM, modM, modM/pubM);
    r5(end+1,:) = [p5.alpha_deg(j), pubM, modM]; %#ok<SAGROW>
end
score(end+1,:) = {'5', 'roll moment, side ratio 4, flow along span, angle 30 deg', r5(r5(:,1) == 30, 2), r5(r5(:,1) == 30, 3), 'force x spanwise distance'};
score(end+1,:) = {'5', 'roll moment, same, median model/published over 10-60 deg', 1, median(r5(r5(:,1) <= 60, 3)./r5(r5(:,1) <= 60, 2)), 'ratio'};
fprintf('   in sideslip (angle of attack 30 deg, side ratio 4): roll moment coefficient\n   tilt:                 '); fprintf('%6d', tiltList);
ip30 = find(D{3}.alpha_deg == 30);  pubS = nan(1, numel(tiltList));
for it = 1:numel(tiltList); pubS(it) = D{3}.(sprintf('tilt%d', tiltList(it)))(ip30)*eq9span(ref, 4, tiltList(it), 30); end
modS = R(3).CN(i30, :).*R(3).cpSpan(i30, :);
fprintf('\n   R10 force x R08 eq.9: '); fprintf('%6.3f', pubS);
fprintf('\n   model:                '); fprintf('%6.3f', modS);  fprintf('\n');
score(end+1,:) = {'5', 'roll moment in sideslip, side ratio 4, angle 30 deg, flow 45 deg off the span', pubS(tiltList == 45), modS(tiltList == 45), 'published side uses the eq. 9 fit'};

%% Test 7: plate turning about its span at a fixed rate
sq = plates{1};  U = 5;  phi = (0:3:357).';  Slist = [0 0.1 0.2 0.33 0.5 0.7];
chord = sq.geom.chord;  span = sq.geom.span;
CMmean = zeros(size(Slist));  CNphi = zeros(numel(phi), numel(Slist));  CMphi = CNphi;
for k = 1:numel(Slist)
    om = [0; 0; 2*Slist(k)*U/chord];
    for j = 1:numel(phi)
        w = U*[cosd(phi(j)); -sind(phi(j)); 0];          % wind fixed in space, plate turned by phi about +z
        Lk = fixedPlateLoads(sq.sp, w, om);
        CNphi(j,k) = Lk.F(2)/(Lk.q*span*chord);
        CMphi(j,k) = Lk.M(3)/(Lk.q*span*chord*chord);    % torque/(0.5 rho U^2 L^3) for the square plate
    end
    CMmean(k) = mean(CMphi(:,k));
end
fprintf('\nTEST 7  square plate turning about its span at a fixed rate (edge speed / wind speed = S)\n   S        mean torque coefficient over a turn (+ = drives the turn)\n');
for k = 1:numel(Slist); fprintf('   %4.2f      %+8.4f\n', Slist(k), CMmean(k)); end
Siv = ref.iversen.tipSpeedRatio(1, 0.025, 0.2);
fprintf('   published: mean torque +0.0571 on the autorotating plate (M-V 2010 eq. 4); Iversen rate for that plate %.2f\n', Siv);
score(end+1,:) = {'7', 'mean torque on a square plate turning at the autorotation rate', 0.0571, CMmean(Slist == 0.33), '+ drives the turn, - brakes it'};
% Test 7b: the rate at which the mean torque over a turn is zero (the plate would turn
% steadily there by itself), against Iversen's (1979) formula. A fixed rate has no
% inertia effect, so the formula's inertia factor is taken as 1 (its large-inertia value).
Sscan = 0.02:0.02:1.6;  phi2 = (0:6:354).';
fprintf('\nTEST 7b  rate at which a turning plate neither speeds up nor slows down (edge speed / wind speed)\n   side ratio   Iversen formula (thickness 3%% of chord)   model\n');
for s = [1 2 3]
    pl = plates{s};  cm = zeros(size(Sscan));
    for k = 1:numel(Sscan)
        om = [0; 0; 2*Sscan(k)*U/pl.geom.chord];  acc = 0;
        for j = 1:numel(phi2)
            Lk = fixedPlateLoads(pl.sp, U*[cosd(phi2(j)); -sind(phi2(j)); 0], om);
            acc = acc + Lk.M(3);
        end
        cm(k) = acc/numel(phi2)/(Lk.q*pl.geom.span*pl.geom.chord^2);
    end
    kz = find(cm(1:end-1) > 0 & cm(2:end) <= 0, 1);
    if isempty(kz); Sstar = 0; else; Sstar = Sscan(kz) + 0.02*cm(kz)/(cm(kz) - cm(kz+1)); end
    Siv = ref.iversen.fA(SRlist(s))*ref.iversen.fT(0.03);
    fprintf('   %6d          %5.2f                                   %5.2f%s\n', SRlist(s), Siv, Sstar, repmat('   (never driven: it only brakes)', 1, Sstar == 0));
    score(end+1,:) = {'7', sprintf('steady turning rate, side ratio %d', SRlist(s)), Siv, Sstar, 'published = Iversen formula, inertia factor 1'}; %#ok<SAGROW>
end

%% Test 9: mean lift and drag of a plate turning steadily about its span
% Published: Iversen (1979) sec. 7, from Dupleich's free-falling plates (see fixedPlateReference).
% Lift per unit turning rate, eq. (22) at thickness Reynolds number 100-400 (f4 = 2.2);
% drag 1.09-1.29 for every side ratio (Fig. 18), 1.05-1.11 on a square plate in [MV10].
S9 = 0.48;  phi9 = (0:3:357).';  CD9 = zeros(1, 3);  CLS9 = zeros(1, 3);
fprintf('\nTEST 9  plate turning steadily at S = %.2f: mean drag, and mean lift per unit S\n   side ratio   drag: published   model     lift/S: Iversen eq. 22   model\n', S9);
for s = 1:3
    pl = plates{s};  om = [0; 0; 2*S9*U/pl.geom.chord];  Fs = [0; 0];
    for j = 1:numel(phi9)
        c9 = cosd(phi9(j));  s9 = sind(phi9(j));
        Lk = fixedPlateLoads(pl.sp, U*[c9; -s9; 0], om);
        Fs = Fs + [c9 -s9; s9 c9]*Lk.F(1:2);
    end
    Fs = Fs/numel(phi9)/(Lk.q*pl.geom.span*pl.geom.chord);
    CD9(s) = Fs(1);  CLS9(s) = abs(Fs(2))/S9;
    pubL = ref.iversen.liftPerS(SRlist(s), 200);
    fprintf('   %6d        1.09-1.29        %5.2f            %5.2f              %5.2f\n', SRlist(s), CD9(s), pubL, CLS9(s));
    score(end+1,:) = {'9', sprintf('mean drag of a turning plate, side ratio %d', SRlist(s)), mean(ref.iversen.CDfig18), CD9(s), 'published = middle of Iversen Fig. 18 (1.09-1.29), free-falling plates'}; %#ok<SAGROW>
    score(end+1,:) = {'9', sprintf('mean lift per unit turning rate, side ratio %d', SRlist(s)), pubL, CLS9(s), 'published = Iversen eq. 22, free-falling plates'}; %#ok<SAGROW>
end

% Test 9b: a STEADY rotor is not a turning plate. A side-ratio-4 plate, coned 15 deg,
% spinning about the wind direction (tip speed = half the wind speed): every strip meets
% the air at a constant angle, so the turning-drag term should add nothing.
if isfield(plates{3}.sp, 'tuning') && plates{3}.sp.tuning.turnDrag ~= 0
    pl = plates{3};  wv = U*[0; cosd(15); sind(15)];  om = (0.5*U/(pl.geom.span/2))*wv/norm(wv);
    Lon = fixedPlateLoads(pl.sp, wv, om);
    spOff = pl.sp;  spOff.tuning.turnDrag = 0;  Loff = fixedPlateLoads(spOff, wv, om);
    frac9b = abs(Lon.F(2) - Loff.F(2))/abs(Loff.F(2));
    fprintf('\nTEST 9b  steady coned rotor: normal force added by the turning-drag term = %.1f%% of the normal force (should be 0)\n', 100*frac9b);
    score(end+1,:) = {'9', 'turning drag added on a steady coned rotor, as a fraction of its normal force', 0, frac9b, 'should be 0: the angle of attack is not changing'};
end

%% Test 8: symmetry
fprintf('\nTEST 8  symmetry checks (largest relative error; should be at round-off)\n');
e8 = symmetryChecks(cfg, P);
names = fieldnames(e8);
for k = 1:numel(names)
    fprintf('   %-58s %.2e\n', strrep(names{k}, '_', ' '), e8.(names{k}));
    score(end+1,:) = {'8', strrep(names{k}, '_', ' '), 0, e8.(names{k}), 'relative error'}; %#ok<SAGROW>
end

%% scorecard + figure
S = cell2table(score, 'VariableNames', {'test', 'quantity', 'published', 'model', 'note'});
writetable(S, fullfile(here, sprintf('fixed_plate_scorecard_%s.csv', tag)));
fprintf('\nSCORECARD (%s)\n', tag);  disp(S);

f = figure('Visible', 'off', 'Color', 'w', 'Position', [30 30 1900 1050]);
tl = tiledlayout(f, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
mc = [0.85 0.1 0.1];  mk = {'MarkerSize', 5, 'LineWidth', 1};
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
ARc = linspace(0.5, 5, 100);  plot(ax, ARc, ref.broadside.esdu(ARc), 'k-', 'DisplayName', 'ESDU formula');
plot(ax, SRlist, pub, 'bs', mk{:}, 'MarkerFaceColor', 'b', 'DisplayName', 'Richards 2010');
plot(ax, SRlist, arrayfun(@(s) R(s).CN(end,end), 1:3), 'o-', 'Color', mc, 'LineWidth', 1.5, 'MarkerFaceColor', mc, 'DisplayName', 'model');
ylim(ax, [1 2]); xlabel(ax, 'side ratio'); ylabel(ax, 'normal force coefficient'); title(ax, 'Test 1: facing the wind'); legend(ax, 'Location', 'east');
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
ARs = linspace(0.2, 4.4, 100);  plot(ax, ARs, ref.slope.dCNdalpha(ARs), 'k-', 'DisplayName', 'Richards 2010 eq. 2');
plot(ax, F3.aspectRatio, F3.slope_per_rad, 'bs', mk{:}, 'DisplayName', 'Richards 2010 fig. 3');
sy = {'o', '^', 'd'};
for s = 1:3
    m = t2(:,1) == SRlist(s);
    plot(ax, t2(m,3), t2(m,6), [sy{s} '-'], 'Color', mc, 'MarkerFaceColor', mc, mk{:}, 'DisplayName', sprintf('model, side ratio %d', SRlist(s)));
end
xlabel(ax, 'effective aspect ratio for the flow direction'); ylabel(ax, 'small-angle slope (per rad)'); title(ax, 'Test 2: small-angle slope'); legend(ax, 'Location', 'northwest', 'FontSize', 7);
panels = {4, 90, 'Test 3: side ratio 4, flow across the chord'; 4, 0, 'Test 6: side ratio 4, flow along the span'; 4, 30, 'Test 6: side ratio 4, flow 30 deg off the span'; 2, 0, 'Test 6: side ratio 2, flow along the span'};
for p = 1:4
    s = find(SRlist == panels{p,1});  it = find(tiltList == panels{p,2});
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
    plot(ax, D{s}.alpha_deg, D{s}.(sprintf('tilt%d', panels{p,2})), 'bs-', mk{:}, 'DisplayName', 'Richards 2010');
    plot(ax, alphaList, R(s).CN(:, it), '-', 'Color', mc, 'LineWidth', 1.6, 'DisplayName', 'model');
    xlim(ax, [0 90]); ylim(ax, [0 2]); xlabel(ax, 'angle of attack (deg)'); ylabel(ax, 'normal force coefficient'); title(ax, panels{p,3}); legend(ax, 'Location', 'southeast');
end
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
plot(ax, p4.alpha_deg, p4.CoP_shift_over_chord, 'bs', mk{:}, 'MarkerFaceColor', 'b', 'DisplayName', 'published, along chord (flow across chord)');
plot(ax, alphaList, R(3).cpChord(:, end), '-', 'Color', mc, 'LineWidth', 1.6, 'DisplayName', 'model, along chord');
plot(ax, p5.alpha_deg, p5.CoP_shift_over_chord, 'go', mk{:}, 'MarkerFaceColor', 'g', 'DisplayName', 'published, along span (flow along span)');
plot(ax, alphaList, R(3).cpSpan(:, 1), '--', 'Color', mc, 'LineWidth', 1.6, 'DisplayName', 'model, along span');
plot(ax, 0:90, ref.cop.shiftFrac(0:90), 'k:', 'DisplayName', 'Richards 2008 eq. 9');
xlim(ax, [0 90]); ylim(ax, [-0.02 0.35]); xlabel(ax, 'angle of attack (deg)'); ylabel(ax, 'force acts this far upwind of centre (chords or spans)');
title(ax, 'Tests 4 and 5: where the force acts, side ratio 4'); legend(ax, 'Location', 'northeast', 'FontSize', 7);
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
plot(ax, phi, ref.autorotation.CM(deg2rad(phi)), 'b-', 'LineWidth', 1.4, 'DisplayName', 'published fit, autorotating (mean +0.057)');
k = find(Slist == 0.33);  plot(ax, phi, CMphi(:,k), '-', 'Color', mc, 'LineWidth', 1.6, 'DisplayName', sprintf('model at S = 0.33 (mean %+.3f)', CMmean(k)));
plot(ax, phi, CMphi(:,1), ':', 'Color', mc, 'LineWidth', 1.2, 'DisplayName', sprintf('model held still (mean %+.3f)', CMmean(1)));
yline(ax, 0, 'k-', 'HandleVisibility', 'off');
xlim(ax, [0 360]); xlabel(ax, 'turn angle (deg)'); ylabel(ax, 'torque coefficient about the span'); title(ax, 'Test 7: torque over one turn, square plate'); legend(ax, 'Location', 'southoutside', 'FontSize', 7);
title(tl, sprintf('Fixed-plate tests: model (%s, red) against published measurements', tag));
exportgraphics(f, fullfile(here, sprintf('fixed_plate_tests_%s.png', tag)), 'Resolution', 120);  close(f);
save(fullfile(here, sprintf('fixed_plate_tests_%s.mat', tag)), 'R', 'alphaList', 'tiltList', 'SRlist', 'Slist', 'CMmean', 'CMphi', 'CNphi', 'phi', 'S', 'T');


% =====================================================================================
function pl = makePlate(SR, cfg, T)
% A flat rectangle of side ratio SR (span/chord), mass at the centre.
    span = 0.049;  chord = span/SR;  hs = span/2;  hc = chord/2;
    bsp.seedShape     = polyshape([-hs, hs, hs, -hs], [-hc, -hc, hc, hc]);
    bsp.seedDensity   = 0.1;
    bsp.seedThickness = 0.03*chord;
    bsp.numStrips     = 40;
    bsp.tSamples      = 0;
    bsp.nutMass_t     = 1e-4;
    bsp.nutPos_t      = [0; 0; 0];
    if isempty(fieldnames(T)); pl.sp = buildSeedParams(bsp, cfg);
    else; [~, pl.sp] = applyTuning(bsp, cfg, T); end
    pl.geom = struct('span', span, 'chord', chord, 'SR', SR);
end

function c = staticCase(pl, alphaDeg, tiltDeg)
% Plate held at an angle of attack and tilt (flow direction in its plane).
    U = 5;  span = pl.geom.span;  chord = pl.geom.chord;  A = span*chord;
    w = U*[sind(tiltDeg)*cosd(alphaDeg); sind(alphaDeg); cosd(tiltDeg)*cosd(alphaDeg)];   % air relative to plate: [chord; normal; span]
    L = fixedPlateLoads(pl.sp, w);
    Fn = L.F(2);
    c.CN = Fn/(L.q*A);
    c.CS = hypot(L.F(1), L.F(3))/(L.q*A);                 % in-plane force
    xcp = L.M(3)/Fn;  zcp = -L.M(1)/Fn;                   % where a pure normal force would act
    c.cpChordUp = -xcp*sign(w(1) + (w(1) == 0))/chord;    % + = toward the upwind chord edge, in chords
    c.cpSpanUp  = -zcp*sign(w(3) + (w(3) == 0))/span;     % + = toward the leading tip, in spans
    cRef = span*chord/(span*abs(sind(tiltDeg)) + chord*abs(cosd(tiltDeg)));   % chord in the flow direction
    c.cpNetOverC = hypot(xcp, zcp)/cRef;
end

function v = eq9span(ref, SR, tiltDeg, alphaDeg)
% Richards 2008 eq. 9: spanwise part of the force position, as a fraction of the span.
    lZ = SR;  lY = 1;
    c  = ref.cop.chord(lZ, lY, tiltDeg);
    v  = c*ref.cop.shiftFrac(alphaDeg)*cosd(ref.cop.xiDeg(tiltDeg, SR))/lZ;
end

function e = symmetryChecks(cfg, P)
    rng(3);
    % (a) flat plate: flipping the flow direction in the plate plane flips the force position
    pl = makePlate(4, cfg, struct());
    a = staticCase(pl, 35, 40);
    U = 5;  w = U*[sind(40)*cosd(35); sind(35); cosd(40)*cosd(35)];
    L1 = fixedPlateLoads(pl.sp, w);  L2 = fixedPlateLoads(pl.sp, [w(1); w(2); -w(3)]);  L3 = fixedPlateLoads(pl.sp, [w(1); -w(2); w(3)]);
    sc = norm(L1.F);  scM = norm(L1.M) + eps;
    e.flat_plate_flow_mirrored_along_span = max(norm(L2.F - [L1.F(1); L1.F(2); -L1.F(3)])/sc, norm(L2.M - [-L1.M(1); -L1.M(2); L1.M(3)])/scM);
    e.flat_plate_flow_from_the_other_face = max(norm(L3.F - [L1.F(1); -L1.F(2); L1.F(3)])/sc, norm(L3.M - [-L1.M(1); L1.M(2); -L1.M(3)])/scM);
    % (b) a real, bowed and twisted seed against its mirror image (span coordinate reversed)
    if isfile(P.seedMassShape)
        sd = loadRealSeeds([], struct('seeds', 18));  cf = cfg;  cf.enableAddedMass3D = true;
        bA = sd.bsp;  bB = bA;  Rm = diag([1 1 -1]);
        s = bB.stripGeom.strips;
        s.zgc_body = -s.zgc_body;  s.z_body = -s.z_body;
        s.chordDir = Rm*s.chordDir;  s.normalDir = Rm*s.normalDir;  s.spanDir = -Rm*s.spanDir;
        bB.stripGeom.strips = s;
        mpB = bB.stripGeom.massParams;  mpB.com_t = Rm*mpB.com_t;  mpB.I_G_t(:,:,1) = Rm*mpB.I_G_t(:,:,1)*Rm;
        bB.stripGeom.massParams = mpB;
        spA = buildSeedParams(bA, cf);  spB = buildSeedParams(bB, cf);
        worst = 0;
        for k = 1:10
            v = 2*randn(3,1);  om = 40*randn(3,1);
            xA = [zeros(3,1); 1; 0; 0; 0; v; om];  xB = [zeros(3,1); 1; 0; 0; 0; Rm*v; -Rm*om];
            dA = seed6DOFODE3D(0, xA, spA);  dB = seed6DOFODE3D(0, xB, spB);
            worst = max([worst, norm(dB(8:10) - Rm*dA(8:10))/norm(dA(8:10)), norm(dB(11:13) + Rm*dA(11:13))/norm(dA(11:13))]);
        end
        e.real_seed_18_against_its_mirror_image = worst;
        % (c) turning the whole set-up about the vertical changes nothing
        worst = 0;
        for k = 1:10
            q = randn(4,1);  q = q/norm(q);  v = 2*randn(3,1);  om = 40*randn(3,1);
            th = 2*pi*rand;  qy = [cos(th/2); 0; sin(th/2); 0];  Ry = quatToRotm(qy);
            dA = seed6DOFODE3D(0, [zeros(3,1); q; v; om], spA);
            dB = seed6DOFODE3D(0, [zeros(3,1); quatMultiply(qy, q); Ry*v; om], spA);
            worst = max([worst, norm(dB(8:10) - Ry*dA(8:10))/norm(dA(8:10)), norm(dB(11:13) - dA(11:13))/norm(dA(11:13))]);
        end
        e.real_seed_18_set_up_turned_about_the_vertical = worst;
    end
end
