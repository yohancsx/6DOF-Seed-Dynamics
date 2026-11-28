% TURNINGPLATEFORCES  Lift and drag of a plate turning steadily about its span in a
% stream, averaged over one turn: the model against Iversen's (1979) correlations.
%
% WHAT IS COMPARED
%   A flat rectangle is held in a steady wind and turned about its span at a fixed rate
%   (fixedPlateLoads, no flight). The force is averaged over one turn and split into
%       drag  = along the wind          lift = across the wind
%   as coefficients on plate area and wind speed. S = edge speed / wind speed = w c / 2U.
% PUBLISHED (Iversen 1979, J. Fluid Mech. 92, sec. 7; from Dupleich's free-falling plates)
%   lift  CL = S * g(A)^(1/3) * f4(Ret)        eq. (22), g(A) = A / (2 + sqrt(4 + A^2))
%         f4 = solid line of his Fig. 16 (about 2.5 at Ret = 40, 2.2 for Ret = 100-500,
%         falling to 1.5 at Ret = 2000);  Ret = wind speed * thickness / viscosity
%   drag  CD = 0.78 Rec^0.225 Ret^-0.37        eq. (23a),  38 <= Ret <= 104
%         CD = 0.77 Rec^0.12  Ret^-0.15        eq. (23b), 119 <= Ret <= 1930
%         and it does NOT depend on side ratio or turning rate (his Fig. 18).
%   NOTE these are free-flight plate data, not held-plate data. They are independent of
%   the seed drops, but they are not static measurements.
% Set `variants` (cell array of {name, T}) before running to choose the models.

here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  seedPaths(root);  addpath(here);  addpath(fullfile(root, 'scratch', 'tuning_screen'));
cfg = struct('rhoFluid', 1.225, 'g', 9.81);
if exist('variants', 'var') ~= 1
    Tc = struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 2, 'munkRollX', 0, 'copShift', 1);
    Ts = Tc;  Ts.stallShape = 0.45;
    variants = {'untuned', struct(); 'corrected', Tc; 'corrected + stalled law', Ts};
end
if exist('saveTag', 'var') ~= 1; saveTag = ''; end
SRlist = [1 2 3.67 6];  Slist = [0 0.1 0.2 0.3 0.4 0.48 0.6 0.8];  phi = (0:3:357).';  U = 2.6;
% seed conditions for the Reynolds numbers: chord 13.9 mm, speed 2.6 m/s, air
nu = 1.5e-5;  cSeed = 0.0139;  Rec = U*cSeed/nu;
g  = @(A) A./(2 + sqrt(4 + A.^2));
f4pts = [38 2.55; 50 2.45; 100 2.22; 200 2.2; 400 2.15; 700 1.95; 1000 1.78; 2000 1.5];      % read off Fig. 16 (see digitised/IV79_fig16_check.png)
f4 = @(Ret) exp(interp1(log(f4pts(:,1)), log(f4pts(:,2)), log(Ret), 'linear', 'extrap'));
CDa = @(Rec, Ret) 0.78*Rec.^0.225.*Ret.^-0.37;  CDb = @(Rec, Ret) 0.77*Rec.^0.12.*Ret.^-0.15;

nV = size(variants, 1);
CL = zeros(numel(SRlist), numel(Slist), nV);  CD = CL;  CDparts = zeros(numel(SRlist), numel(Slist), nV, 3);
for iv = 1:nV
    for s = 1:numel(SRlist)
        pl = makePlate(SRlist(s), cfg, variants{iv,2});  A = pl.geom.span*pl.geom.chord;
        for k = 1:numel(Slist)
            om = [0; 0; 2*Slist(k)*U/pl.geom.chord];  Fs = zeros(2, 1);  parts = zeros(1, 3);
            for j = 1:numel(phi)
                c = cosd(phi(j));  sn = sind(phi(j));  Rz = [c -sn; sn c];
                L = fixedPlateLoads(pl.sp, U*[c; -sn; 0], om);
                Fs = Fs + Rz*L.F(1:2);
                pp = [Rz*L.F_strips(1:2), Rz*L.F_am(1:2), Rz*L.F_extra(1:2)];
                parts = parts + pp(1, :);
            end
            Fs = Fs/numel(phi)/(L.q*A);
            CD(s,k,iv) = Fs(1);  CL(s,k,iv) = abs(Fs(2));  CDparts(s,k,iv,:) = parts/numel(phi)/(L.q*A);
        end
    end
end

fprintf('\nIVERSEN at seed conditions (chord Reynolds number %.0f):\n', Rec);
for tau = [0.02 0.03 0.047 0.06]
    Ret = Rec*tau;
    fprintf('   thickness %4.1f%% of chord (Ret %3.0f): drag %.2f (23a)  %.2f (23b);  lift/S at side ratio 3.67: %.2f\n', ...
        100*tau, Ret, CDa(Rec, Ret), CDb(Rec, Ret), g(3.67)^(1/3)*f4(Ret));
end
fprintf('   measured on the seeds (validation only): drag 1.07, lift 0.68 at S = 0.48\n');
RetS = Rec*0.047;
for iv = 1:nV
    fprintf('\n%s\n   side ratio |  S:', variants{iv,1});  fprintf('   %4.2f      ', Slist);
    for s = 1:numel(SRlist)
        fprintf('\n   %5.2f  drag  ', SRlist(s));  fprintf('   %5.2f     ', CD(s,:,iv));
        fprintf('\n          lift  ');              fprintf('   %5.2f     ', CL(s,:,iv));
        fprintf('\n   Iversen lift ');              fprintf('   %5.2f     ', Slist*g(SRlist(s))^(1/3)*f4(RetS));
    end
    fprintf('\n');
end

f = figure('Visible', 'off', 'Color', 'w', 'Position', [40 40 1500 520]);
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
col = lines(nV);  is = find(SRlist == 3.67);
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
patch(ax, [0 0.8 0.8 0], [CDa(Rec, Rec*0.047) CDa(Rec, Rec*0.047) CDa(Rec, Rec*0.02) CDa(Rec, Rec*0.02)], [0.75 0.82 1], 'EdgeColor', 'none', 'DisplayName', 'Iversen eq. 23, thickness 2-4.7% (any turning rate)');
for iv = 1:nV; plot(ax, Slist, CD(is,:,iv), 'o-', 'Color', col(iv,:), 'LineWidth', 1.6, 'MarkerFaceColor', col(iv,:), 'DisplayName', ['model: ' variants{iv,1}]); end
plot(ax, 0.48, 1.07, 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'y', 'DisplayName', 'seeds, measured (not used)');
xlabel(ax, 'turning rate S = edge speed / wind speed'); ylabel(ax, 'drag coefficient, mean over a turn'); title(ax, 'Drag, side ratio 3.67'); ylim(ax, [0 1.6]); legend(ax, 'Location', 'southoutside', 'FontSize', 8);
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
plot(ax, Slist, Slist*g(3.67)^(1/3)*f4(RetS), 'b-', 'LineWidth', 2, 'DisplayName', 'Iversen eq. 22');
for iv = 1:nV; plot(ax, Slist, CL(is,:,iv), 'o-', 'Color', col(iv,:), 'LineWidth', 1.6, 'MarkerFaceColor', col(iv,:), 'DisplayName', ['model: ' variants{iv,1}]); end
plot(ax, 0.48, 0.68, 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'y', 'DisplayName', 'seeds, measured (not used)');
xlabel(ax, 'turning rate S'); ylabel(ax, 'lift coefficient, mean over a turn'); title(ax, 'Lift, side ratio 3.67'); legend(ax, 'Location', 'southoutside', 'FontSize', 8);
ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
Ac = linspace(0.8, 6.5, 100);  plot(ax, Ac, g(Ac).^(1/3)*f4(RetS), 'b-', 'LineWidth', 2, 'DisplayName', 'Iversen eq. 22');
ik = find(Slist == 0.48);
for iv = 1:nV; plot(ax, SRlist, CL(:,ik,iv).'/0.48, 'o-', 'Color', col(iv,:), 'LineWidth', 1.6, 'MarkerFaceColor', col(iv,:), 'DisplayName', ['model: ' variants{iv,1}]); end
xlabel(ax, 'side ratio (span / chord)'); ylabel(ax, 'lift coefficient / S'); title(ax, 'Lift per unit turning rate, at S = 0.48'); ylim(ax, [0 2.6]); legend(ax, 'Location', 'southoutside', 'FontSize', 8);
title(tl, 'Plate turning steadily about its span: mean lift and drag, model against Iversen (1979)');
exportgraphics(f, fullfile(here, sprintf('turning_plate_forces%s.png', saveTag)), 'Resolution', 120);  close(f);
save(fullfile(here, sprintf('turning_plate_forces%s.mat', saveTag)), 'CL', 'CD', 'CDparts', 'SRlist', 'Slist', 'variants');

function pl = makePlate(SR, cfg, T)
% A flat rectangle of side ratio SR (span/chord), mass at the centre (as runFixedPlateTests).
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
