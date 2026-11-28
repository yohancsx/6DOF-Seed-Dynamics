% DIAGROTORTURN  Why does the turning-plate drag term (turnDrag, experiment 19) make some
% flat-release rotors irregular?  Flies a few seeds from a flat release with
%   A  the corrected model (no turning drag)
%   B  + turning drag, turning rate = spin about the strip's span     (experiment 19)
%   C  + turning drag, turning rate = rate of change of the strip's angle of attack
% and reports, over the last second of each flight: spin about the vertical, descent
% speed, the tilt of the plate normal from the vertical (mean and spread = wobble), and
% how strongly the term is switched on (area-weighted mean of the switch h, 0..1),
% evaluated BOTH ways along the same flight.
% Validation only; nothing is fitted.

here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  seedPaths(root);  addpath(here);
if exist('seedNums', 'var') ~= 1; seedNums = [10 9 15 11]; end
Tc = struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 2, 'munkRollX', 0, 'copShift', 1);
TB = Tc;  TB.turnDrag = 1;  TB.turnAlphaDot = 0;
TC = Tc;  TC.turnDrag = 1;  TC.turnAlphaDot = 1;
models = {'A corrected', Tc; 'B turn drag, spin about span', TB; 'C turn drag, angle-of-attack rate', TC};
if exist('modelsOverride', 'var') == 1; models = modelsOverride; end
if exist('saveTag', 'var') ~= 1; saveTag = ''; end
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
opt = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'Events', @ground);
out = struct([]);
fprintf('\nseed  model                                 spin(rpm)  descent(m/s)  tilt mean/spread(deg)  spin along span(rad/s)  switch h: by spin   by angle rate\n');
for is = 1:numel(seedNums)
    sd = loadRealSeeds([], struct('seeds', seedNums(is)));
    for im = 1:size(models, 1)
        [f, sp] = applyTuning(sd.bsp, cfg, models{im, 2});
        sol = ode45(f, [0 20], [0; 10; 0; 1; 0; 0; 0; zeros(6,1)], opt);
        t = (max(0, sol.x(end) - 1):0.002:sol.x(end)).';  x = deval(sol, t).';
        n = numel(t);  tilt = zeros(n,1);  head = zeros(n,1);  hS = zeros(n,1);  ws = zeros(n,1);
        s = sp.strips;  mpc = sp.massParams.com_t(:,1);  area = s.chord.*s.dz;  nS = numel(s.chord);
        al = zeros(n, nS);  spd = zeros(n, nS);
        for i = 1:n
            R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));
            tilt(i) = acosd(abs(R(2,2)));  head(i) = atan2(R(3,3), R(1,3));
            V = R.'*x(i,8:10).';  om = x(i,11:13).';
            a1 = 0;  a3 = 0;
            for k = 1:nS
                p  = [s.xgc_body(k); s.ygc_body(k); s.zgc_body(k)];
                vi = V + cross(om, p - mpc);
                vc = s.chordDir(:,k).'*vi;  vn = s.normalDir(:,k).'*vi;  q2 = vc^2 + vn^2;
                al(i,k) = atan2(vn, vc);  spd(i,k) = sqrt(q2);
                Ss = abs(s.spanDir(:,k).'*om)*s.chord(k)/(2*sqrt(q2));
                a1 = a1 + area(k)*(1 - exp(-(Ss/0.1)^2));
                a3 = a3 + area(k)*abs(s.spanDir(:,k).'*om);
            end
            hS(i) = a1/sum(area);  ws(i) = a3/sum(area);
        end
        % the true rate of change of each strip's angle of attack, from the flight itself
        adot = zeros(n, nS);
        for k = 1:nS; adot(:,k) = gradient(unwrap(al(:,k)), t); end
        Sa = abs(adot).*(s.chord(:).'/2)./spd;
        hA = ((1 - exp(-(Sa/0.1).^2))*area(:))/sum(area);
        hd = unwrap(head);  spin = abs(hd(end) - hd(1))/(t(end) - t(1))*60/(2*pi);
        r.seed = seedNums(is);  r.model = models{im,1};  r.spin = spin;  r.Vd = -mean(x(:,9));
        r.tiltMean = mean(tilt);  r.tiltStd = std(tilt);  r.hSpin = mean(hS);  r.hAlpha = mean(hA);  r.ws = mean(ws);
        r.t = t;  r.tilt = tilt;  r.hS = hS;  r.hA = hA;
        out = [out; r]; %#ok<AGROW>
        fprintf('%3d   %-36s  %7.0f     %6.2f        %5.1f / %4.1f            %6.1f                  %5.2f            %5.2f\n', ...
            r.seed, r.model, r.spin, r.Vd, r.tiltMean, r.tiltStd, r.ws, r.hSpin, r.hAlpha);
    end
end
save(fullfile(here, ['diag_rotor_turn' saveTag '.mat']), 'out');

fg = figure('Visible', 'off', 'Color', 'w', 'Position', [40 40 1500 420*ceil(numel(seedNums)/2)]);
tl = tiledlayout(fg, ceil(numel(seedNums)/2), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
nM = size(models, 1);  col = lines(nM);
for is = 1:numel(seedNums)
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on');
    for im = 1:nM
        r = out((is-1)*nM + im);
        plot(ax, r.t - r.t(1), r.tilt, '-', 'Color', col(im,:), 'LineWidth', 1.2, 'DisplayName', sprintf('%s (%.0f rpm)', r.model, r.spin));
    end
    xlabel(ax, 'time in the last second of the fall (s)'); ylabel(ax, 'tilt of the plate from level (deg)');
    title(ax, sprintf('Seed %d, flat release', seedNums(is))); legend(ax, 'Location', 'northoutside', 'FontSize', 8);
end
title(tl, 'Rotor wobble with the turning-drag term: counting spin about the span (B) or change of angle of attack (C)');
exportgraphics(fg, fullfile(here, ['diag_rotor_turn' saveTag '.png']), 'Resolution', 120);  close(fg);

function [v, term, dir] = ground(~, x)
    v = x(2);  term = 1;  dir = -1;
end
