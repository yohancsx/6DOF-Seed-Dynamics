% ROTORTORQUECURVE  A real seed held flat in an upward stream and spun about its normal
% at a fixed rate: the model's torque about the spin axis against tip-speed ratio.
%
% Where that torque crosses zero is a spin rate the falling rotor can sit at; it is a
% stable one if a little more spin gives a braking torque. This is the rotor question
% asked without any flight, in the same way a steady-rotation CFD run would ask it.
%   lam  = tip speed / descent speed = Omega*(span/2)/V
%   CQ   = torque about the normal / (q * area * span/2)
%   CDpl = force along the normal / (q * area)   (the "rotor drag" of the drop analysis)
% Variants: the untuned model, and the short-plate corrections (finiteAR + spanLift).
% Output: rotor_torque_curve.png and a printed list of the rest states per seed.

here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  P = seedPaths(root);  addpath(here);  addpath(fullfile(root, 'scratch', 'tuning_screen'));
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
seedNums = [10 18 9 20 5 24 7 16];
measLam  = [0.49 0.24 0.26 0.24 0.25 0.61 1.49 1.08];       % median over flat drops (drops CSV), for reference
variants = {'untuned', struct(); 'short-plate corrections', struct('finiteAR', 1, 'spanLift', 1)};
seeds = loadRealSeeds([], struct('seeds', seedNums));
lam = -6:0.05:6;  V = 2.5;
CQ = zeros(numel(lam), numel(seeds), 2);  CD = CQ;
for v = 1:2
    for s = 1:numel(seeds)
        if v == 1; sp = buildSeedParams(seeds(s).bsp, cfg); else; [~, sp] = applyTuning(seeds(s).bsp, cfg, variants{v,2}); end
        st = sp.strips;  b = sum(st.dz);  A = sum(st.chord.*st.dz);
        for i = 1:numel(lam)
            L = fixedPlateLoads(sp, [0; V; 0], [0; lam(i)*V/(b/2); 0]);     % air moving up through the seed
            CQ(i,s,v) = L.M(2)/(L.q*A*b/2);
            CD(i,s,v) = L.F(2)/(L.q*A);
        end
    end
end

fprintf('\nRest states of the rotor (torque zero, and braking if spun faster). Positive lam = counter-clockwise seen from above.\n');
fprintf('%-6s %-9s | %-44s | %-44s\n', 'seed', 'measured', 'untuned: lam (rotor drag)', 'short-plate corrections: lam (rotor drag)');
for s = 1:numel(seeds)
    txt = cell(1, 2);
    for v = 1:2
        q = CQ(:,s,v);  t = '';
        for i = 1:numel(lam)-1
            if q(i) > 0 && q(i+1) <= 0                      % torque falls through zero: stable
                l0 = lam(i) + (lam(i+1) - lam(i))*q(i)/(q(i) - q(i+1));
                t = [t sprintf('%+.2f (%.2f)  ', l0, interp1(lam, CD(:,s,v), l0))]; %#ok<AGROW>
            end
        end
        txt{v} = t;
    end
    fprintf('%-6d %-9.2f | %-44s | %-44s\n', seedNums(s), measLam(s), txt{1}, txt{2});
end

f = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1500 600]);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
col = lines(numel(seeds));
for v = 1:2
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    for s = 1:numel(seeds)
        plot(ax, lam, CQ(:,s,v), '-', 'Color', col(s,:), 'LineWidth', 1.3, 'DisplayName', sprintf('seed %d', seedNums(s)));
    end
    yline(ax, 0, 'k-', 'HandleVisibility', 'off');
    xlabel(ax, 'tip speed / descent speed');  ylabel(ax, 'torque about the spin axis (coefficient)');
    title(ax, sprintf('%s: spin torque of a seed held flat in an upward stream', variants{v,1}));
    ylim(ax, [-0.15 0.15]);  set(ax, 'FontSize', 11);
    if v == 1; legend(ax, 'Location', 'northeast', 'NumColumns', 2); end
end
exportgraphics(f, fullfile(here, 'rotor_torque_curve.png'), 'Resolution', 130);  close(f);
save(fullfile(here, 'rotor_torque_curve.mat'), 'lam', 'CQ', 'CD', 'seedNums', 'measLam');
