% RUNFINITEARFLIGHT  The short-plate corrections that passed the fixed-plate tests,
% flown on the real seeds (validation only: nothing here is fitted to the drops).
%   finiteAR            broadside drag and lift slope from each seed's aspect ratio
%   finiteAR spanLift   that, plus the lift from flow along the span
%   ... + k1 d0.5       that, plus the two tumbling dials from the earlier screens
%                       (extra pitching torque, rotational damping 0.5), which are
%                       NOT supported by the fixed-plate tests
tunings = { 'plate',                 struct('finiteAR', 1, 'spanLift', 1); ...
            'plate + rotCoP',        struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1); ...
            'plate + rotCoP + CR Iv', struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 2); ...
            'plate + rotCoP + CR slope', struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 1) };
saveName = 'rotCoP_flight.mat';
here0 = fileparts(mfilename('fullpath'));
run(fullfile(here0, 'runShapeVariants.m'));
L = load(fullfile(here0, saveName));  md = @(v) median(v(~isnan(v)));
fprintf('\nrotor drag (flat release, weight / planform area / dynamic pressure), median over seeds; measured 1.06\n');
for v = 1:numel(L.variants)
    b = L.out(L.VV(:).' == v & L.RR(:).' == 1);
    fprintf('   %-28s %5.2f   (rotor phase in %d of %d seeds)\n', L.variants{v}, md([b.CDpl]), nnz(~isnan([b.CDpl])), numel(b));
end
