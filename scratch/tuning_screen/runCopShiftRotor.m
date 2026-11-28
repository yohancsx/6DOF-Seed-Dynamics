% RUNCOPSHIFTROTOR  Flat and pitch releases (2 rad/s) on the eight seeds with the full
% corrected model, with and without the Richards force-position rule: does the rotor survive?
tunings = { 'corrected, added-mass roll',  struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 2); ...
            'corrected, Richards position', struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 2, 'munkRollX', 0, 'copShift', 1) };
saveName = 'copShift_rotor.mat';
here0 = fileparts(mfilename('fullpath'));
run(fullfile(here0, 'runShapeVariants.m'));
L = load(fullfile(here0, saveName));  md = @(v) median(v(~isnan(v)));
for v = 1:numel(L.variants)
    b = L.out(L.VV(:).' == v & L.RR(:).' == 1);
    fprintf('%-30s rotor drag %5.2f (rotor phase in %d of %d) | lam per seed %s | tumbling share %s\n', L.variants{v}, md([b.CDpl]), nnz(~isnan([b.CDpl])), numel(b), mat2str(round([b.lam], 2)), mat2str(round([b.tumbFrac], 2)));
end
