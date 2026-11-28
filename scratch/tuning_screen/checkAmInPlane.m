% CHECKAMINPLANE  Is the layer's strip-by-strip in-plane added-mass force the same thing
% the core applies as omega x P ?  (If so, amInPlane = 0 removes exactly that force.)
here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  seedPaths(root);  addpath(here);
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
sd = loadRealSeeds([], struct('seeds', 16));
[~, sp] = applyTuning(sd.bsp, cfg, struct('amInPlane', 0));
rng(1);  worst = 0;
for k = 1:5
    V = 2*randn(3,1);  om = 40*randn(3,1);
    x = [zeros(3,1); 1; 0; 0; 0; V; om];
    [~, a] = seed6DOFODE3D(0, x, sp);
    mp = getMassProperties(0, sp);
    PA = mp.A_trans*V + mp.A_coup*om;  LA = mp.A_coup.'*V + mp.A_rot*om;
    D = sp.tuning;  D.munkRollX = 1;  D.amInPlane = 0;
    [Fx, Mx] = tuningExtraLoads(sp, V, om, a, D);
    % strip Munk moments -(v_i x p_i), summed, for the moment identity
    s = sp.strips;  mpc = sp.massParams.com_t(:,1);  Mm = zeros(3,1);
    for i = 1:numel(s.chord)
        p = [s.xgc_body(i); s.ygc_body(i); s.zgc_body(i)];  vi = V + cross(om, p - mpc);
        pi_ = pi*sp.rhoFluid*(s.chord(i)/2)^2*s.dz(i)*(s.normalDir(:,i).'*vi)*s.normalDir(:,i);
        Mm = Mm - cross(vi, pi_);
    end
    eF = norm(Fx - cross(om, PA))/norm(cross(om, PA));
    eM = norm((-Mx + Mm) - (-cross(om, LA) - cross(V, PA)))/norm(cross(om, LA) + cross(V, PA));
    worst = max([worst eF eM]);
    fprintf('case %d: force mismatch %.2e, moment identity mismatch %.2e\n', k, eF, eM);
end
fprintf('worst relative mismatch %.2e\n', worst);
