% DIAGROTORSTATE  What kind of motion is the model's fast "rotor"? For one seed and one
% model, the last 0.5 s of a flat release: spin vector in body axes (mean and swing),
% and each strip's angle of attack (mean, swing) and its rate of change.
here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  seedPaths(root);  addpath(here);
if exist('seedNums', 'var') ~= 1; seedNums = [10 11]; end
T = struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 2, 'munkRollX', 0, 'copShift', 1);
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
opt = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'Events', @ground);
for sn = seedNums
    sd = loadRealSeeds([], struct('seeds', sn));
    [f, sp] = applyTuning(sd.bsp, cfg, T);
    sol = ode45(f, [0 20], [0; 10; 0; 1; 0; 0; 0; zeros(6,1)], opt);
    t = (sol.x(end) - 0.5:0.0005:sol.x(end)).';  x = deval(sol, t).';  n = numel(t);
    s = sp.strips;  mpc = sp.massParams.com_t(:,1);  nS = numel(s.chord);
    al = zeros(n, nS);  spd = al;  Vb = zeros(n, 3);
    for i = 1:n
        R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));  V = R.'*x(i,8:10).';  om = x(i,11:13).';  Vb(i,:) = V.';
        for k = 1:nS
            vi = V + cross(om, [s.xgc_body(k); s.ygc_body(k); s.zgc_body(k)] - mpc);
            vc = s.chordDir(:,k).'*vi;  vn = s.normalDir(:,k).'*vi;
            al(i,k) = atan2(vn, vc);  spd(i,k) = hypot(vc, vn);
        end
    end
    om = x(:,11:13);
    fprintf('\nSEED %d, corrected model, last 0.5 s of a flat release (%.2f s flight)\n', sn, t(end));
    fprintf('  spin, body axes [chord normal span] (rad/s): mean %7.1f %7.1f %7.1f   swing (std) %6.1f %6.1f %6.1f\n', mean(om), std(om));
    fprintf('  CoM velocity, body axes (m/s):               mean %7.2f %7.2f %7.2f   swing (std) %6.2f %6.2f %6.2f\n', mean(Vb), std(Vb));
    fprintf('  world: descent %.2f m/s, sideways speed %.2f m/s\n', -mean(x(:,9)), mean(hypot(x(:,8), x(:,10))));
    fprintf('  strip (z mm)   angle of attack mean / min / max (deg)    speed (m/s)   |d(alpha)/dt| mean (rad/s)   S\n');
    for k = round(linspace(1, nS, 7))
        a = unwrap(al(:,k));  ad = gradient(a, t);
        fprintf('   %6.1f         %7.1f / %7.1f / %7.1f               %5.2f          %7.1f               %5.2f\n', 1e3*s.zgc_body(k), ...
            rad2deg(mean(a)), rad2deg(min(a)), rad2deg(max(a)), mean(spd(:,k)), mean(abs(ad)), mean(abs(ad)*s.chord(k)/2./spd(:,k)));
    end
end

function [v, term, dir] = ground(~, x)
    v = x(2);  term = 1;  dir = -1;
end
