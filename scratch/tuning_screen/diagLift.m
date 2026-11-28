% DIAGLIFT  Where does the lift of a simulated tumbling seed come from, and why does
% it not follow the rotational-lift coefficient CR?
%
% For each seed and tuning: fly the pitch release, take the tumbling part of the end
% window, and at every sample re-evaluate the aerodynamic force (the RHS's second
% output), once as tuned and once with CR = 0. The difference is the rotational-lift
% force; the rest is translational lift + drag (+ edge drag). Each is averaged in the
% WORLD frame and resolved along the mean flight path:
%   drag  = component against the mean velocity
%   lift  = component perpendicular to it, in the vertical plane of the glide
%   side  = horizontal component perpendicular to both (should average ~0)
% all as coefficients on planform area and the mean flight speed, so that the
% totals are comparable with the measured C_L 0.62 and C_D 1.06.
% It also reports how the seed is oriented while tumbling, because the 2D estimate
% C_L = 2*CR*S assumes the span is level and square to the flight path.

here = fileparts(mfilename('fullpath'));  outDir = here;
while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
addpath(here);  P = seedPaths(here);  addpath(outDir);

seedNums = [10 18 9 20];
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
Tset = { 'k1 CDrot0.5 CR1.1', struct('k', 1, 'CDrot', 0.5); ...
         'k1 CDrot0.5 CR1.5', struct('k', 1, 'CDrot', 0.5, 'CR', 1.5); ...
         'k1 CDrot0.5 CR0.7', struct('k', 1, 'CDrot', 0.5, 'CR', 0.7) };
seeds = loadRealSeeds([], struct('seeds', seedNums));

fprintf(['%-4s %-18s | %5s %5s %5s | %6s %6s %6s | %6s %6s | %6s %6s | %6s %6s | %5s %5s %5s\n'], 'seed', 'tuning', ...
    'S', 'U', 'glide', 'CLtot', 'CDtot', 'side', 'CL_rot', 'CD_rot', 'CL_tr', 'CD_tr', '2CR*S', 'rotEff', 'tilt', 'sweep', 'spir');
for s = 1:numel(seeds)
    sg = seeds(s).bsp.stripGeom;
    span = sum(sg.strips.dz);  area = sum(sg.strips.chord.*sg.strips.dz);  chord = area/span;  M = sg.massParams.M_total;
    for c = 1:size(Tset, 1)
        T = Tset{c, 2};
        [f, sp] = applyTuning(seeds(s).bsp, cfg, T);
        sp0 = sp;  sp0.aero.CR = 0;                       % same seed, no rotational lift
        x0  = [0; 10; 0; axisAngleToQuat([0;0;1], deg2rad(135)); zeros(3,1); 0; 0; 2];
        opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'Events', @ground);
        sol = ode45(f, [0 20], x0, opt);
        dt = 0.001;  t = (0:dt:sol.x(end)).';  x = deval(sol, t).';  n = numel(t);

        ang = zeros(n,1);  sW = zeros(n,3);  head = zeros(n,1);
        for i = 1:n
            R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));
            ang(i) = atan2(R(2,1), R(2,2));  sW(i,:) = R(:,3).';  head(i) = atan2(R(3,3), R(1,3));
        end
        turns = unwrap(ang)/(2*pi);  hd = unwrap(head)/(2*pi);
        w = round(0.1/dt);  ii = (1+w:n-w).';
        pr = zeros(n,1);  yr = zeros(n,1);
        pr(ii) = (turns(ii+w) - turns(ii-w))/(2*w*dt)*60;  yr(ii) = (hd(ii+w) - hd(ii-w))/(2*w*dt)*60;
        sel = find(t >= prctile(t, 75) & abs(pr) > 300 & abs(pr) > 2*abs(yr));
        if numel(sel) < 200
            fprintf('%-4d %-18s | not tumbling in the end window\n', seeds(s).seedNum, Tset{c,1});  continue
        end

        Ftot = zeros(numel(sel), 3);  Frot = Ftot;
        for j = 1:numel(sel)
            i = sel(j);
            [~, a]  = seed6DOFODE3D(t(i), x(i,:).', sp);
            [~, a0] = seed6DOFODE3D(t(i), x(i,:).', sp0);
            Ftot(j,:) = a.F_aero_inertial.';
            Frot(j,:) = (a.F_aero_inertial - a0.F_aero_inertial).';
        end
        Ftr = Ftot - Frot;
        V   = x(sel, 8:10);
        Vm  = mean(V, 1);  U = norm(Vm);  vh = Vm/U;                 % mean flight path
        up  = [0 1 0];
        side = cross(vh, up);  side = side/norm(side);                % horizontal, across the path
        lft  = cross(side, vh);                                       % perpendicular to path, in the glide plane (up-ish)
        q   = 0.5*cfg.rhoFluid*U^2*area;
        res = @(F) [dot(mean(F,1), lft), -dot(mean(F,1), vh), dot(mean(F,1), side)]/q;
        cT = res(Ftot);  cR = res(Frot);  cTr = res(Ftr);
        S  = median(abs(pr(sel)))*2*pi/60*chord/(2*U);
        glide = atan2d(hypot(Vm(1), Vm(3)), -Vm(2));
        tilt  = median(asind(abs(sW(sel,2))));                        % span axis from horizontal
        sweep = median(acosd(abs(sW(sel,:)*vh.')));                   % span axis from the flight path (90 = square to it)
        CR = 1.1;  if isfield(T, 'CR'); CR = T.CR; end
        fprintf('%-4d %-18s | %5.2f %5.2f %5.1f | %6.2f %6.2f %6.2f | %6.2f %6.2f | %6.2f %6.2f | %6.2f %6.2f | %5.1f %5.1f %5.0f\n', ...
            seeds(s).seedNum, Tset{c,1}, S, U, glide, cT(1), cT(2), cT(3), cR(1), cR(2), cTr(1), cTr(2), 2*CR*S, cR(1)/(2*CR*S), ...
            tilt, sweep, median(yr(sel)));
    end
end
fprintf(['\nCLtot/CDtot: mean aero force resolved on the MEAN flight path (weight check: CLtot = W sin(glide)/q, CDtot = W cos(glide)/q).\n' ...
         'CL_rot/CD_rot: the rotational-lift term alone.  CL_tr/CD_tr: translational lift + drag (+ edge drag).\n' ...
         '2CR*S: the rotational lift a level span square to the path would give.  rotEff = CL_rot / (2CR*S).\n' ...
         'tilt: span axis from horizontal (deg).  sweep: span axis from the flight path (90 = square).  spir: spiral rate (rpm).\n']);

function [v, term, dir] = ground(~, x)
    v = x(2);  term = 1;  dir = -1;
end
