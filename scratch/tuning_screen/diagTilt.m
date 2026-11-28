% DIAGTILT  Which torques tilt the tumbling seed's span off level, and which hold it?
%
% A tumbling seed is a gyroscope: its angular momentum L lies (nearly) along the span.
% A torque ACROSS the span moves that axis:
%   the part along  u  (perpendicular to the axis, in the vertical plane) changes TILT;
%   the part along  h  (horizontal, perpendicular to the axis) makes it swing round
%                      (the spiral: rate = torque / (|L| cos tilt)).
% For every sample in a window, each torque is evaluated separately, rotated to the
% world frame, and projected on u (signed so + = more tilt) and on h. Averages are
% divided by |L| to give rates: deg/s of tilt, and rpm of spiral.
%   transl   translational lift + drag at the centre of pressure (strips)
%   rotLift  rotational lift (the CR term), by difference with CR = 0
%   damping  the strips' spin damping about their span axis
%   edge     tip (edge) drag
%   Munk     -V x P: the added-mass moment (k = 1, so all of it)
%   roll     the tuning layer's sideslip roll moment, when on
% Windows: GROWTH = tumbling, tilt between 5 and 15 deg, before it first passes 20;
%          STEADY = tumbling, last quarter of the drop.
% Seeds: an ideal plate (seed 18's strips made flat, straight, centred, with a
% diagonal inertia) and seed 18 as measured.

here = fileparts(mfilename('fullpath'));  outDir = here;
while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
addpath(here);  P = seedPaths(here);  addpath(outDir);

cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
sd  = loadRealSeeds([], struct('seeds', 18));
real18 = sd.bsp;  ideal = real18;
s = ideal.stripGeom.strips;  M = numel(s.chord);
s.chordDir = repmat([1;0;0], 1, M);  s.normalDir = repmat([0;1;0], 1, M);  s.spanDir = repmat([0;0;1], 1, M);
s.xgc_body(:) = 0;  s.ygc_body(:) = 0;
zc = sum(s.chord.*s.dz.*s.zgc_body)/sum(s.chord.*s.dz);  s.zgc_body = s.zgc_body - zc;  s.z_body = s.z_body - zc;
ideal.stripGeom.strips = s;
ideal.stripGeom.massParams.I_G_t(:,:,1) = diag(diag(ideal.stripGeom.massParams.I_G_t(:,:,1)));

cases = { 'ideal plate',  ideal,  0; ...
          'ideal plate',  ideal,  0.25; ...
          'seed 18',      real18, 0; ...
          'seed 18',      real18, 0.25 };
names = {'transl', 'rotLift', 'damping', 'edge', 'Munk', 'roll'};

for c = 1:size(cases, 1)
    kap = cases{c, 3};
    T = struct('k', 1, 'CDrot', 0.5);  if kap > 0; T.rollK = kap; end
    [f, sp] = applyTuning(cases{c, 2}, cfg, T);
    spF = sp;  spF.addedMassMomentMode = 'full';       % k = 1
    sp0 = spF; sp0.aero.CR = 0;
    bSpan = sum(sp.strips.dz);
    x0  = [0; 10; 0; axisAngleToQuat([0;0;1], deg2rad(135)); zeros(3,1); 0; 0; 2];
    if strcmp(cases{c,1}, 'ideal plate')               % a perfectly even plate needs a nudge to leave level
        x0(4:7) = quatMultiply(axisAngleToQuat([1;0;0], deg2rad(1)), x0(4:7));
    end
    opt = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'Events', @ground);
    sol = ode45(f, [0 20], x0, opt);
    dt = 0.001;  t = (0:dt:sol.x(end)).';  x = deval(sol, t).';  n = numel(t);

    ang = zeros(n,1);  head = zeros(n,1);  sy = zeros(n,1);
    for i = 1:n
        R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));
        ang(i) = atan2(R(2,1), R(2,2));  head(i) = atan2(R(3,3), R(1,3));  sy(i) = R(2,3);
    end
    turns = unwrap(ang)/(2*pi);  hd = unwrap(head)/(2*pi);
    w = round(0.1/dt);  ii = (1+w:n-w).';
    pr = zeros(n,1);  yr = zeros(n,1);
    pr(ii) = (turns(ii+w) - turns(ii-w))/(2*w*dt)*60;  yr(ii) = (hd(ii+w) - hd(ii-w))/(2*w*dt)*60;
    tumbling = abs(pr) > 300 & abs(pr) > 2*abs(yr);
    tilt = movmean(asind(abs(sy)), 2*w+1);
    i20 = find(tumbling & tilt > 20, 1);  if isempty(i20); i20 = n; end
    win.GROWTH = find(tumbling & tilt > 5 & tilt < 15 & (1:n).' < i20);
    win.STEADY = find(tumbling & t >= prctile(t, 75));

    fprintf('\n=== %s, roll term %.2f:  final tilt %.1f deg, spiral %.0f rpm, tumbling %.0f rpm, time to 20 deg tilt %.2f s\n', ...
        cases{c,1}, kap, median(tilt(win.STEADY)), median(abs(yr(win.STEADY))), median(abs(pr(win.STEADY))), t(i20));
    for wn = {'GROWTH', 'STEADY'}
        sel = win.(wn{1});
        if numel(sel) < 100; fprintf('  %-6s window too short (%d samples)\n', wn{1}, numel(sel)); continue; end
        sel = sel(1:max(1, floor(numel(sel)/4000)):end);          % cap the cost
        tiltRate = zeros(numel(sel), 6);  swing = zeros(numel(sel), 6);  Lmag = zeros(numel(sel), 1);  cosEl = Lmag;
        for j = 1:numel(sel)
            i = sel(j);  xi = x(i,:).';
            R = quatToRotm(xi(4:7)/norm(xi(4:7)));  om = xi(11:13);
            [~, a]  = seed6DOFODE3D(t(i), xi, spF);
            [~, a0] = seed6DOFODE3D(t(i), xi, sp0);
            tauStr = sum(a.tau_strip_body, 2);
            tauRot = tauStr - sum(a0.tau_strip_body, 2);
            st = spF.strips;  mp = getMassProperties(t(i), spF);  tauDamp = [0;0;0];
            for q = 1:numel(st.chord)
                pG = [st.xgc_body(q); st.ygc_body(q); st.zgc_body(q)];
                Tr = stripSpinDamping(st.chord(q), st.dz(q), st.spanDir(:,q).'*om, st.chordDir(:,q).'*(mp.c - pG), spF.aero.CD2, cfg.rhoFluid);
                tauDamp = tauDamp + Tr*st.spanDir(:,q);
            end
            tauRoll = [0;0;0];
            if kap > 0
                V = R.'*xi(8:10);  Fs = a.F_aero_body - a.F_edge;
                tauRoll = [-kap*bSpan*V(3)/max(norm(V),1e-6)*Fs(2); 0; 0];
            end
            tau = [tauStr - tauRot - tauDamp, tauRot, tauDamp, a.tau_edge, -a.tau_addedMass, tauRoll];   % body, 3x6
            Lw  = R*(mp.I_G*om);                       % angular momentum, world
            ax  = Lw/norm(Lw);  Y = [0;1;0];
            hh  = cross(Y, ax);  hh = hh/norm(hh);     % swing direction
            uu  = cross(ax, hh);                       % raises the axis
            sgn = sign(ax(2));  if sgn == 0; sgn = 1; end
            tw  = R*tau;
            tiltRate(j,:) = sgn*(uu.'*tw);  swing(j,:) = hh.'*tw;
            Lmag(j) = norm(Lw);  cosEl(j) = sqrt(1 - ax(2)^2);
        end
        Lm = mean(Lmag);
        tr = mean(tiltRate, 1)/Lm*180/pi;                          % deg/s of tilt
        sw = mean(swing, 1)/(Lm*mean(cosEl))*60/(2*pi);            % rpm of swing
        fprintf('  %-6s (tilt %4.1f deg, %5d samples)   %8s %8s %8s %8s %8s %8s | %8s\n', wn{1}, median(tilt(win.(wn{1}))), numel(sel), names{:}, 'sum');
        fprintf('     tilt rate from each torque (deg/s) %8.1f %8.1f %8.1f %8.1f %8.1f %8.1f | %8.1f\n', tr, sum(tr));
        fprintf('     swing rate from each torque (rpm)  %8.1f %8.1f %8.1f %8.1f %8.1f %8.1f | %8.1f   (observed spiral %.0f rpm)\n', sw, sum(sw), median(yr(win.(wn{1}))));
    end
end

function [v, term, dir] = ground(~, x)
    v = x(2);  term = 1;  dir = -1;
end
