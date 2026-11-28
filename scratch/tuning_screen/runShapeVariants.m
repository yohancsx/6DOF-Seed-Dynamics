% RUNSHAPEVARIANTS  What makes the simulated tumbling seed spiral and tilt?
%
% Each real seed is flown as measured and with parts of its shape removed. Only the
% strip geometry changes; mass, CoM and inertia stay the measured ones.
%   as measured   the CT-fitted plates
%   no bow        every strip's span axis turned back into the body x-z plane and its
%                 centre put at y = 0 (twist and sweep kept)
%   no twist      every strip's chord turned as close to body x as its span axis
%                 allows (bow and sweep kept)
%   flat          both of the above
%   flat+straight flat, and also no sweep: span axes along body z, strip centres on
%                 the span line (x = 0). A straight strip of the same chords.
% Tuning layer: k = 1, rotational damping 0.5 (the setting in which seeds tumble at
% about the measured rate). Releases: pitch (tumbling) and flat (rotor).
% Numbers for the tumbling state are on the MEAN flight path (net glide), not on the
% instantaneous sideways speed.

here = fileparts(mfilename('fullpath'));  outDir = here;
while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
addpath(here);  P = seedPaths(here);  addpath(outDir);

seedNums = [10 18 9 20 5 24 7 16];
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
if exist('Tbase', 'var') ~= 1; Tbase = struct('k', 1, 'CDrot', 0.5); end
T = Tbase;
% optional: tunings = {name, struct; ...} runs the AS-MEASURED shape under each tuning
% instead of the shape variants (used for the sideslip roll-moment test).
useTunings = exist('tunings', 'var') == 1;
if useTunings; variants = tunings(:,1).'; end
if exist('variants', 'var') ~= 1; variants = {'as measured', 'no bow', 'no twist', 'flat', 'flat+straight'}; end
if exist('saveName', 'var') ~= 1; saveName = 'shape_variants.mat'; end
% extra variants (follow-up): 'centred' = flat+straight with the wing's area centre moved
% onto the CoM along the span; 'centred+diagI' = that, with the products of inertia zeroed.
seeds = loadRealSeeds([], struct('seeds', seedNums));
nS = numel(seeds);  nV = numel(variants);

[VV, SS, RR] = ndgrid(1:nV, 1:nS, 1:2);  n = numel(VV);  out = cell(1, n);
bspAll = {seeds.bsp};
parfor j = 1:n
    if useTunings
        out{j} = oneRun(bspAll{SS(j)}, cfg, tunings{VV(j), 2}, RR(j)); %#ok<PFBNS>
    else
        out{j} = oneRun(reshapeSeed(bspAll{SS(j)}, variants{VV(j)}), cfg, T, RR(j)); %#ok<PFBNS>
    end
end
out = [out{:}];
save(fullfile(outDir, saveName), 'out', 'VV', 'SS', 'RR', 'variants', 'seedNums', 'T');

md = @(v) median(v(~isnan(v)));
fprintf('\n8 seeds %s, tuning k = 1, CDrot = 0.5.  Medians over seeds.\n', mat2str(seedNums));
fprintf('%-26s | PITCH release: %5s %5s %7s %5s %6s %6s %6s | FLAT release: %6s %6s %6s\n', 'variant', ...
        'nTumb', 'S', 'spiral', 'tilt', 'glide', 'CLnet', 'CDnet', 'lam', 'spin', 'tumb');
fprintf('%-26s |                %5s %5.2f %7.0f %5s %6s %6.2f %6.2f |               %6.2f %6.0f %6s\n', 'MEASURED', ...
        '', 0.44, 38, '', '30-40', 0.62, 1.06, 0.43, 360, '~0');
for v = 1:nV
    a = out(VV(:).' == v & RR(:).' == 2);  b = out(VV(:).' == v & RR(:).' == 1);
    tb = ~isnan([a.S]);
    fprintf('%-26s |                %3d/%d %5.2f %7.0f %5.1f %6.1f %6.2f %6.2f |               %6.2f %6.0f %6.2f\n', variants{v}, ...
        nnz(tb), nS, md([a.S]), md(abs([a.spiral])), md([a.tilt]), md([a.glide]), md([a.CL]), md([a.CD]), ...
        md([b.lam]), md(abs([b.spinRpm])), md([b.tumbFrac]));
end
fprintf('\nper seed, PITCH release: spiral rpm / glide deg\n%-26s', 'variant');  fprintf(' %12d', seedNums);  fprintf('\n');
for v = 1:nV
    fprintf('%-26s', variants{v});
    for s = 1:nS
        a = out(VV(:).' == v & SS(:).' == s & RR(:).' == 2);
        fprintf(' %6.0f/%5.1f', abs(a.spiral), a.glide);
    end
    fprintf('\n');
end
fprintf(['\nS = w c/2U; spiral = turning rate of the span heading (rpm); tilt = span axis from level (deg);\n' ...
         'glide = mean flight path from vertical (deg); CLnet, CDnet on the mean path; lam = rotor tip speed / descent.\n']);


% ===========================================================================
function bsp = reshapeSeed(bsp, variant)
    s = bsp.stripGeom.strips;  M = numel(s.chord);
    noBow   = any(strcmp(variant, {'no bow', 'flat', 'flat+straight', 'centred', 'centred+diagI'}));
    noTwist = any(strcmp(variant, {'no twist', 'flat', 'flat+straight', 'centred', 'centred+diagI'}));
    straight = any(strcmp(variant, {'flat+straight', 'centred', 'centred+diagI'}));
    centred  = any(strcmp(variant, {'centred', 'centred+diagI'}));
    for i = 1:M
        c = s.chordDir(:,i);  sd = s.spanDir(:,i);
        if noBow
            a  = atan2(sd(2), sd(3));                     % rotate about body x until span has no y part
            Rx = [1 0 0; 0 cos(a) -sin(a); 0 sin(a) cos(a)];
            c = Rx*c;  sd = Rx*sd;
        end
        if straight; sd = [0; 0; 1]; end
        if noTwist
            c = [1; 0; 0] - sd*sd(1);  c = c/norm(c);     % chord as close to body x as the span axis allows
        elseif straight
            c = c - sd*(sd.'*c);  c = c/norm(c);          % keep the twist, re-square the frame
        end
        s.chordDir(:,i) = c;  s.spanDir(:,i) = sd;  s.normalDir(:,i) = cross(sd, c);
    end
    if noBow;    s.ygc_body(:) = 0; end
    if straight; s.xgc_body(:) = 0; end
    if centred
        zc = sum(s.chord.*s.dz.*s.zgc_body)/sum(s.chord.*s.dz);
        s.zgc_body = s.zgc_body - zc;  s.z_body = s.z_body - zc;
    end
    if strcmp(variant, 'centred+diagI')
        I = bsp.stripGeom.massParams.I_G_t(:,:,1);
        bsp.stripGeom.massParams.I_G_t(:,:,1) = diag(diag(I));
    end
    bsp.stripGeom.strips = s;
end

function r = oneRun(bsp, cfg, T, rel)
    r = struct('S', NaN, 'spiral', NaN, 'tilt', NaN, 'glide', NaN, 'CL', NaN, 'CD', NaN, 'lam', NaN, 'spinRpm', NaN, 'tumbFrac', NaN, 'CDpl', NaN);
    try
        sg = bsp.stripGeom;  span = sum(sg.strips.dz);  area = sum(sg.strips.chord.*sg.strips.dz);
        chord = area/span;   WL = sg.massParams.M_total/area;
        f = applyTuning(bsp, cfg, T);
        if rel == 1; q0 = [1;0;0;0]; w0 = [0;0;0];
        else;        q0 = axisAngleToQuat([0;0;1], deg2rad(135)); w0 = [0;0;2]; end
        opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, 'Events', @ground);
        sol = ode45(f, [0 20], [0; 10; 0; q0(:); zeros(3,1); w0], opt);
        dt = 0.002;  t = (0:dt:sol.x(end)).';  x = deval(sol, t).';  n = numel(t);
        if n < 400; return; end
        ang = zeros(n,1);  head = zeros(n,1);  sy = zeros(n,1);
        for i = 1:n
            R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));
            ang(i) = atan2(R(2,1), R(2,2));  head(i) = atan2(R(3,3), R(1,3));  sy(i) = R(2,3);
        end
        turns = unwrap(ang)/(2*pi);  hd = unwrap(head)/(2*pi);
        w = round(0.1/dt);  ii = (1+w:n-w).';
        pr = zeros(n,1);  yr = zeros(n,1);
        pr(ii) = (turns(ii+w) - turns(ii-w))/(2*w*dt)*60;  yr(ii) = (hd(ii+w) - hd(ii-w))/(2*w*dt)*60;
        valid = false(n,1);  valid(ii) = true;
        tumbling = abs(pr) > 300 & abs(pr) > 2*abs(yr);
        r.tumbFrac = mean(tumbling(valid));
        e = valid & t >= prctile(t, 75);
        if rel == 2
            et = e & tumbling;
            if nnz(et) > 0.5*nnz(e)
                Vm = mean(x(et, 8:10), 1);  U = norm(Vm);
                r.glide  = atan2d(hypot(Vm(1), Vm(3)), -Vm(2));
                qd = 0.5*cfg.rhoFluid*U^2;
                r.CL = WL*cfg.g*sind(r.glide)/qd;  r.CD = WL*cfg.g*cosd(r.glide)/qd;
                r.S  = median(abs(pr(et)))*2*pi/60*chord/(2*U);
                r.spiral = median(yr(et));
                r.tilt   = median(asind(abs(sy(et))));
            end
        else
            er = e & ~tumbling;
            if nnz(er) > 0.2*nnz(e)
                Vr = median(-x(er, 9));
                r.spinRpm = median(yr(er));
                r.lam = abs(r.spinRpm)*2*pi/60*(span/2)/Vr;  r.CDpl = WL*cfg.g/(0.5*cfg.rhoFluid*Vr^2);
            end
        end
    catch err
        warning('runShapeVariants:runFailed', '%s', err.message);
    end
end

function [v, term, dir] = ground(~, x)
    v = x(2);  term = 1;  dir = -1;
end
