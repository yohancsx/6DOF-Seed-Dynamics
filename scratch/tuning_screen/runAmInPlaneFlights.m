% RUNAMINPLANEFLIGHTS  Experiment 22: how the in-plane added-mass force (knob amInPlane)
% changes rotor spin, wobble and the rotor-to-tumbling transition, in free flight.
% Flat releases from rest, 10 m; a few pitch releases to see what it does to tumbling.
%   baseName = 'noStall' : corrections of experiment 17 + turning drag + Iversen lift
%   baseName = 'stall'   : the same + the stalled-force law
% Reported over the last second (or the whole flight where said):
%   spin        heading rate of the span axis about the vertical (rpm)
%   tilt        angle of the plate from level, mean and spread (deg)   [spread = wobble]
%   about span  rate of turning about the span axis (rpm)              [tumbling]
%   turns       net turns about the span over the whole flight
%   t_tumble    first time the seed has made 3 net turns about its span (s)
% Validation only; nothing is fitted to the drops.

here = fileparts(mfilename('fullpath'));  root = here;
while ~isfile(fullfile(root,'seedPaths.m')) && ~strcmp(root,fileparts(root)); root = fileparts(root); end
addpath(root);  seedPaths(root);  addpath(here);
if exist('baseName', 'var') ~= 1; baseName = 'noStall'; end
if exist('seedNums', 'var') ~= 1; seedNums = [5 10 16 26]; end
if exist('sList', 'var') ~= 1; sList = [1 0.7 0.4 0]; end
if exist('pitchSeeds', 'var') ~= 1; pitchSeeds = [5 16]; end
Tb = struct('finiteAR', 1, 'spanLift', 1, 'rotLiftAtCoP', 1, 'finiteCR', 3, 'munkRollX', 0, 'copShift', 1, 'turnDrag', 1, 'turnS0', 0.16, 'turnPow', 4);
if strcmp(baseName, 'stall'); Tb.stallShape = 0.45; end
cfg = struct('rhoFluid', 1.225, 'g', 9.81, 'enableAddedMass3D', true);
opt = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'Events', @ground);
rows = {};
fprintf('\nBASE %s\nseed release  amInPlane   time(s)  spin(rpm)  descent(m/s)  sideways(m/s)  tilt mean/spread   about span(rpm)  turns  t_tumble(s)\n', baseName);
for sn = seedNums
    sd = loadRealSeeds([], struct('seeds', sn));
    rels = {'flat'};  if ismember(sn, pitchSeeds); rels = {'flat', 'pitch'}; end
    for ir = 1:numel(rels)
        for sv = sList
            T = Tb;  T.amInPlane = sv;
            f = applyTuning(sd.bsp, cfg, T);
            if strcmp(rels{ir}, 'flat'); q0 = [1;0;0;0]; w0 = [0;0;0]; else; q0 = axisAngleToQuat([0;0;1], deg2rad(135)); w0 = [0;0;30]; end
            sol = ode45(f, [0 12], [0; 10; 0; q0; zeros(3,1); w0], opt);
            t = (0:0.001:sol.x(end)).';  x = deval(sol, t).';  n = numel(t);
            ang = zeros(n,1);  head = zeros(n,1);  tilt = zeros(n,1);
            for i = 1:n
                R = quatToRotm(x(i,4:7).'/norm(x(i,4:7)));
                ang(i) = atan2(R(2,1), R(2,2));  head(i) = atan2(R(3,3), R(1,3));  tilt(i) = acosd(abs(R(2,2)));
            end
            turns = unwrap(ang)/(2*pi);  hd = unwrap(head)/(2*pi);
            L = t >= t(end) - 1;  dtL = t(end) - t(find(L, 1));
            spin = (hd(end) - hd(find(L,1)))/dtL*60;  about = (turns(end) - turns(find(L,1)))/dtL*60;
            kt = find(abs(turns - turns(1)) >= 3, 1);  if isempty(kt); tt = NaN; else; tt = t(kt); end
            r = {sn, rels{ir}, sv, t(end), spin, -mean(x(L,9)), mean(hypot(x(L,8), x(L,10))), mean(tilt(L)), std(tilt(L)), about, turns(end) - turns(1), tt};
            rows(end+1,:) = r; %#ok<SAGROW>
            fprintf('%3d  %-6s   %4.1f       %5.2f   %7.0f     %5.2f         %5.2f        %5.1f / %4.1f       %7.0f      %6.1f   %5.2f\n', r{:});
        end
    end
end
Tres = cell2table(rows, 'VariableNames', {'seed', 'release', 'amInPlane', 'tEnd', 'spin_rpm', 'descent', 'sideways', 'tiltMean', 'tiltStd', 'aboutSpan_rpm', 'turns', 'tTumble'});
writetable(Tres, fullfile(here, sprintf('amInPlane_flights_%s.csv', baseName)));

function [v, term, dir] = ground(~, x)
    v = x(2);  term = 1;  dir = -1;
end
