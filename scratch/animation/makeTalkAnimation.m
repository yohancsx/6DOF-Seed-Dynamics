% MAKETALKANIMATION  One clean two-panel animation of the corrected model for a talk:
% the same real seed released flat (rotor) and with a small pitch spin (tumbling glide).
% Needs anim_seed<N>.mat from simulateForAnimation.m. Writes seed<N>_rotor_vs_tumbling.mp4
% and three still frames next to this file.
%
% Each half: a slim side view of the drop so far (left) and a follow-camera close-up of
% the seed (right), drawn from its CT-fitted plates at its true attitude. The top face is
% light, the underside dark, so flips are visible. Grid lines are fixed in space, 5 cm apart.

here = fileparts(mfilename('fullpath'));
if exist('seedNum', 'var') ~= 1; seedNum = 24; end
if exist('tWin', 'var') ~= 1;    tWin = [0.45 2.45]; end      % simulated seconds shown
if exist('slow', 'var') ~= 1;    slow = 12; end               % slow-motion factor
fps = 30;
L = load(fullfile(here, sprintf('anim_seed%d.mat', seedNum)));
sp = L.sp;  s = sp.strips;  com = sp.massParams.com_t(:, 1);
tf = (tWin(1) : 1/(fps*slow) : tWin(2)).';  nF = numel(tf);

% ---- seed geometry in body axes, relative to the CoM ---------------------------------
% The plates are joined into one continuous ribbon: the leading- and trailing-edge
% points of neighbouring plates are averaged where they meet.
nS = numel(s.chord);  [~, ord] = sort(s.zgc_body);
TEi = zeros(3, nS);  LEi = TEi;  TEo = TEi;  LEo = TEi;        % inner / outer span ends of each plate
for q = 1:nS
    i = ord(q);
    p = [s.xgc_body(i); s.ygc_body(i); s.zgc_body(i)] - com;
    c = s.chordDir(:, i)*s.chord(i)/2;  d = s.spanDir(:, i)*s.dz(i)/2;
    TEi(:, q) = p - c - d;  LEi(:, q) = p + c - d;  TEo(:, q) = p - c + d;  LEo(:, q) = p + c + d;
end
TEb = [TEi(:, 1), (TEo(:, 1:end-1) + TEi(:, 2:end))/2, TEo(:, end)];   % nS+1 stations
LEb = [LEi(:, 1), (LEo(:, 1:end-1) + LEi(:, 2:end))/2, LEo(:, end)];
Vb = [TEb, LEb].';  F = zeros(nS, 4);
for q = 1:nS; F(q, :) = [q, nS+1+q, nS+2+q, q+1]; end
nrmB = s.normalDir(:, ord);
tipB = (TEb(:, end) + LEb(:, end))/2;                        % one wing tip, marked so the turning can be followed
[ex, ey, ez] = sphere(14);  kern = [0.0035*ex(:), 0.0026*ey(:), 0.0075*ez(:)];   % kernel: chord, normal, span half-axes (m)
colTop = [0.87 0.70 0.42];  colBot = [0.42 0.28 0.14];  colKern = [0.30 0.20 0.10];
toPlot = @(W) W(:, [1 3 2]);                         % world [X Y Z] (Y up) -> plot [X Z Y]
az = 38;  el = 16;  camDir = [sind(az)*cosd(el), -cosd(az)*cosd(el), sind(el)];

% ---- per-release data at the frame times -----------------------------------------------
titles = {'Released flat: spins like a rotor', 'Released with a small pitch spin: tumbles and glides'};
D = struct([]);
for k = 1:2
    t = L.run(k).t;  x = L.run(k).x;
    D(k).x  = interp1(t, x, tf);
    D(k).t  = t;  D(k).pos = x(:, 1:3);
    n = numel(t);  ang = zeros(n,1);  head = zeros(n,1);
    for i = 1:n
        R = quatToRotmLocal(x(i, 4:7));
        ang(i) = atan2(R(2,1), R(2,2));  head(i) = atan2(R(3,3), R(1,3));
    end
    w = 200;  ii = (1+w:n-w).';
    rs = zeros(n,1);  rh = zeros(n,1);
    rs(ii) = (unwrap(ang(ii+w) ) - 0)/1;   %#ok<NASGU>  (placeholder, replaced below)
    ua = unwrap(ang)/(2*pi);  uh = unwrap(head)/(2*pi);
    rs(ii) = (ua(ii+w) - ua(ii-w))./(t(ii+w) - t(ii-w))*60;
    rh(ii) = (uh(ii+w) - uh(ii-w))./(t(ii+w) - t(ii-w))*60;
    rs(1:w) = rs(w+1);  rs(end-w+1:end) = rs(end-w);  rh(1:w) = rh(w+1);  rh(end-w+1:end) = rh(end-w);
    D(k).rpmSpan = interp1(t, abs(rs), tf);  D(k).rpmVert = interp1(t, abs(rh), tf);
    % side view: horizontal coordinate along the main horizontal direction of the path
    H = x(:, [1 3]);  [~, ~, Vp] = svd(H - mean(H, 1), 'econ');  hc = H*Vp(:, 1);  hc = hc - hc(1);
    if abs(min(hc)) > max(hc); hc = -hc; end
    D(k).side = [hc, 10 - x(:, 2)];                  % [sideways, height fallen]
end
sideMax = max(cellfun(@(q) max(abs(q(:, 1))), {D.side}));  sideMax = max(0.6, ceil(sideMax*2)/2);

% ---- figure ------------------------------------------------------------------------------
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [20 20 1280 720], 'MenuBar', 'none', 'ToolBar', 'none');
H = struct([]);  halfW = 0.5;  win = 0.052;
for k = 1:2
    x0 = (k-1)*halfW;
    axS = axes(fig, 'Position', [x0 + 0.035, 0.12, 0.085, 0.70]);  hold(axS, 'on');  box(axS, 'on');
    plot(axS, D(k).side(:,1), D(k).side(:,2), '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 1);
    H(k).sidePath = plot(axS, NaN, NaN, '-', 'Color', [0.15 0.35 0.75], 'LineWidth', 1.6);
    H(k).sideDot  = plot(axS, NaN, NaN, 'o', 'MarkerSize', 6, 'MarkerFaceColor', [0.85 0.2 0.1], 'MarkerEdgeColor', 'k');
    set(axS, 'YDir', 'reverse', 'XLim', [-0.25 sideMax], 'YLim', [0 10], 'FontSize', 9, 'TickDir', 'out');
    ylabel(axS, 'height fallen (m)');  xlabel(axS, 'sideways (m)');
    axC = axes(fig, 'Position', [x0 + 0.145, 0.13, 0.345, 0.72]);  hold(axC, 'on');
    H(k).ax = axC;
    H(k).trail = plot3(axC, NaN, NaN, NaN, '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 1);
    H(k).tip   = plot3(axC, NaN, NaN, NaN, 'o', 'MarkerSize', 9, 'MarkerFaceColor', [0.85 0.15 0.1], 'MarkerEdgeColor', 'k');
    H(k).seed  = patch(axC, 'Faces', F, 'Vertices', zeros(2*nS+2, 3), 'FaceColor', 'flat', 'FaceVertexCData', repmat(colTop, nS, 1), ...
                       'EdgeColor', [0.30 0.22 0.12], 'LineWidth', 0.4);
    H(k).kern  = surf(axC, zeros(15), zeros(15), zeros(15), 'FaceColor', colKern, 'EdgeColor', 'none');
    axis(axC, 'equal');  grid(axC, 'on');  box(axC, 'on');  view(axC, az, el);
    set(axC, 'XTickLabel', [], 'YTickLabel', [], 'ZTickLabel', [], 'GridAlpha', 0.25, 'Projection', 'orthographic', ...
             'XTick', -20:0.05:20, 'YTick', -20:0.05:20, 'ZTick', -20:0.05:20, 'TickLength', [0 0]);
    annotation(fig, 'textbox', [x0 + 0.02, 0.86, 0.46, 0.07], 'String', titles{k}, 'EdgeColor', 'none', ...
               'FontSize', 17, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    H(k).txt = annotation(fig, 'textbox', [x0 + 0.145, 0.035, 0.345, 0.085], 'String', '', 'EdgeColor', 'none', ...
               'FontSize', 13, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
annotation(fig, 'line', [0.5 0.5], [0.04 0.95], 'Color', [0.8 0.8 0.8]);
hClock = annotation(fig, 'textbox', [0.30 0.945, 0.40, 0.05], 'String', '', 'EdgeColor', 'none', 'FontSize', 12, ...
                    'HorizontalAlignment', 'center', 'Color', [0.3 0.3 0.3]);
annotation(fig, 'textbox', [0.005 0.0, 0.99, 0.03], 'EdgeColor', 'none', 'FontSize', 9, 'Color', [0.45 0.45 0.45], 'HorizontalAlignment', 'right', ...
    'String', sprintf('Simulation (work in progress): strip-theory flight model with short-plate corrections. Seed %d, shape and mass from CT. Same seed, same model; only the release differs.', seedNum));

vw = VideoWriter(fullfile(here, sprintf('seed%d_rotor_vs_tumbling.mp4', seedNum)), 'MPEG-4');
vw.FrameRate = fps;  vw.Quality = 92;  open(vw);
stills = round([0.25 0.55 0.9]*nF);
for j = 1:nF
    for k = 1:2
        xj = D(k).x(j, :);  R = quatToRotmLocal(xj(4:7));  r = xj(1:3);
        Vw = toPlot(Vb*R.' + r);
        nW = toPlot((R*nrmB).');                                  % plate normals, plot coords
        up = (nW*camDir.') > 0;
        set(H(k).seed, 'Vertices', Vw, 'FaceVertexCData', up*colTop + (~up)*colBot);
        Kw = toPlot(kern*R.' + r);
        set(H(k).kern, 'XData', reshape(Kw(:,1), 15, 15), 'YData', reshape(Kw(:,2), 15, 15), 'ZData', reshape(Kw(:,3), 15, 15));
        m = D(k).t <= tf(j) & D(k).t >= tf(j) - 0.35;
        Tr = toPlot(D(k).pos(m, :));  set(H(k).trail, 'XData', Tr(:,1), 'YData', Tr(:,2), 'ZData', Tr(:,3));
        Tp = toPlot((R*tipB).' + r);  set(H(k).tip, 'XData', Tp(1), 'YData', Tp(2), 'ZData', Tp(3));
        c = toPlot(r);
        set(H(k).ax, 'XLim', c(1) + [-win win], 'YLim', c(2) + [-win win], 'ZLim', c(3) + [-win win]);
        ms = D(k).t <= tf(j);
        set(H(k).sidePath, 'XData', D(k).side(ms, 1), 'YData', D(k).side(ms, 2));
        is = find(ms, 1, 'last');  set(H(k).sideDot, 'XData', D(k).side(is, 1), 'YData', D(k).side(is, 2));
        set(H(k).txt, 'String', {sprintf('spinning about the vertical: %4.0f rpm', round(D(k).rpmVert(j), -1)), ...
                                 sprintf('turning about its own span: %4.0f rpm', round(D(k).rpmSpan(j), -1))});
    end
    set(hClock, 'String', sprintf('time since release %.2f s   (shown %dx slower)', tf(j), slow));
    drawnow;
    fr = getframe(fig);
    writeVideo(vw, fr);
    if any(j == stills)
        imwrite(fr.cdata, fullfile(here, sprintf('seed%d_still_%d.png', seedNum, find(stills == j))));
    end
end
close(vw);  close(fig);
fprintf('wrote %d frames (%.1f s of video) to %s\n', nF, nF/fps, fullfile(here, sprintf('seed%d_rotor_vs_tumbling.mp4', seedNum)));

function R = quatToRotmLocal(q)
    q = q(:)/norm(q);  q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    R = [1-2*(q2^2+q3^2), 2*(q1*q2-q0*q3), 2*(q1*q3+q0*q2);
         2*(q1*q2+q0*q3), 1-2*(q1^2+q3^2), 2*(q2*q3-q0*q1);
         2*(q1*q3-q0*q2), 2*(q2*q3+q0*q1), 1-2*(q1^2+q2^2)];
end
