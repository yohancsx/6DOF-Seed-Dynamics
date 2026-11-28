% DIGITISEIVERSEN  Two figures of Iversen (1979, J. Fluid Mech. 92, 327-348), READ BY EYE
% as pixel positions on the crops in digitised/ (IV79_fig16_crop.png, IV79_fig18_crop.png;
% cut from the page images, 1500 px wide). This script turns the pixel positions into
% values, writes the CSVs and draws the points back on the crops for checking.
% Both figures are Dupleich's (1941) free-falling plates as re-analysed by Iversen.
%
%   Fig. 16  lift of an autorotating plate, normalised:
%            f4 = CL / ( (V/U) * {A/[2 + sqrt(4 + A^2)]}^(1/3) )  vs  U t / nu
%            (V = edge speed, U = flight speed, A = span/chord, t = thickness)
%            Read: the solid line (this IS f4 in his eq. 22) and the data circles.
%   Fig. 18  drag coefficient of autorotating plates vs span/chord, three plate families.
%            The point of the figure: drag does not depend on span/chord.
% Expect about +/-2% on Fig. 16 values and +/-0.01 on Fig. 18 values.

outDir = fullfile(fileparts(mfilename('fullpath')), 'digitised');

%% ---- Fig. 16 (log-log) ---------------------------------------------------------------
% frame in crop pixels: x 20..2000 -> 152..1418, y 1..10 -> 657..33
xL = 152; xR = 1418; yB = 657; yT = 33;
ret = @(xpx) 20*10.^(2*(xpx - xL)/(xR - xL));
f4v = @(ypx) 10.^((yB - ypx)/(yB - yT));
line16 = [328 407; 400 413; 500 425; 595 443; 650 447; 760 446; 900 448; 972 455; 1050 464; 1120 477; 1165 488; 1215 500; 1300 520; 1400 545];
pts16  = [327 407; 346 407; 353 414; 367 396; 362 410; 373 416; 382 410; 383 417; 549 435; 556 438; 560 442; 566 434; 572 430; ...
          578 436; 583 446; 586 459; 592 452; 598 440; 639 414; 759 442; 972 455; 1048 464; 1048 468; 1120 475; 1125 471; ...
          1127 487; 1131 485; 1165 490; 1215 502; 1249 502; 1259 514; 1263 509; 1306 513; 1325 535; 1402 546];
C = imread(fullfile(outDir, 'IV79_fig16_crop.png'));
f = figure('Visible', 'off', 'Position', [50 50 1600 850]);  imshow(C); hold on;
plot(pts16(:,1), pts16(:,2), 'o', 'MarkerSize', 13, 'LineWidth', 1.2, 'Color', [0 0.6 0]);
plot(line16(:,1), line16(:,2), 'r+-', 'MarkerSize', 12, 'LineWidth', 1.2);
plot([xL xR xR xL xL], [yB yB yT yT yB], 'c:', 'LineWidth', 1);
for v = [50 100 200 500 1000]; xv = xL + (xR - xL)*log10(v/20)/2; plot([xv xv], [yB yB-25], 'c-', 'LineWidth', 1.5); end
for v = [2 3 5 7]; yv = yB - (yB - yT)*log10(v); plot([xL xL+25], [yv yv], 'c-', 'LineWidth', 1.5); end
title('Iversen 1979 Fig. 16, read by eye: red = the solid line (f_4), green = data circles, cyan = my axis calibration', 'FontSize', 9);
exportgraphics(f, fullfile(outDir, 'IV79_fig16_f4_check.png'), 'Resolution', 130);  close(f);
T16 = [table(repmat("line", size(line16,1), 1), round(ret(line16(:,1))), round(f4v(line16(:,2)), 2), 'VariableNames', {'series', 'Ret', 'f4'}); ...
       table(repmat("data", size(pts16,1), 1),  round(ret(pts16(:,1))),  round(f4v(pts16(:,2)), 2),  'VariableNames', {'series', 'Ret', 'f4'})];
writetable(T16, fullfile(outDir, 'IV79_fig16_f4.csv'));
disp(T16(T16.series == "line", :));

%% ---- Fig. 18 (linear) ----------------------------------------------------------------
% calibration from the tick marks: A = 1 at x 365, A = 5 at x 1181;  CD 0 at y 748, 1.2 at y 148
x0 = 161; xs = 204; y0 = 748; ys = 500;
sq  = [567 111; 634 110; 701 103; 769 107; 972 101];                      % squares:  t/c 0.020, Ut/nu 38-45, Uc/nu 3880-4540
dia = [320 189; 341 182; 362 180; 485 175; 566 168; 668 180; 770 179];    % diamonds: t/c 0.009, Ut/nu 86-104
cir = [770 198; 838 197; 974 199; 1180 205];                              % circles:  t/c 0.010, Ut/nu 42-47, Uc/nu 2150-2380
S = {'squares_tc0.020', sq; 'diamonds_tc0.009', dia; 'circles_tc0.010', cir};
C = imread(fullfile(outDir, 'IV79_fig18_crop.png'));
f = figure('Visible', 'off', 'Position', [50 50 1500 950]);  imshow(C); hold on;
col = {'r', [0 0.6 0], 'b'};  rows = {};
for k = 1:3
    d = S{k,2};
    plot(d(:,1), d(:,2), 'o', 'MarkerSize', 16, 'LineWidth', 1.4, 'Color', col{k});
    for j = 1:size(d,1); rows(end+1,:) = {S{k,1}, round((d(j,1) - x0)/xs, 2), round((y0 - d(j,2))/ys, 3)}; end %#ok<SAGROW>
end
for v = 1:5; plot(x0 + xs*v*[1 1], [y0 y0-40], 'c-', 'LineWidth', 1.5); end
for v = [0.4 0.8 1.2]; plot([157 197], (y0 - ys*v)*[1 1], 'c-', 'LineWidth', 1.5); end
title('Iversen 1979 Fig. 18, read by eye: red = squares, green = diamonds, blue = circles, cyan = my axis calibration', 'FontSize', 9);
exportgraphics(f, fullfile(outDir, 'IV79_fig18_CD_check.png'), 'Resolution', 130);  close(f);
T18 = cell2table(rows, 'VariableNames', {'series', 'aspectRatio', 'CD'});
writetable(T18, fullfile(outDir, 'IV79_fig18_CD.csv'));
disp(T18);
fprintf('Fig. 18: drag %.2f to %.2f over span/chord %.1f to %.1f; mean %.2f\n', min(T18.CD), max(T18.CD), min(T18.aspectRatio), max(T18.aspectRatio), mean(T18.CD));
