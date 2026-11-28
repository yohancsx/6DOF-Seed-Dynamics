% DIGITISEFIGURES  Read curves off published figures, and draw every digitised point
% back on top of the original figure so it can be checked by eye.
%
% INPUT   high-resolution page images (PNG) of the papers, in pageDir. They were
%         rendered from the PDFs at 4800 px page width; they are not stored in the repo.
% OUTPUT  in digitised/ :  <name>.csv  the numbers
%                          <name>_check.png  the figure with the digitised points on it
% METHOD  The plot frame is found from its long dark lines and gives the pixel-to-data
%         map (the frame edges are the axis limits). Coloured series are separated by
%         hue; at each known angle (every 5 deg) the value is the median height of that
%         colour's pixels in a narrow column. Marker-only plots use blob centroids.
% Figures:
%   R10 Fig. 2   Richards (2010): normal force vs angle of attack, 7 tilts, side ratios 1, 2, 4
%   R10 Fig. 3   Richards (2010): small-angle slope vs effective aspect ratio
%   R08 Fig. 3d  Richards et al. (2008): normal force vs angle, aspect ratio 1, 4, 0.25
%   (R08 Fig. 4d and MV10 Fig. 1 are handled in digitiseByEye.m)

if exist('pageDir', 'var') ~= 1
    pageDir = 'C:\Users\yohan\AppData\Local\Temp\claude\49cf1f6f46f7eb7a\d899efcf-2c91-4685-8687-6f042b1877c5\scratchpad\hires';
end
outDir = fullfile(fileparts(mfilename('fullpath')), 'digitised');
if ~exist(outDir, 'dir'); mkdir(outDir); end

%% ---- R10 Fig. 2: CN vs angle of attack, per tilt ---------------------------------
I = loadPage(pageDir, 'r10_p02');  sc = size(I,2)/1623;
panels = {[934 1437 472 830], [934 1437 938 1297], [934 1437 1405 1763]};   % rough frames, display px
SR = [1 2 4];  alpha = 0:5:90;  tilt = [0 15 30 45 60 75 90];
% hue classes (H range, V range) for the seven tilt colours
cls = { 'navy',    [0.635 0.690], [0.30 1.00], [0.33 1.00]; ...     % tilt 0   {name, hue, value, saturation}
        'magenta', [0.810 0.860], [0.75 1.00], [0.45 1.00]; ...     % 15
        'green',   [0.370 0.440], [0.50 1.00], [0.33 1.00]; ...     % 30
        'blue',    [0.550 0.600], [0.68 1.00], [0.33 1.00]; ...     % 45
        'purple',  [0.730 0.815], [0.55 0.90], [0.14 0.45]; ...     % 60  (a pale purple, thin line)
        'red',     [0.960 1.030], [0.30 1.00], [0.33 1.00]; ...     % 75  (hue wraps past 1)
        'teal',    [0.475 0.535], [0.40 1.00], [0.33 1.00] };       % 90
for p = 1:3
    [C, fr] = cropFrame(I, round(panels{p}*sc), round(25*sc));
    px = @(a) fr.xL + (fr.xR - fr.xL)*a/90;             % data -> pixel
    py = @(v) fr.yB + (fr.yT - fr.yB)*v/1.8;
    hsv = rgb2hsv(C);  H = hsv(:,:,1); S = hsv(:,:,2); V = hsv(:,:,3);
    H2 = H;  H2(H < 0.03) = H2(H < 0.03) + 1;           % unwrap red
    CN = nan(numel(alpha), numel(tilt));  nPix = zeros(size(CN));
    halfW = round(2.2*sc);
    inside = false(size(H));  inside(round(fr.yT)+3:round(fr.yB)+6, :) = true;
    for k = 1:numel(tilt)
        m = S >= cls{k,4}(1) & S <= cls{k,4}(2) & V >= cls{k,3}(1) & V <= cls{k,3}(2) & H2 >= cls{k,2}(1) & H2 <= cls{k,2}(2) & inside;
        for a = 1:numel(alpha)
            xc = round(px(alpha(a)));
            cols = max(1, xc-halfW) : min(size(m,2), xc+halfW);
            [yy, ~] = find(m(:, cols));
            nPix(a,k) = numel(yy);
            if numel(yy) >= 6
                CN(a,k) = 1.8*(median(yy) - fr.yB)/(fr.yT - fr.yB);
            end
        end
    end
    CN(1,:) = 0;        % the paper zeroes the force at 0 deg (used to correct misalignment)
    T = array2table([alpha(:), round(CN, 3)], 'VariableNames', ['alpha_deg', compose('tilt%d', tilt)]);
    name = sprintf('R10_fig2_CN_SR%d', SR(p));
    writetable(T, fullfile(outDir, [name '.csv']));
    fprintf('\n%s  (frame px: x %.0f-%.0f, y %.0f-%.0f; hidden points = NaN)\n', name, fr.xL, fr.xR, fr.yT, fr.yB);
    disp(T);
    % overlay
    f = figure('Visible', 'off', 'Position', [50 50 1500 1100]);  imshow(C); hold on;
    colr = [0 0 0.55; 1 0 1; 0 0.6 0.2; 0.2 0.6 1; 0.5 0.2 0.7; 0.6 0 0; 0 0.6 0.6];
    for k = 1:numel(tilt)
        ok = ~isnan(CN(:,k));
        plot(px(alpha(ok)), py(CN(ok,k)), 'o', 'MarkerSize', 9, 'MarkerEdgeColor', 'k', 'LineWidth', 1.3, 'MarkerFaceColor', 'none');
        plot(px(alpha(ok)), py(CN(ok,k)), '.', 'MarkerSize', 7, 'Color', 'y');
    end
    plot([fr.xL fr.xR fr.xR fr.xL fr.xL], [fr.yB fr.yB fr.yT fr.yT fr.yB], 'c:', 'LineWidth', 1);
    title(sprintf('Richards 2010 Fig. 2, side ratio %d: black rings = digitised points; dotted box = frame used (0-90 deg, 0-1.8)', SR(p)), 'FontSize', 9);
    exportgraphics(f, fullfile(outDir, [name '_check.png']), 'Resolution', 130);  close(f);
end

%% ---- R10 Fig. 3: small-angle slope vs effective aspect ratio ----------------------
I = loadPage(pageDir, 'r10_p03');  sc = size(I,2)/1623;
[C, fr] = cropFrame(I, round([222 637 678 1100]*sc), round(20*sc), 185);
px = @(a) fr.xL + (fr.xR - fr.xL)*a/5;   py = @(v) fr.yB + (fr.yT - fr.yB)*v/4;
hsv = rgb2hsv(C);  H = hsv(:,:,1); S = hsv(:,:,2); V = hsv(:,:,3);
mk = { 'SR4', S > 0.3 & H > 0.52 & H < 0.66; ...
       'SR2', S > 0.3 & H > 0.25 & H < 0.45; ...
       'SR1', S > 0.45 & (H < 0.04 | H > 0.96) };
rows = {};  f = figure('Visible', 'off', 'Position', [50 50 1300 1200]);  imshow(C); hold on;
for k = 1:3
    m = imopen(mk{k,2}, strel('disk', 4));
    cc = regionprops(m, 'Centroid', 'Area');
    cc = cc([cc.Area] > 150);
    for j = 1:numel(cc)
        c = cc(j).Centroid;
        if c(1) > fr.xR + 5; continue; end            % legend
        AR = 5*(c(1) - fr.xL)/(fr.xR - fr.xL);  g = 4*(c(2) - fr.yB)/(fr.yT - fr.yB);
        rows(end+1, :) = {mk{k,1}, round(AR, 2), round(g, 2), cc(j).Area}; %#ok<SAGROW>
        plot(c(1), c(2), 'o', 'MarkerSize', 16, 'MarkerEdgeColor', 'k', 'LineWidth', 1.4);
        text(c(1)+18, c(2)-18, sprintf('%.2f, %.2f', AR, g), 'FontSize', 8, 'Color', 'k');
    end
end
plot([fr.xL fr.xR fr.xR fr.xL fr.xL], [fr.yB fr.yB fr.yT fr.yT fr.yB], 'c:', 'LineWidth', 1);
title('Richards 2010 Fig. 3: rings = digitised markers (aspect ratio, slope per rad); dotted box = frame used (0-5, 0-4)', 'FontSize', 9);
exportgraphics(f, fullfile(outDir, 'R10_fig3_slope_check.png'), 'Resolution', 130);  close(f);
T = cell2table(rows, 'VariableNames', {'series', 'aspectRatio', 'slope_per_rad', 'blobArea_px'});
T = sortrows(T, {'series', 'aspectRatio'});
writetable(T, fullfile(outDir, 'R10_fig3_slope.csv'));
fprintf('\nR10_fig3_slope (large blobArea = two markers merged)\n');  disp(T);

%% ---- R08 Fig. 3d: CN vs angle, AR 1, 4, 0.25 (greyscale markers) ------------------
I = loadPage(pageDir, 'r08_p05');  sc = size(I,2)/1596;
[C, fr] = cropFrame(I, round([852 1420 1598 1977]*sc), round(20*sc));
px = @(a) fr.xL + (fr.xR - fr.xL)*a/90;   py = @(v) fr.yB + (fr.yT - fr.yB)*v/2;
G = rgb2gray(C);
ink = G < 215;
blob = imopen(ink, strel('disk', round(1.7*sc)));          % removes lines, keeps markers
cc = regionprops(blob, G, 'Centroid', 'Area', 'MeanIntensity');
rows = {};  f = figure('Visible', 'off', 'Position', [50 50 1500 1100]);  imshow(C); hold on;
for j = 1:numel(cc)
    c = cc(j).Centroid;
    if c(1) < fr.xL - 8 || c(1) > fr.xR + 8 || c(2) < fr.yT - 8 || c(2) > fr.yB + 8; continue; end
    if cc(j).Area < 60 || cc(j).Area > 2500; continue; end
    a = 90*(c(1) - fr.xL)/(fr.xR - fr.xL);  v = 2*(c(2) - fr.yB)/(fr.yT - fr.yB);
    rows(end+1, :) = {round(a, 1), round(v, 3), round(cc(j).MeanIntensity), cc(j).Area}; %#ok<SAGROW>
    plot(c(1), c(2), 'o', 'MarkerSize', 13, 'MarkerEdgeColor', 'r', 'LineWidth', 1.2);
    text(c(1)+10, c(2)-14, sprintf('%.0f', cc(j).MeanIntensity), 'FontSize', 7, 'Color', 'r');
end
plot([fr.xL fr.xR fr.xR fr.xL fr.xL], [fr.yB fr.yB fr.yT fr.yT fr.yB], 'c:', 'LineWidth', 1);
title('Richards 2008 Fig. 3d: red rings = marker blobs found (number = mean grey level); dotted box = frame used (0-90, 0-2)', 'FontSize', 9);
exportgraphics(f, fullfile(outDir, 'R08_fig3d_blobs_check.png'), 'Resolution', 130);  close(f);
T = cell2table(rows, 'VariableNames', {'alpha_deg', 'CN', 'grey', 'area_px'});
T = sortrows(T, {'alpha_deg', 'CN'});
writetable(T, fullfile(outDir, 'R08_fig3d_blobs_raw.csv'));
% classify by grey level and blob size (see the blob check image), snap the angle to 5 deg
isAR4   = T.grey >= 140 & T.grey <= 170 & T.area_px >= 280 & T.area_px <= 560;     % light grey triangles
isAR1   = T.grey >= 80  & T.grey <= 112 & T.area_px >= 560 & T.area_px <= 900;     % dark grey squares
isAR025 = T.grey >= 52  & T.grey <= 68  & T.area_px >= 320 & T.area_px <= 420;     % black diamonds
a5 = (0:5:90).';  R = nan(numel(a5), 3);
sets = {isAR1, isAR4, isAR025};
for q = 1:3
    Tq = T(sets{q}, :);
    for j = 1:height(Tq)
        [d, i] = min(abs(a5 - Tq.alpha_deg(j)));
        if d < 1.2; R(i, q) = Tq.CN(j); end
    end
end
T3 = array2table([a5, R], 'VariableNames', {'alpha_deg', 'CN_AR1', 'CN_AR4', 'CN_AR025'});
writetable(T3, fullfile(outDir, 'R08_fig3d_CN.csv'));
fprintf('\nR08_fig3d_CN (from %d raw blobs; NaN = marker not separated)\n', height(T));  disp(T3);
f = figure('Visible', 'off', 'Position', [50 50 1500 1100]);  imshow(C); hold on;
sty = {'rs', 'g^', 'bd'};
for q = 1:3
    ok = ~isnan(R(:,q));
    plot(px(a5(ok)), py(R(ok,q)), sty{q}, 'MarkerSize', 14, 'LineWidth', 1.4);
end
title('Richards 2008 Fig. 3d: red squares = AR 1, green triangles = AR 4, blue diamonds = AR 0.25 as digitised (frame 0-90, 0-2)', 'FontSize', 9);
exportgraphics(f, fullfile(outDir, 'R08_fig3d_CN_check.png'), 'Resolution', 130);  close(f);

%% ---- crops for the by-eye figures ---------------------------------------------------
I = loadPage(pageDir, 'r08_p07');  sc = size(I,2)/1596;
[C, fr] = cropFrame(I, round([887 1424 1004 1426]*sc), round(30*sc));
imwrite(C, fullfile(outDir, 'R08_fig4d_crop.png'));  save(fullfile(outDir, 'R08_fig4d_frame.mat'), 'fr');
fprintf('R08 fig4d frame: x %.0f-%.0f  y %.0f-%.0f (crop %dx%d)\n', fr.xL, fr.xR, fr.yT, fr.yB, size(C,2), size(C,1));
I = loadPage(pageDir, 'mv10_p02');  sc = size(I,2)/1623;
r = round([340 1045 205 510]*sc);
C = I(r(3):r(4), r(1):r(2), :);
imwrite(C, fullfile(outDir, 'MV10_fig1_crop.png'));
fprintf('MV10 fig1 crop origin (%d,%d) size %dx%d\n', r(1), r(3), size(C,2), size(C,1));


% =====================================================================================
function I = loadPage(pageDir, name)
    I = imread(fullfile(pageDir, [name '.png']));
    if size(I,3) == 4; I = I(:,:,1:3); end
    if size(I,3) == 1; I = repmat(I, [1 1 3]); end
end

function [C, fr] = cropFrame(I, r, pad, thr)
% Crop around a rough frame r = [xL xR yT yB] and locate the true frame lines: the
% outermost rows / columns that are dark over more than half of the crop.
    if nargin < 4; thr = 110; end
    x0 = r(1)-pad; x1 = r(2)+pad; y0 = r(3)-pad; y1 = r(4)+pad;
    C = I(y0:y1, x0:x1, :);  G = rgb2gray(C);
    dark = G < thr;
    rows = find(mean(dark(:, pad:end-pad), 2) > 0.5);
    cols = find(mean(dark(pad:end-pad, :), 1) > 0.5);
    grp = @(v, first) mean(v(abs(v - v((~first)*numel(v) + first)) < 12));
    fr.yT = grp(rows, true);   fr.yB = grp(rows, false);
    fr.xL = grp(cols, true);   fr.xR = grp(cols, false);
end
