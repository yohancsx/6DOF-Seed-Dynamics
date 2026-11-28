% DIGITISEBYEYE  Two figures whose series could not be separated automatically
% (greyscale markers, or three black line styles). The points were READ BY EYE from
% the enlarged crops written by digitiseFigures.m, as pixel positions; this script
% turns them into values with the same frame calibration, writes the CSVs, and draws
% them back on the crops for checking. Expect about +/-0.005 on the centre-of-pressure
% values and +/-0.03 on the normal-force values.
%
%   R08 Fig. 4d  Richards et al. (2008): how far the force acts from the plate centre,
%                as a fraction of the chord in the flow direction, vs angle of attack.
%                Three series read: the paper's own "Average" of all cases, "AR4 0"
%                (side ratio 4, flow ALONG the long side) and "AR4 90" (flow across it).
%   MV10 Fig. 1  Martinez-Vazquez et al. (2010): normal force on a 1 m square plate,
%                held still and while autorotating, vs pitch angle.

outDir = fullfile(fileparts(mfilename('fullpath')), 'digitised');

%% ---- R08 Fig. 4d -------------------------------------------------------------------
% frame in crop pixels (digitiseFigures prints it): x 0..90 deg -> 92..1709, y 0..0.35 -> 1366..94
xL = 92; xR = 1709; yB = 1366; yT = 94;
val = @(ypx) 0.35*(yB - ypx)/(yB - yT);
px  = @(a) xL + (xR - xL)*a/90;
avg   = [10 572; 20 658; 30 795; 40 890; 50 1002; 60 1075; 70 1152; 80 1225; 90 1313];     % [alpha, y pixel]
ar4t0 = [10 481; 20 677; 30 676; 40 718; 45 783; 50 860; 55 992; 60 1152; 70 1193; 80 1256];
ar4t90 = [10 787; 20 943; 30 965; 40 997; 50 1033; 60 1058; 70 1160; 80 1167; 90 1216];
S = {'Average', avg; 'AR4_tilt0_flowAlongLongSide', ar4t0; 'AR4_tilt90_flowAcrossLongSide', ar4t90};
C = imread(fullfile(outDir, 'R08_fig4d_crop.png'));
f = figure('Visible', 'off', 'Position', [50 50 1500 1250]);  imshow(C); hold on;
col = {'r', [0 0.6 0], 'b'};  rows = {};
for k = 1:3
    d = S{k,2};
    plot(px(d(:,1)), d(:,2), 'o', 'MarkerSize', 15, 'LineWidth', 1.6, 'Color', col{k});
    for j = 1:size(d,1); rows(end+1,:) = {S{k,1}, d(j,1), round(val(d(j,2)), 3)}; end %#ok<SAGROW>
end
plot([xL xR xR xL xL], [yB yB yT yT yB], 'c:', 'LineWidth', 1);
title('Richards 2008 Fig. 4d, read by eye: red = "Average", green = "AR4 0" (open circles), blue = "AR4 90" (black squares)', 'FontSize', 9);
exportgraphics(f, fullfile(outDir, 'R08_fig4d_CoP_check.png'), 'Resolution', 130);  close(f);
T = cell2table(rows, 'VariableNames', {'series', 'alpha_deg', 'CoP_shift_over_chord'});
writetable(T, fullfile(outDir, 'R08_fig4d_CoP.csv'));
disp(unstack(T, 'CoP_shift_over_chord', 'series'));

%% ---- MV10 Fig. 1 --------------------------------------------------------------------
% frame in crop pixels: x 0..90 deg -> 87..2050, y 0..3 -> 862..40
xL = 87; xR = 2050; yB = 862; yT = 40;
val = @(ypx) 3*(yB - ypx)/(yB - yT);
px  = @(a) xL + (xR - xL)*a/90;
solid     = [0 862; 15 718; 30 555; 36 514; 45 577; 60 575; 75 582; 90 596];   % legend: U = 5 m/s (static)
shortDash = [0 862; 15 672; 30 618; 45 545; 60 385; 75 195; 90 118];           % upper rising curve
dashDot   = [0 862; 15 708; 30 638; 45 573; 60 410; 75 215; 90 148];           % lower rising curve
S = {'solid_static5', solid; 'shortDash_upperRising', shortDash; 'dashDot_lowerRising', dashDot};
C = imread(fullfile(outDir, 'MV10_fig1_crop.png'));
f = figure('Visible', 'off', 'Position', [50 50 1600 800]);  imshow(C); hold on;
rows = {};
for k = 1:3
    d = S{k,2};
    plot(px(d(:,1)), d(:,2), 'o', 'MarkerSize', 15, 'LineWidth', 1.6, 'Color', col{k});
    for j = 1:size(d,1); rows(end+1,:) = {S{k,1}, d(j,1), round(val(d(j,2)), 2)}; end %#ok<SAGROW>
end
title('Martinez-Vazquez 2010 Fig. 1, read by eye: red = solid line, green = short-dash (upper rising), blue = dash-dot (lower rising)', 'FontSize', 9);
exportgraphics(f, fullfile(outDir, 'MV10_fig1_CN_check.png'), 'Resolution', 130);  close(f);
T = cell2table(rows, 'VariableNames', {'series', 'pitch_deg', 'CN'});
writetable(T, fullfile(outDir, 'MV10_fig1_CN.csv'));
disp(unstack(T, 'CN', 'series'));
