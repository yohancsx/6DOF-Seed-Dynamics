% REALSEEDMEDIANS  Median size, mass and inertia of the 29 measured seeds, used to
% give the synthetic twisted rectangle in runTwistTransition.m a realistic inertia.
% Body axes: x = chord, y = normal, z = span. Inertia is about the CoM.
here = fileparts(mfilename('fullpath'));
while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
addpath(here);  P = seedPaths(here);

seeds = loadRealSeeds();
n = numel(seeds);
M = zeros(n,1); I = zeros(n,3); span = zeros(n,1); area = zeros(n,1); offD = zeros(n,1); com = zeros(n,3);
for k = 1:n
    sg = seeds(k).bsp.stripGeom;
    M(k)      = sg.massParams.M_total;
    IG        = sg.massParams.I_G_t(:,:,1);
    I(k,:)    = diag(IG).';
    offD(k)   = max(abs(IG(~eye(3)))) / max(diag(IG));
    span(k)   = sum(sg.strips.dz);
    area(k)   = sum(sg.strips.chord .* sg.strips.dz);
    com(k,:)  = sg.massParams.com_t(:,1).';
end
chord = area ./ span;
fprintf('n = %d seeds\n', n);
fprintf('mass (mg)            median %.1f  [%.1f %.1f]\n', 1e6*median(M), 1e6*min(M), 1e6*max(M));
fprintf('span (mm)            median %.1f  [%.1f %.1f]\n', 1e3*median(span), 1e3*min(span), 1e3*max(span));
fprintf('mean chord (mm)      median %.1f  [%.1f %.1f]\n', 1e3*median(chord), 1e3*min(chord), 1e3*max(chord));
fprintf('I chord axis x (kg m^2) median %.3g  [%.3g %.3g]\n', median(I(:,1)), min(I(:,1)), max(I(:,1)));
fprintf('I normal axis y         median %.3g  [%.3g %.3g]\n', median(I(:,2)), min(I(:,2)), max(I(:,2)));
fprintf('I span axis z           median %.3g  [%.3g %.3g]\n', median(I(:,3)), min(I(:,3)), max(I(:,3)));
fprintf('largest product of inertia / largest moment: median %.3f\n', median(offD));
fprintf('CoM in body (mm): median |x| %.2f |y| %.2f |z| %.2f\n', 1e3*median(abs(com)));
fprintf('radius of gyration about span / chord: median %.3f\n', median(sqrt(I(:,3)./M)./chord));
fprintf('radius of gyration about chord axis / span: median %.3f\n', median(sqrt(I(:,1)./M)./span));
