% REPORTSCREEN  Reprint the table from a saved screen (screen_<tag>.mat) without rerunning.
if exist('tag','var') ~= 1; tag = 'oat'; end
L = load(fullfile(fileparts(mfilename('fullpath')), sprintf('screen_%s.mat', tag)));
out = L.out; C = L.C; G = L.G; cfg = L.cfg; seedNums = L.seedNums; nC = size(C,1); nS = numel(G); dropH = 10; outDir = fileparts(mfilename('fullpath'));
% ---- table: medians over seeds; measured medians on the first row -----------
md = @(v) median(v(~isnan(v)));
X = [G.x];
fprintf('\n%d seeds %s, drop %g m.  FLAT release vs yaw drop | PITCH release vs pitch drop\n', nS, mat2str(seedNums), dropH);
fprintf('%-18s | %5s %5s %5s %5s %5s | %5s %5s %5s %5s %6s | %5s\n', 'config', 'CDpl', 'lam', 'sense', 'tumb', 'nRot', ...
        'nTumb', 'S', 'CL', 'CD', 'spiral', 'score');
fprintf('%-18s | %5.2f %5.2f %5s %5.2f %5s | %5s %5.2f %5.2f %5.2f %6.0f | %5s\n', 'MEASURED', md([X.CDpl]), md([X.lam]), '', ...
        md([X.tumbFlat]), '', '', md([X.S]), md([X.CL]), md([X.CD]), md([X.spiral]), '');
summary = struct([]);
for c = 1:nC
    a = out([out.cfg] == c & [out.rel] == 1);  b = out([out.cfg] == c & [out.rel] == 2);
    gs = G([a.seed]);  xa = [gs.x];
    sense = mean([a.yawSgn] == [xa.yawSgn] | isnan([a.yawSgn]));
    rot  = ~isnan([a.CDpl]);                    % flat releases still (partly) a rotor at the end
    tumb = [b.tumbFrac] > 0.5;                  % pitch releases that tumble
    q.name = C{c,1};
    q.CDpl = md([a.CDpl]);  q.lam = md([a.lam]);  q.sense = sense;  q.tumbFlat = md([a.tumbFrac]);  q.nRot = nnz(rot);
    q.nTumb = nnz(tumb);    q.S = md([b(tumb).S]);  q.CL = md([b(tumb).CL]);  q.CD = md([b(tumb).CD]);  q.spiral = md(abs([b(tumb).spiral]));
    % score: mean |log(sim/measured)| over the five ratio targets; a missing state
    % (no rotor / no tumbling) counts as a factor-of-3 miss
    tgt = [md([X.CDpl]), md([X.lam]), md([X.S]), md([X.CL]), md([X.CD])];
    sim = [q.CDpl, q.lam, q.S, q.CL, q.CD];
    lr = abs(log(sim./tgt));  lr(isnan(lr) | isinf(lr)) = log(3);
    q.score = mean(lr);
    summary = [summary, q]; %#ok<AGROW>
    fprintf('%-18s | %5.2f %5.2f %5.2f %5.2f %3d/%d | %3d/%d %5.2f %5.2f %5.2f %6.0f | %5.2f\n', q.name, q.CDpl, q.lam, q.sense, ...
            q.tumbFlat, q.nRot, nS, q.nTumb, nS, q.S, q.CL, q.CD, q.spiral, q.score);
end
save(fullfile(outDir, sprintf('screen_%s.mat', tag)), 'summary', '-append');
fprintf(['\nCDpl = W/(planform area)/(0.5 rho Vd^2); lam = tip speed / descent; sense = share with the measured spin direction;\n' ...
         'tumb = share of the flat drop spent tumbling; nRot = flat releases with a rotor phase in the end window;\n' ...
         'nTumb = pitch releases that tumble for over half the drop; S = w c/2U; score = mean |log ratio| (0 is perfect).\n']);


