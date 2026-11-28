function [o, parts] = realSeedRecord(X, s)
% REALSEEDRECORD  One seed's record from collatedMassAndShapeData.mat's X tables, in
%   the form realSeedToBsp reads: o (name, seedNum, confidence, measuredMass,
%   calibration, plates.plates(i) with e1/e2/n/corners/length/area/twistDeg/
%   dihedralDeg/thickness) and parts (the seed's X.plates rows: 12 plates + nut).
%
% INPUTS  X : the .mat's X struct (needs X.mass, X.plates);  s : seed number.
% OUTPUTS o, parts : see above. Used by loadRealSeeds and testRealSeedLoader.
    m = X.mass(X.mass.seedNum == s, :);
    parts = X.plates(X.plates.seedNum == s, :);
    parts.body = string(parts.body);
    pr = sortrows(parts(parts.body == "plate", :), 'plate');
    pl = struct('e1', {}, 'e2', {}, 'n', {}, 'corners', {}, 'length', {}, 'area', {}, ...
                'twistDeg', {}, 'dihedralDeg', {}, 'thickness', {});
    for i = 1:height(pr)
        r = pr(i,:);
        pl(i) = struct('e1', [r.e1_x r.e1_y r.e1_z], 'e2', [r.e2_x r.e2_y r.e2_z], 'n', [r.n_x r.n_y r.n_z], ...
            'corners', [r.corner1_x r.corner1_y r.corner1_z; r.corner2_x r.corner2_y r.corner2_z; ...
                        r.corner3_x r.corner3_y r.corner3_z; r.corner4_x r.corner4_y r.corner4_z], ...
            'length', r.length_mm, 'area', r.area_mm2, 'twistDeg', r.twist_deg, ...
            'dihedralDeg', r.dihedral_deg, 'thickness', r.thickness_mm);
    end
    o = struct('name', sprintf('seed%d', s), 'seedNum', s, 'confidence', string(m.confidence), ...
               'measuredMass', m.measuredMass_g, 'calibration', m.calibration);
    o.plates.plates = pl;
end
