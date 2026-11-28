function seeds = loadRealSeeds(file, opts)
% LOADREALSEEDS  The 29 measured seeds (collatedMassAndShapeData.mat), ready for
%   buildSeedParams.
%
%   seeds = loadRealSeeds()                       all seeds, P.seedMassShape, defaults
%   seeds = loadRealSeeds(file, struct('seeds', [5 24], 'calibration', 'nutOnly'))
%
% Each seed becomes base seed params carrying an EXPLICIT strip geometry and mass
% model (bsp.stripGeom; see realSeedToBsp), which setupSeedShape3D takes as given:
%   sp = buildSeedParams(seeds(k).bsp, cfg);
% The strips are the CT-fitted plates; the mass, CoM and inertia are the fitted
% whole-seed values (nut + wing). Nothing is tuned to flight data.
%
% THE DATA (X in the .mat; mm / g / g mm^2)
%   X.plates   12 plates + 1 nut row per seed, in frame B: x = span, y = chord,
%              z = normal, ORIGIN AT THE CoM (the parts' mass-weighted centroid is 0
%              to 1e-16 mm). Seeds are registered (some turned 180 deg; det = +1, so
%              none is mirrored). Each part carries mass_g (calibrated to the
%              measured mass), predMass_g (assumed densities), its centroid and its
%              inertia about that centroid; summed they give X.mass's tensor.
%   X.mass     measuredMass_g, calibration, confidence, the headline tensor.
%   X.bendTwist.handedness, X.frames.registrationFlipped -> meta.
% realSeedToBsp takes a per-seed struct `o` and the seed's part rows;
% realSeedRecord builds them from the tables.
%
% Recommended cfg for these seeds: cfg.enableAddedMass3D = true. Their plates
% carry real dihedral (tips to ~26 deg), and the default flat-plate added-mass form
% assumes every strip normal is body y.
%
% INPUTS
%   file : (optional) the .mat; default P.seedMassShape from seedPaths.
%   opts : (optional) struct:
%            .seeds       seed numbers to load (default: all, ascending)
%            .calibration 'both' (default) | 'nutOnly'  -- see realSeedToBsp
%            .subStrips   strips per plate (default 1); cuts along the plate span
% OUTPUT
%   seeds : struct array, one per seed: .name, .seedNum, .bsp, .meta.

    if nargin < 1 || isempty(file)
        here = fileparts(mfilename('fullpath'));
        while ~isfile(fullfile(here,'seedPaths.m')) && ~strcmp(here,fileparts(here)); here = fileparts(here); end
        P = seedPaths(here);  file = P.seedMassShape;
    end
    if nargin < 2 || isempty(opts); opts = struct(); end
    if ~isfield(opts, 'calibration'); opts.calibration = 'both'; end
    if ~isfield(opts, 'subStrips');   opts.subStrips   = 1;      end
    opts.calibration = char(opts.calibration);
    if ~any(strcmp(opts.calibration, {'both', 'nutOnly'}))
        error('loadRealSeeds:badCalibration', 'opts.calibration must be ''both'' or ''nutOnly''.');
    end
    if ~(isscalar(opts.subStrips) && opts.subStrips >= 1 && opts.subStrips == round(opts.subStrips))
        error('loadRealSeeds:badSubStrips', 'opts.subStrips must be a positive integer.');
    end
    if ~isfile(file)
        error('loadRealSeeds:noFile', 'Seed mass/shape file not found: %s', file);
    end

    S = load(file, 'X');   X = S.X;
    nums = sort(X.mass.seedNum(:)).';
    if isfield(opts, 'seeds') && ~isempty(opts.seeds)
        missing = setdiff(opts.seeds, nums);
        if ~isempty(missing)
            error('loadRealSeeds:unknownSeed', 'Seed(s) %s not in %s.', mat2str(missing), file);
        end
        nums = opts.seeds(:).';
    end

    seeds = struct('name', {}, 'seedNum', {}, 'bsp', {}, 'meta', {});
    for s = nums
        [o, parts] = realSeedRecord(X, s);
        [bsp, meta] = realSeedToBsp(o, parts, opts);
        meta.handedness = string(X.bendTwist.handedness(X.bendTwist.seedNum == s));
        meta.registrationFlipped = logical(X.frames.registrationFlipped(X.frames.seedNum == s));
        seeds(end+1) = struct('name', o.name, 'seedNum', s, 'bsp', bsp, 'meta', meta); %#ok<AGROW>
    end
end
