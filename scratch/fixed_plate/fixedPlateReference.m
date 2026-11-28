function ref = fixedPlateReference()
% FIXEDPLATEREFERENCE  Published data for flat plates HELD FIXED in a stream, for the
% fixed-plate ("virtual wind tunnel") tests. Independent of the seed drops.
%
% ONLY values read from the source text on 2026-11-19 are entered as numbers. Results
% that exist only as figures are listed in ref.toDigitise, and sources that could not
% be opened in ref.notObtained. Nothing here is from memory.
%
% REYNOLDS NUMBER: the seeds fly at Re ~ 2-3e3 (chord). The wind-tunnel sources below
% are at Re ~ 6e4-2e5; Taira & Colonius is at Re 300-500. None matches exactly.
%
% SOURCES
%  [R10] Richards, P.J. (2010). Steady aerodynamics of rod and plate type debris.
%        17th Australasian Fluid Mechanics Conf., Auckland, paper 212.
%        https://people.eng.unimelb.edu.au/imarusic/proceedings/17/212_Paper.pdf
%        Plates of area 0.25 m^2, 7 mm plywood, side ratios 1, 2, 4, wind 7.5 m/s.
%        Angle of attack every 5 deg, TILT every 15 deg. Tilt turns the plate about
%        its own normal: tilt 90 = flow across the short side (span square to the
%        flow), tilt 0 = flow along the long side. Coefficients on the largest face
%        area and largest dimension. Axes: X normal to the face, Z along the long side.
%  [O15] Ortiz, Rival & Wood (2015). Energies 8(4), 2438-2453, doi:10.3390/en8042438.
%        Open access. Aspect ratios 0.4-9 (one is 3.58), Re 6e4-2e5, angles 0, 25, 35,
%        40, 45, 50, 55, 60, 70, 80, 90 deg. Moments about the plate centre.
%  [LM19] Linehan & Mohseni (2019). AIAA J. 57(4), 1452-1467, doi:10.2514/1.J057160.
%        Roll moment due to sideslip. Rectangular flat plates of aspect ratio 0.75, 1,
%        1.5, 3; Re about 7.2e4-7.7e4; thickness 2.8-6.6% chord; sideslip -10..10 deg.
%  [TC09] Taira & Colonius (2009). J. Fluid Mech. 623, 187-207. Simulations, Re 300 and
%        500, aspect ratios 1, 2, 4 and 2D, angles 0-60 deg.

    % ---- plate square to the flow (angle of attack 90 deg): normal force = drag ----
    ref.broadside.sideRatio = [1 2 4];
    ref.broadside.CN        = [1.17 1.18 1.25];           % [R10] Table 1; std over tilt 0.006
    ref.broadside.hoerner   = struct('sideRatio', [1 4], 'CN', [1.18 1.21]);   % as quoted in [R10]
    ref.broadside.esdu      = @(AR) 1.11 + 0.02*(AR + 1./AR);    % ESDU 70015, as given in [O15] eq. (3)
    ref.broadside.ortizFit  = @(AR) 1.07 + 0.021*(AR + 1./AR);   % [O15] eq. (6), weighted to AR near 1

    % ---- small angle of attack: slope of normal force, any tilt -------------------
    % [R10] eqs. (1)-(2): an effective aspect ratio for the flow direction in the plate
    % plane, then lifting-line slope with an efficiency of 0.6 chosen to fit their data.
    % (Eq. (2) was partly garbled in text extraction; this is the reading that matches
    %  the surrounding sentence. Check against the PDF before relying on it.)
    ref.slope.effectiveAR = @(SR, tiltDeg) SR.*sind(tiltDeg).^2 + 2*sind(tiltDeg).*cosd(tiltDeg) + cosd(tiltDeg).^2./SR;
    ref.slope.dCNdalpha   = @(AR) 2*pi ./ (1 + 2./(0.6*AR));     % per radian

    % ---- square plate, whole angle range (Holmes et al. 2006, as quoted in [R10]) --
    % CN rises linearly from 0 to 1.7 over 0-40 deg, then is constant at 1.15.
    % [R10] finds stall at about 35 deg without the high peak. [O15] quotes CN ~ 1.15
    % above 40 deg for the same fit.
    ref.square.CN = @(aDeg) (aDeg <= 40).*(1.7*aDeg/40) + (aDeg > 40)*1.15;

    % ---- force direction and centre of pressure (statements, not curves) ----------
    ref.notes = { ...
      '[O15] drag/lift = tan(angle of attack) for virtually all cases: the force is normal to the plate.'; ...
      '[O15] centre of pressure is closer to the plate centre than to the quarter chord for nearly all cases (angles 25-90 deg).'; ...
      '[R10] centre of pressure is about a quarter chord WINDWARD of the centre at small angles and moves to the centre as the angle grows.'; ...
      '[R10] for side ratios 2 and 4 the centre-of-pressure path also deviates toward the short edge, most for side ratio 4.'; ...
      '[R10] side ratio 4 at 45 deg angle of attack with the flow nearer the long side: delta-wing type vortices, CN almost 1.5.'; ...
      '[R10] at high enough angle of attack CN becomes almost independent of both tilt and angle of attack.'; ...
      '[O15] Fage & Johansen: stall at 9 deg for infinite aspect ratio. Strouhal number about 0.1 for the plates tested.'; ...
      '[LM19] sideslip gives a restoring ("dihedral") roll moment that grows with lift, linear up to CL about 0.7 for rectangular plates; classical Weissinger/Queijo theory overpredicts it at low Reynolds number.'};

    % ==== ADDED 2026-11-20, from the two papers supplied by the user ====================
    %  [R08]  Richards, Williams, Laing, McCarty & Pond (2008). J. Wind Eng. Ind. Aerodyn.
    %         96, 2188-2202. Metal plates of area 0.5 m^2, side ratios 1, 2, 4, wind 10 m/s.
    %         Tilt 0 = flow ALONG the long side (aspect ratio 1/SR); tilt 90 = across it.
    %  [MV10] Martinez-Vazquez, Baker, Sterling & Quinn (2010). Parametric study on
    %         autorotating plates. 9th UK Conf. on Wind Engineering, Bristol. 1 m square
    %         plate, 25 mm thick, held still and autorotating, 5-10 m/s. It also gives
    %         Iversen's (1979) autorotation correlation.

    % ---- where the force acts ([R08] eqs. 7-9) ------------------------------------
    % The force acts on a line from the plate centre toward the oncoming flow, at an
    % angle xi from the long (Z) axis, a distance (c/4)(1 - |angle of attack|/90deg)
    % from the centre. c is "the plate area over the maximum across-flow span".
    % NOTE: eq. (8) as PRINTED reads c = lZ*lY/(lZ|cos(tilt)| + lY|sin(tilt)|), which
    % gives c = lY for flow along the long side; the words (area / across-flow span)
    % give c = lZ there. The words are used here. [R08] Fig. 4c supports the words: for
    % side ratio 4 with flow along the long side the force sits up to about 0.35 m
    % from the centre, a quarter of the 1.41 m long side, not of the 0.35 m short side.
    ref.cop.xiDeg     = @(tiltDeg, SR) atand(tand(tiltDeg)./SR);                 % eq. (7)
    ref.cop.chord     = @(lZ, lY, tiltDeg) lZ.*lY ./ (lZ.*abs(sind(tiltDeg)) + lY.*abs(cosd(tiltDeg)));   % by the words
    ref.cop.shiftFrac = @(alphaDeg) 0.25*(1 - abs(alphaDeg)/90);                 % eq. (9), fraction of c
    ref.cop.holmes    = 'Holmes et al. (2006), as described in [R08]: 0.3c at 0 deg falling linearly to 0.08c at 38 deg, then to the centre at 82.5 deg';
    ref.slope.liftingLine = @(AR) 2*pi ./ (1 + 2./AR);                           % [R08] eq. (6), no efficiency factor

    % ---- plate turning about its span ----------------------------------------------
    % Iversen (1979), as written out in [MV10] eqs. (1a)-(1d): edge speed over flow
    % speed in steady autorotation, v/U with v = (chord)*(turn rate)/2.
    %   A = span/chord,  tau = thickness/chord,  K = I/(rho*chord^4*span)
    % Data behind it: A 1-4 (0.25-4 per another source), tau 0.0054-0.5.
    % (1d) is [MV10]'s own approximate fit of Iversen's inertia dependence.
    ref.iversen.fA = @(A) ((A./(2 + sqrt(4 + A.^2))).*(2 - (A./(A + 0.595)).^0.76)).^(2/3);
    ref.iversen.fT = @(tau) 0.33*log(1./tau) - 0.025*log(1./tau).^2;
    ref.iversen.fK = @(K) 0.8 + 0.2*(log(K) - log(0.1))/(log(10) - log(0.1));
    ref.iversen.tipSpeedRatio = @(A, tau, K) ref.iversen.fA(A).*ref.iversen.fT(tau).*ref.iversen.fK(K);
    % Iversen (1979) sec. 7, read from the paper itself: LIFT and DRAG of plates in steady
    % autorotation, averaged over the turn. Source data: Dupleich's (1941) FREE-FALLING
    % plates (span/chord 0.8-6, thickness/chord 0.0074-0.167). Independent of the seed
    % drops, but free flight, not a held plate.
    %   S = edge speed / flight speed,  Ret = U*thickness/nu,  Rec = U*chord/nu
    %   lift  CL = S * g(A)^(1/3) * f4(Ret)                       eq. (22)
    %         g(A) = A/(2 + sqrt(4 + A^2));  f4 = solid line of Fig. 16
    %         (digitised/IV79_fig16_f4.csv; flat at 2.2 for Ret 100-400)
    %   drag  CD = 0.78 Rec^0.225 Ret^-0.37   for  38 <= Ret <= 104      eq. (23a)
    %         CD = 0.77 Rec^0.12  Ret^-0.15   for 119 <= Ret <= 1930     eq. (23b)
    %         independent of span/chord, hence of S (Fig. 18: 1.09-1.29 for A = 0.8-5 at
    %         Rec 2150-4540, the seeds' own range; digitised/IV79_fig18_CD.csv)
    % A quasi-steady strip model turning steadily gives CL = 2*CR*S, so eq. (22) is a
    % direct measurement of the rotational-lift coefficient:  CR = g(A)^(1/3) * f4/2.
    % For a long plate at Ret 100-400 that is 1.1: the model's own value.
    ref.iversen.g      = @(A) A./(2 + sqrt(4 + A.^2));
    f4pts = [38 2.52; 49 2.46; 71 2.35; 100 2.20; 122 2.17; 183 2.18; 304 2.16; 395 2.11; 524 2.04; 676 1.94; 797 1.87; 956 1.78; 1302 1.66; 1873 1.51];
    ref.iversen.f4     = @(Ret) exp(interp1(log(f4pts(:,1)), log(f4pts(:,2)), log(min(max(Ret, 38), 1873))));
    ref.iversen.liftPerS = @(A, Ret) ref.iversen.g(A).^(1/3).*ref.iversen.f4(Ret);
    ref.iversen.CDa    = @(Rec, Ret) 0.78*Rec.^0.225.*Ret.^-0.37;
    ref.iversen.CDb    = @(Rec, Ret) 0.77*Rec.^0.12.*Ret.^-0.15;
    ref.iversen.CDfig18 = [1.09 1.29];                       % range read off Fig. 18
    ref.autorotation.meanDragMV10 = [1.05 1.11];             % [MV10]: autorotating square plate (0.64 from the held-plate curve)

    % ---- low Reynolds number (about 1e4), thin flat rectangular plates, held ---------
    % Okamoto & Azuma (2011) AIAA J. 49, 1135-1150, Tables 1 and 2 (numbers, no digitising).
    % The closest Reynolds number to the seeds (2e3-3e3) of all the held-plate sources.
    ref.okamoto.AR        = [8 6 4 2 1 0.5];
    ref.okamoto.CDmax     = [1.26 1.22 1.22 1.17 1.16 1.15];   % drag facing the wind (90 deg)
    ref.okamoto.CLmax     = [0.93 0.88 0.77 0.74 1.14 1.14];
    ref.okamoto.liftSlope = [5.38 4.71 3.82 2.64 1.59 0.81];   % per rad, within +/-3 deg
    ref.okamoto.note = 'Above 60 deg they find CL = CDmax cos(alpha), CD = CDmax sin(alpha) (eq. 6, Fig. 9): a force normal to the plate of nearly CONSTANT size CDmax. Fig. 9a at 60 deg: CD about 1.0, CL about 0.55, i.e. normal force about 0.93 of the broadside value (strip law CD2 sin: 0.87; with stallShape 0.45: 0.93).';
    % [MV10] eq. (4): torque on the autorotating square plate over one turn, as
    % CM = torque/(0.5*rho*U^2*L^3); its mean over a turn is +0.0571 (it drives the turn).
    ref.autorotation.CM = @(phi) -0.0571*(sqrt(2)*sin(2*phi + 3*pi/4) - 1);
    ref.notes(end+1:end+3) = { ...
      '[MV10] torque inferred from static measurements "does not provide enough momentum for the plate to undergo autorotating"; the measured rotating torque has a positive mean.'; ...
      '[R08] models the same missing effect with stall hysteresis plus "apparent camber" (eq. 10) and damping (eq. 11), with constants matched to observed autorotating plates.'; ...
      'Model coefficients: Pomerenk & Ristroph (2025, J. Fluid Mech. 1014 A24) take them largely from Li, Goodwill, Wang & Ristroph (2022, J. Fluid Mech. 937 A6), water-tunnel measurements; one plate listed there is 2.54 x 20.3 cm (aspect ratio 8). Read from a summary, not checked in full.'};

    % ---- digitised curves (digitised/*.csv; overlays *_check.png) --------------------
    ref.digitised = { ...
      'R10_fig2_CN_SR1/2/4.csv   [R10] Fig. 2: normal force vs angle of attack for tilts 0-90, automatic by colour'; ...
      'R10_fig3_slope.csv        [R10] Fig. 3: small-angle slope vs effective aspect ratio, automatic'; ...
      'R08_fig3d_CN.csv          [R08] Fig. 3d: normal force vs angle, aspect ratio 1, 4, 0.25, automatic by grey level'; ...
      'R08_fig4d_CoP.csv         [R08] Fig. 4d: distance of the force from the centre / chord, three series read by eye'; ...
      'MV10_fig1_CN.csv          [MV10] Fig. 1: normal force, still vs autorotating square plate, read by eye'; ...
      'IV79_fig16_f4.csv         Iversen (1979) Fig. 16: normalised lift of autorotating plates vs thickness Reynolds number, read by eye'; ...
      'IV79_fig18_CD.csv         Iversen (1979) Fig. 18: drag of autorotating plates vs span/chord, read by eye'};

    % ---- needs digitising (figure-only) -------------------------------------------
    ref.toDigitise = { ...
      '[R10] Fig. 2  normal force vs angle of attack, one curve per tilt, side ratios 1, 2, 4'; ...
      '[R10] Fig. 3  small-angle slope vs effective aspect ratio (data behind eq. 2)'; ...
      '[R10] Fig. 4  centre-of-pressure paths on the plate for each flow direction, side ratios 1, 2, 4'; ...
      '[O15] Fig. 2b and Fig. 4  lift, drag, normal force vs angle, aspect ratio 3.58 and others'; ...
      '[O15] Fig. 9b centre of pressure vs angle for all aspect ratios; Tables 1 and 2 (not in page text)'; ...
      '[LM19] roll-moment slope vs lift coefficient for the aspect-ratio 3 rectangular plate, and the theory equations'; ...
      '[TC09] Fig. 7 time-averaged lift and drag vs angle, aspect ratios 1, 2, 4 and 2D, Re 300'};

    % ---- not obtained (paywalled or blocked on 2026-11-19). Iversen (1979) and Okamoto &
    % Azuma (2011) were supplied by the user on 2026-11-21 and are used above. ----------
    ref.notObtained = { ...
      'Smith (1971) J. Fluid Mech. 50: autorotating wings'; ...
      'Martinez-Vazquez et al. (2010) Wind and Structures 13(2), 127-144: fixed vs autorotating plate forces (abstract only read)'; ...
      'Richards et al. (2008) J. Wind Eng. Ind. Aerodyn. 96, 2188-2202: the fitted Fourier coefficients for all forces and moments'; ...
      'Holmes, Letchford & Lin (2006) J. Wind Eng. Ind. Aerodyn. 94, 21-39: square-plate fits incl. centre of pressure'; ...
      'Shields & Mohseni (2012) AIAA J. 50, 85-99: sideslip effects on low-aspect-ratio plates'; ...
      'ESDU 70015: flat-plate forces and moments compilation'};
end
