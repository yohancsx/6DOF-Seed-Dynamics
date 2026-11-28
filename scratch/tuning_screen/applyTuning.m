function [f, sp] = applyTuning(bsp, cfg, T)
% APPLYTUNING  Build a seed and its right-hand side with a REMOVABLE tuning layer.
%
%   [f, sp] = applyTuning(bsp, cfg, T)      f(t, x) is the state derivative
%
% Nothing in physics/ or physics3d/ is edited and no default changes. Every knob is
% applied from outside, through hooks the model already has:
%   * cfg.aero            coefficient overrides read by computeAeroCoeffs
%   * strips.liftMult / strips.dragMult   the existing per-strip multipliers
%   * a blend of two right-hand sides     for the pitching-torque strength
% T = struct() (or any field left out) gives EXACTLY the untuned model: runScreen
% checks that bit for bit. Removing the tuning = deleting this folder.
%
% KNOBS (field of T : untuned value : meaning)
%   CD2       1.9  broadside (separated) drag coefficient of the strips
%   CDrot     1.9  rotational damping about the span axis (2D Tr). In the model this
%                  is the same constant as CD2; here they are separated so that
%                  changing one leaves the other alone.
%   CL1       5.2  attached-flow lift slope
%   CR        1.1  rotational-lift coefficient
%   tipRelief 0    0..1: moves strip lift and drag from the tips toward mid-span,
%                  blending a uniform loading (0) into an elliptical one (1). The
%                  span-averaged multiplier stays 1, so total force is unchanged.
%   k         0    0..1: fraction of each strip's in-section (2D) Munk pitching
%                  moment ADDED to the static centre-of-pressure torque
%                  (0 = model default 'residual', 1 = 'full').
%
% HOW CD2 AND CDrot ARE SEPARATED WITHOUT TOUCHING THE MODEL
%   The model reads one constant, aero.CD2, for both. Set it to CDrot (the damping),
%   scale the attached-drag constants CD0, CD1 by CDrot/CD2, and multiply every
%   strip's drag by CD2/CDrot. The drag law comes out with broadside value CD2 and
%   unchanged attached part; the damping uses CDrot.

%   rollK     0    0..0.25: SIDESLIP ROLL MOMENT (a NEW term, tuning layer only).
%                  When the seed slips along its span, the strips' normal load is
%                  taken to act rollK*span*sin(beta) toward the LEADING tip, with no
%                  change to the force itself:
%                      tau = -rollK * span * (v_span/|v|) * F_normal * x_hat   (body)
%                  beta is the sideslip at the CoM. This is the roll-levelling
%                  ("dihedral") effect strip theory lacks: a banked plate slips
%                  toward its low tip, the load moves to that tip and lifts it.
%                  Upper bound 0.25: for flow straight along the span the plate is a
%                  wing whose chord is the span, with its load a quarter of the way
%                  back from the leading tip, i.e. span/4 from the centre.
%                  Applied through the same 6x6 mass matrix the core solves
%                  (Kirchhoff, symmetric), built here from getMassProperties.

    D0 = struct('CD2', 1.9, 'CDrot', 1.9, 'CL1', 5.2, 'CR', 1.1, 'tipRelief', 0, 'k', 0, 'rollK', 0, 'munkRoll', 1, ...
                'finiteAR', 0, 'spanLift', 0, 'spanLiftAlphaB', 49, 'spanLiftDelta', 6.5, 'CL2', 0.95, 'stallDeg', 14, ...
                'rotLiftAtCoP', 0, 'finiteCR', 0, 'copShift', 0, 'munkRollX', 1, 'stallShape', 0, ...
                'turnDrag', 0, 'turnS0', 0.1, 'CD2long', 1.9, 'turnAlphaDot', 1, 'turnPow', 2, 'amInPlane', 1);
    % amInPlane 1    0..1: strength of the IN-PLANE added-mass force on each strip (the force that
    %                turns the strip's attached fluid momentum as the seed rotates). 1 = the model.
    %                See tuningExtraLoads.m (experiment 22).
    % turnPow 2      sharpness of the switch-on, h = 1 - exp(-(S/turnS0)^turnPow). 2 with
    %                turnS0 = 0.1 is experiment 19 (half on at S = 0.08, where rotors wobble);
    %                4 with turnS0 = 0.16 stays off below S = 0.1 and is on by S = 0.2.
    % turnAlphaDot 1 1 = the strip's turning rate is the rate of change of its ANGLE OF ATTACK;
    %                0 = its spin about its own span axis (experiment 19; wrong for rotors).
    % turnDrag 0     1 = a strip that is TURNING about its span gets the long-plate broadside
    %                drag CD2long back (no short-plate relief), from Iversen (1979): see
    %                tuningExtraLoads.m. turnS0 sets how fast it switches on with turning rate.
    % stallShape 0   k in CN = CD2*(k + (1-k) sin(alpha)) for the stalled force (see
    %                tuningExtraLoads.m); 0.45 from Richards 2010, side ratio 4.
    % munkRollX 1    0..1: strength of the across-span added-mass moment, scaled strip by
    %                strip (see tuningExtraLoads.m). Use this, NOT munkRoll: munkRoll leaves
    %                a spurious torque on a turning body.
    % copShift 0     1 = the whole normal load acts toward the leading tip in sideslip,
    %                by Richards et al. (2008) eqs. 7-9 (see tuningExtraLoads.m). Use with
    %                munkRollX = 0.
    % rotLiftAtCoP 0  1 = rotational lift acts at the centre of pressure, not mid-chord
    %                (a NEW moment, no new constant): see tuningExtraLoads.m.
    % finiteCR 0     1 = with finiteAR, scale the rotational-lift coefficient CR by the
    %                same short-plate factor as the lift slope (CR = 1.1 * CL1/5.2).
    %                2 = scale CR by Iversen's published aspect-ratio factor for the TURNING RATE.
    %                3 = scale CR by Iversen's aspect-ratio factor for the LIFT of a turning
    %                    plate (the direct measurement of this coefficient).
    % CL2 0.95    separated-flow lift amplitude (CL = CL2 sin 2a). With CD = CD2 sin^2 a the
    %             force on a stalled strip is exactly normal to it only when CL2 = CD2/2
    %             (0.95 = 1.9/2 in the model). Lowering CD2 alone leaves a forward force
    %             along the chord in stalled flow, which spins a flat plate up by itself.
    % stallDeg 14 angle at which the attached and separated laws are blended.
    % munkRoll 1  0..1: strength of the ACROSS-SPAN part of the added-mass (Munk)
    %             moment, which the model keeps at full ideal-fluid strength (see below).
    % finiteAR 0  1 = SHORT-PLATE STATIC COEFFICIENTS from the seed's own aspect ratio
    %             AR = span / mean chord, both from published static plate data:
    %               CD2 = 1.11 + 0.02 (AR + 1/AR)       ESDU 70015 (in Ortiz et al. 2015);
    %                                                    Richards 2010 measures 1.17-1.25
    %               CL1 = 2 pi / (1 + 2/(0.6 AR))        Richards 2010 eq. (2)
    %             (an explicit CD2 or CL1 in T wins). CDrot is left alone.
    % spanLift 0  1 = lift from flow along the span, a NEW term: see tuningExtraLoads.m.
    D  = D0;
    fn = fieldnames(T);
    for i = 1:numel(fn)
        if ~isfield(D, fn{i}); error('applyTuning:badKnob', 'Unknown knob "%s".', fn{i}); end
        D.(fn{i}) = T.(fn{i});
    end
    if D.finiteAR
        s0 = buildSeedParams(bsp, cfg).strips;
        AR = sum(s0.dz)^2 / sum(s0.chord.*s0.dz);
        if ~isfield(T, 'CD2'); D.CD2 = 1.11 + 0.02*(AR + 1/AR); end
        if ~isfield(T, 'CL1'); D.CL1 = 2*pi/(1 + 2/(0.6*AR)); end
        if ~isfield(T, 'CL2'); D.CL2 = D.CD2/2; end      % keep the stalled force normal to the plate
        if ~isfield(T, 'CR')
            if D.finiteCR == 1
                D.CR = 1.1*D.CL1/5.2;                 % same short-plate factor as the lift slope
            elseif D.finiteCR == 2
                % Iversen's (1979) aspect-ratio factor for autorotating plates, as written
                % out by Martinez-Vazquez et al. (2010) eq. (1b); it tends to 1 for a long plate
                D.CR = 1.1*((AR/(2 + sqrt(4 + AR^2)))*(2 - (AR/(AR + 0.595))^0.76))^(2/3);
            elseif D.finiteCR == 3
                % Iversen's (1979) LIFT correlation for autorotating plates, eq. (22):
                % CL = S * g(A)^(1/3) * f4, and a strip model gives CL = 2*CR*S, so
                % CR = g(A)^(1/3) * f4/2 with f4/2 = 1.1 (thickness Reynolds number 100-400),
                % which is the model's own long-plate value. g(A) = A/(2 + sqrt(4 + A^2)).
                D.CR = 1.1*(AR/(2 + sqrt(4 + AR^2)))^(1/3);
            end
        end
    end
    untuned = isequal(D, D0);

    if ~untuned
        a = D.CD2;  b = D.CDrot;
        aero = struct('CD2', b, 'CD0', 0.1*b/a, 'CD1', 5*b/a, 'CL1', D.CL1, 'CR', D.CR, 'CL2', D.CL2, 'as', deg2rad(D.stallDeg));
        if isfield(cfg, 'aero') && ~isempty(cfg.aero)
            error('applyTuning:aeroClash', 'cfg.aero is already set; put overrides in T instead.');
        end
        cfg.aero = aero;
    end
    sp = buildSeedParams(bsp, cfg);

    if ~untuned
        % drag: broadside rescale, then the spanwise redistribution on lift and drag
        s    = sp.strips;
        half = sum(s.dz)/2;
        eta  = (s.zgc_body - (max(s.zgc_body) + min(s.zgc_body))/2) / half;
        eta  = max(-0.999, min(0.999, eta));
        ell  = sqrt(1 - eta.^2);
        ell  = ell * (sum(s.chord.*s.dz) / sum(s.chord.*s.dz.*ell));   % area-weighted mean = 1
        w    = (1 - D.tipRelief) + D.tipRelief*ell;
        sp.strips.liftMult = s.liftMult .* w;
        sp.strips.dragMult = s.dragMult .* w * (D.CD2/D.CDrot);
    end

    rhs = seedRHS(sp);
    if D.munkRoll ~= 1
        % ACROSS-SPAN ADDED-MASS MOMENT, scaled. The model's default keeps the Munk
        % moment minus each strip's in-section part ('residual'): what is left acts
        % across the span (roll), at full ideal-fluid strength. munkRoll scales that
        % remainder; k still adds back the in-section part. Three evaluations, exact
        % because the derivative is affine in the applied moment:
        %   xdot = off + munkRoll*(residual - off) + k*(full - residual)
        spO = sp;  spO.enableAddedMassMoment = false;
        spR = sp;  spR.addedMassMomentMode = 'residual';
        spF = sp;  spF.addedMassMomentMode = 'full';
        a = D.munkRoll;  k = D.k;
        if k == 0
            f = @(t, x) (1-a)*rhs(t, x, spO) + a*rhs(t, x, spR);
        else
            f = @(t, x) (1-a)*rhs(t, x, spO) + (a-k)*rhs(t, x, spR) + k*rhs(t, x, spF);
        end
    elseif D.k == 0
        f = @(t, x) rhs(t, x, sp);
    else
        % the derivative is affine in the in-section Munk moment (it enters only the
        % torque right-hand side), so the blend of the two modes is exact
        spR = sp;  spR.addedMassMomentMode = 'residual';
        spF = sp;  spF.addedMassMomentMode = 'full';
        k = D.k;
        f = @(t, x) (1-k)*rhs(t, x, spR) + k*rhs(t, x, spF);
    end

    if ~untuned
        sp.tuning = D;                                % lets fixedPlateLoads apply the same layer
    end
    if D.rollK ~= 0 || D.spanLift ~= 0 || D.rotLiftAtCoP ~= 0 || D.copShift ~= 0 || D.munkRollX ~= 1 || D.stallShape ~= 0 || D.turnDrag ~= 0 || D.amInPlane ~= 1
        f0 = f;
        f  = @(t, x) f0(t, x) + extraTerm(t, x, sp, D);
    end
end

function dx = extraTerm(t, x, sp, D)
% The state-derivative change caused by the layer's NEW force and moment terms
% (tuningExtraLoads), applied through the same 6x6 mass matrix the core solves.
    [dx0, a] = seed6DOFODE3D(t, x, sp);               % the model's own loads at this state
    q = x(4:7)/norm(x(4:7));  R = quatToRotm(q);
    V = R.' * x(8:10);                                % CoM velocity, body
    mp  = getMassProperties(t, sp);
    M6  = [mp.M*eye(3) + mp.A_trans, mp.A_coup;  mp.A_coup.', mp.I_G + mp.A_rot];
    if D.turnDrag ~= 0 && D.turnAlphaDot
        % the turning-drag term needs to know how the motion is changing: take the
        % accelerations of the model with every other term of the layer, without it
        D1 = D;  D1.turnDrag = 0;
        [F1, M1] = tuningExtraLoads(sp, V, x(11:13), a, D1);
        d1  = M6 \ [F1; M1];
        acc = struct('dVb', R.'*dx0(8:10) + d1(1:3) - cross(x(11:13), V), 'dOm', dx0(11:13) + d1(4:6));
        [Fx, Mx] = tuningExtraLoads(sp, V, x(11:13), a, D, acc);
    else
        [Fx, Mx] = tuningExtraLoads(sp, V, x(11:13), a, D);
    end
    d   = M6 \ [Fx; Mx];
    dx  = zeros(13, 1);
    dx(8:10)  = R * d(1:3);
    dx(11:13) = d(4:6);
end
