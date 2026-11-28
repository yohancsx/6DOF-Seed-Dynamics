function [Fx, Mx] = tuningExtraLoads(sp, V, omega, a, D, acc)
% TUNINGEXTRALOADS  The NEW force and moment terms of the removable tuning layer.
% Used by applyTuning (in flight) and by fixedPlateLoads (plate held in a stream), so
% both see exactly the same terms.
%
%   sp : seed parameters      V : CoM velocity through still air, body axes (m/s)
%   omega : angular velocity, body axes (rad/s)
%   a  : the model's own intermediates at this state (second output of seed6DOFODE3D)
%   D  : the tuning struct (applyTuning fills in every knob)
%   acc : (optional) how the motion is changing, for the turnDrag term only:
%         .dVb  time derivative of V as seen from the body (m/s^2), .dOm  of omega (rad/s^2).
%         Left out = a body held at constant velocity and turning steadily
%         (dVb = -omega x V, dOm = 0), which is the fixed-plate case.
%   Fx, Mx : extra force and moment about the CoM, body axes
%
% rollK     sideslip roll moment (see applyTuning). Experiment 11 showed the model's
%           added-mass moment already supplies this effect; kept only for the record.
%
% spanLift  LIFT FROM FLOW ALONG THE SPAN (0 = off, 1 = on).
%   The strips feel only the wind that crosses them (chordwise u, normal v). With wind
%   along the span (w) they see a plate broadside to the small normal part, and return
%   CD2*sin^2 of the incidence. A real plate in that attitude is a very short wing whose
%   "span" is the chord c and whose "chord" is the span b, and it makes much more force.
%   Form, from theory (Polhamus's leading-edge-suction analogy, as in the README's
%   roadmap item 3b):
%        CN = Kp sin(a) cos(a) + Kv sin^2(a)
%        Kp = (pi/2)(c/b)      slender-wing (Jones) potential lift
%        Kv = pi               vortex lift
%   a = incidence of the (span, normal) flow. The strips already supply CD2 sin^2(a),
%   so the term ADDS   Kp sin cos + (Kv - CD2) sin^2 * g(a).
%   g fades the vortex lift out at high incidence, where the vortices burst and only
%   the bluff value is left:  g = 1/(1 + exp((a - aB)/d)).
%   aB = 49 deg and d = 6.5 deg are the only fitted numbers. They were set on ONE
%   static curve (Richards 2010, side ratio 4, flow along the span); side ratio 2 and
%   every intermediate flow direction are then predictions.
%   With wind partly across the chord the term is weighted by the spanwise share of
%   the in-plane wind, w^2/(u^2 + w^2).
%   The force acts along the plate normal, at the CoM: the roll moment stays the
%   model's own added-mass moment, which experiment 11 found about right.

    Fx = [0; 0; 0];  Mx = [0; 0; 0];
    if nargin < 5; error('tuningExtraLoads:args', 'Call as tuningExtraLoads(sp, V, omega, a, D).'); end
    if nargin < 6 || isempty(acc); acc = struct('dVb', -cross(omega, V), 'dOm', [0; 0; 0]); end
    s = sp.strips;  b = sum(s.dz);  A = sum(s.chord.*s.dz);  c = A/b;

    if D.rollK ~= 0
        Fs = a.F_aero_body - a.F_edge;
        Mx(1) = Mx(1) - D.rollK*b*(V(3)/max(norm(V), 1e-9))*Fs(2);
    end

    if D.spanLift ~= 0
        u = V(1);  v = V(2);  w = V(3);
        qs = 0.5*sp.rhoFluid*(v^2 + w^2);
        if qs > 0
            as  = atan2(abs(v), abs(w));
            g   = 1/(1 + exp((as - deg2rad(D.spanLiftAlphaB))/deg2rad(D.spanLiftDelta)));
            Kp  = (pi/2)*(c/b);  Kv = pi;
            lam = w^2/(u^2 + w^2 + 1e-12);
            CNadd = Kp*sin(as)*cos(as) + (Kv - D.CD2)*sin(as)^2*g;
            Fx(2) = Fx(2) - sign(v)*D.spanLift*lam*qs*A*CNadd;     % pushes the plate downwind
        end
    end

    if D.stallShape ~= 0
        % SHAPE OF THE STALLED NORMAL FORCE.
        % Once stalled, the model's strips give a normal force coefficient CD2*sin(alpha)
        % (with the force kept normal to the plate). Measured short plates do not fall
        % away like that at middle angles: the force holds a plateau near 0.8 from about
        % 20 deg and rises slowly to the broadside value (Richards 2010 Fig. 2,
        % Ortiz et al. 2015 Fig. 4). The simplest law with that shape is
        %     CN = CD2 * ( k + (1 - k) sin(alpha) ),      stalled part only,
        % i.e. the term ADDS, per strip,  dCN = w * k * CD2 * (1 - |sin(alpha)|),
        % where w is the model's own stalled fraction (1 - its attached-flow blend).
        % It is zero broadside and where the flow is attached. k = stallShape is the one
        % fitted number (0.45, set on the side-ratio-4 plate with flow across the chord;
        % side ratio 2 and the other flow directions are then predictions).
        % The added force is normal to the strip and acts at the strip's own centre of
        % pressure, so the force stays normal and the pitching moment grows with it.
        nS = numel(s.chord);  mpc = sp.massParams.com_t(:, 1);
        if isfield(sp, 'aero') && isfield(sp.aero, 'as'); aS = sp.aero.as; else; aS = deg2rad(14); end
        if isfield(sp, 'aero') && isfield(sp.aero, 'd');  dS = sp.aero.d;  else; dS = deg2rad(6);  end
        for i = 1:nS
            cD = s.chordDir(:, i);  nD = s.normalDir(:, i);
            p  = [s.xgc_body(i); s.ygc_body(i); s.zgc_body(i)];
            vi = V + cross(omega, p - mpc);
            vc = cD.'*vi;  vn = nD.'*vi;  q2 = vc^2 + vn^2;
            if q2 < 1e-12; continue; end
            al = abs(atan2(vn, vc));
            if al > pi/2; al = pi - al; end                    % same law for flow from either edge
            wSt = 1 - (1 - tanh((al - aS)/dS))/2;              % stalled fraction
            dN  = 0.5*sp.rhoFluid*s.chord(i)*s.dz(i)*q2*wSt*D.stallShape*D.CD2*(1 - abs(vn)/sqrt(q2));
            dF  = -sign(vn)*dN*nD;                             % opposes the strip's normal velocity
            lcp = a.xcp(i) - s.xgc_body(i);
            Fx  = Fx + dF;
            Mx  = Mx + cross(p - mpc + lcp*cD, dF);
        end
    end

    if D.turnDrag ~= 0
        % DRAG OF A TURNING PLATE.
        % Held still, a short plate has less broadside drag than a long one (about 1.2
        % against 1.9-2.0), because air gets round the tips into the wake: that is the
        % finiteAR correction. Iversen (1979, sec. 7 and Fig. 18) shows that plates
        % AUTOROTATING about their span do not get that relief: their mean drag is
        % 1.1-1.3 for every span/chord from 0.8 to 5, and Martinez-Vazquez et al. (2010)
        % measure 1.05-1.11 on a turning square plate against 0.64 from its held-plate
        % curve. A strip model turning steadily gives mean drag = CD2/2, so those numbers
        % mean the turning plate keeps the LONG-plate coefficient (1.9/2 = 0.95).
        % The term gives each stalled strip the long-plate value back as it turns:
        %     dCN = h(S) * (CD2long - CD2) * |sin(alpha)|,     h = 1 - exp(-(S/S0)^2)
        % S = |spin about the strip's span axis| * chord / (2 * strip speed) is the strip's
        % own turning rate. CD2long = 1.9 is the model's original constant, not a new one.
        % S0 = turnS0 = 0.1 is the one chosen number: the data say only that the relief is
        % there at S = 0 and gone for S >= 0.2 (the slowest of Dupleich's plates); how it
        % fades in between is not measured.
        % The added force is normal to the strip and acts at its centre of pressure.
        % WHAT COUNTS AS TURNING (turnAlphaDot = 1, experiment 20). The effect belongs to a
        % plate whose ANGLE OF ATTACK keeps changing. For a tumbling plate that rate is the
        % spin about the span. For a rotor it is not: a tilted blade spinning about the
        % vertical has a steady spin component along its span, yet each strip meets the
        % air at a constant angle. So the term uses the true rate of change of the
        % strip's angle of attack alpha = atan2(vn, vc):
        %     alpha_dot = (vc * dvn - vn * dvc) / (vc^2 + vn^2)
        %     dv = d(v_strip)/dt seen from the body = acc.dVb + acc.dOm x r
        % It equals the spin about the span for a plate tumbling at steady speed, and is
        % zero for any steady rotor or helix (velocities constant in the body). In flight
        % acc comes from the accelerations of the model without this term (applyTuning).
        % No new constant.
        nS = numel(s.chord);  mpc = sp.massParams.com_t(:, 1);
        if isfield(sp, 'aero') && isfield(sp.aero, 'as'); aS = sp.aero.as; else; aS = deg2rad(14); end
        if isfield(sp, 'aero') && isfield(sp.aero, 'd');  dS = sp.aero.d;  else; dS = deg2rad(6);  end
        for i = 1:nS
            cD = s.chordDir(:, i);  nD = s.normalDir(:, i);
            p  = [s.xgc_body(i); s.ygc_body(i); s.zgc_body(i)];
            vi = V + cross(omega, p - mpc);
            vc = cD.'*vi;  vn = nD.'*vi;  q2 = vc^2 + vn^2;
            if q2 < 1e-12; continue; end
            al = abs(atan2(vn, vc));
            if al > pi/2; al = pi - al; end
            wSt = 1 - (1 - tanh((al - aS)/dS))/2;              % stalled fraction
            if D.turnAlphaDot
                dvB  = acc.dVb + cross(acc.dOm, p - mpc);
                adot = (vc*(nD.'*dvB) - vn*(cD.'*dvB))/q2;    % rate of change of the angle of attack
            else
                adot = s.spanDir(:, i).'*omega;                % spin about the strip's span (experiment 19)
            end
            Sl  = abs(adot)*s.chord(i)/(2*sqrt(q2));
            h   = 1 - exp(-(Sl/D.turnS0)^D.turnPow);
            dN  = 0.5*sp.rhoFluid*s.chord(i)*s.dz(i)*wSt*D.turnDrag*h*(D.CD2long - D.CD2)*abs(vn)*sqrt(q2);
            dF  = -sign(vn)*dN*nD;
            lcp = a.xcp(i) - s.xgc_body(i);
            Fx  = Fx + dF;
            Mx  = Mx + cross(p - mpc + lcp*cD, dF);
        end
    end

    if D.munkRollX ~= 1
        % ACROSS-SPAN ADDED-MASS MOMENT, scaled properly (replaces the knob munkRoll).
        % For one strip the added-mass moment is  -(v x p),  p = m2 vn n_hat,  which is
        %     -m2 vn vc s_hat   (in-section: the part the model already removes)
        %     +m2 vn vs c_hat   (across the span: roll)
        % with the STRIP's own velocity. This scales only the second part, strip by strip:
        %     dM = (munkRollX - 1) * sum m2 vn vs c_hat
        % The older knob munkRoll blended whole right-hand sides instead. That is exact
        % for a body that is not turning, but for a turning body it also removes pieces
        % that belong with the model's other added-mass terms and leaves a spurious
        % torque along the strips' span axes (it spun bowed seeds up as rotors).
        nS = numel(s.chord);  mpc = sp.massParams.com_t(:, 1);
        for i = 1:nS
            p  = [s.xgc_body(i); s.ygc_body(i); s.zgc_body(i)];
            vi = V + cross(omega, p - mpc);
            m2 = pi*sp.rhoFluid*(s.chord(i)/2)^2*s.dz(i);
            Mx = Mx + (D.munkRollX - 1)*m2*(s.normalDir(:,i).'*vi)*(s.spanDir(:,i).'*vi)*s.chordDir(:,i);
        end
    end

    if D.amInPlane ~= 1
        % IN-PLANE ADDED-MASS FORCE, scaled (experiment 22).
        % Ideal-fluid theory gives each strip an attached fluid momentum along its normal,
        %     p = m2 * vn * n_hat,      m2 = pi rho (c/2)^2 dz,
        % and, when the seed rotates, the force needed to turn that momentum:
        %     f = -omega x p        (always in the plane of the strip, never normal to it)
        % acting at the strip. In the source 2D model this is the term (m + m22)*thetadot*vy.
        % The same theory gives each strip a moment -(v x p). The model has already replaced
        % the in-section part of that moment by the measured centre-of-pressure torque
        % ('residual' mode), and the layer removes the across-span part (munkRollX = 0), but
        % the force f is kept at full ideal strength. For a rotor the two cancel exactly in
        % ideal flow, so keeping one and not the other leaves a large torque about the spin
        % axis on a bowed seed. amInPlane scales f, strip by strip, with its moment:
        %     dF = (1 - amInPlane) * (omega x p)   at the strip centre.
        nS = numel(s.chord);  mpc = sp.massParams.com_t(:, 1);
        for i = 1:nS
            p  = [s.xgc_body(i); s.ygc_body(i); s.zgc_body(i)];
            vi = V + cross(omega, p - mpc);
            m2 = pi*sp.rhoFluid*(s.chord(i)/2)^2*s.dz(i);
            dF = (1 - D.amInPlane)*cross(omega, m2*(s.normalDir(:,i).'*vi)*s.normalDir(:,i));
            Fx = Fx + dF;
            Mx = Mx + cross(p - mpc, dF);
        end
    end

    if D.copShift ~= 0
        % WHERE THE NORMAL LOAD ACTS ALONG THE SPAN (Richards et al. 2008, eqs. 7-9).
        % Measured on held plates: the force sits upwind of the centre by
        %     d = (c_flow/4) (1 - angle of attack / 90 deg)
        % along a line at angle xi from the long axis, tan(xi) = tan(tilt)/(span/chord),
        % where tilt is the wind direction in the plate's plane measured from the span and
        % c_flow = area / across-flow span. The chordwise part is already in the strips'
        % own centre-of-pressure law; this term adds the SPANWISE part, d cos(xi) toward
        % the leading tip, for the WHOLE normal load: translational, rotational lift and
        % the span-lift term together.
        % The model's added-mass (Munk) roll moment does part of the same job, but only
        % for the load that is odd in the normal velocity, so a tumbling seed gets a
        % heading torque from it and no levelling torque from its lift. Use with
        % munkRollX = 0 so the effect is not counted twice.
        u = V(1);  v = V(2);  w = V(3);
        inPl = hypot(u, w);
        if inPl > 1e-9
            gam = atan2(abs(u), abs(w));                         % tilt: 0 = along the span
            eps_ = atan2(abs(v), inPl);                          % angle of attack
            xi  = atan2(tan(gam), b/c);
            cFlow = b*c/(b*abs(sin(gam)) + c*abs(cos(gam)));
            zcp = sign(w)*(cFlow/4)*(1 - eps_/(pi/2))*cos(xi);   % toward the leading tip
            Fn  = a.F_aero_body(2) - a.F_edge(2) + Fx(2);        % whole normal load so far
            Mx(1) = Mx(1) - D.copShift*zcp*Fn;                   % (z s_hat) x (Fn n_hat) = -z Fn x_hat
        end
    end

    if D.rotLiftAtCoP ~= 0
        % ROTATIONAL LIFT AT THE CENTRE OF PRESSURE.
        % The model applies each strip's rotational lift (the CR term, lift made by
        % turning about the span) at mid-chord. Its source paper (Pomerenk & Ristroph)
        % calls that point the "centre of rotational lift" and sets it to mid-chord as a
        % simplifying choice, for lack of data. Richards et al. (2008, eq. 10) instead
        % let the rotation-induced normal force act where the static force acts, and
        % note that this is what makes a shaft-mounted plate tumble. Thin-aerofoil theory
        % puts the circulatory part at the quarter chord.
        % This term moves the rotational lift from mid-chord to the model's OWN centre of
        % pressure, l_cp(alpha): no new constant. It adds, per strip,
        %     dM = (l_cp * chord_dir) x F_rotLift = 0.5 rho c^2 dz CR w_s v_c l_cp  s_hat
        % which is a torque in the direction of the turn whenever the strip has chordwise
        % speed, and zero when it is broadside or not turning.
        nS = numel(s.chord);
        if isfield(sp, 'aero') && isfield(sp.aero, 'CR'); CR = sp.aero.CR; else; CR = 1.1; end
        mpc = sp.massParams.com_t(:, 1);
        for i = 1:nS
            cD = s.chordDir(:, i);  sD = s.spanDir(:, i);
            p  = [s.xgc_body(i); s.ygc_body(i); s.zgc_body(i)];
            vi = V + cross(omega, p - mpc);
            vc = cD.'*vi;  ws = sD.'*omega;
            lcp = a.xcp(i) - s.xgc_body(i);                 % the model's centre-of-pressure offset (m), signed
            Mx  = Mx + D.rotLiftAtCoP*0.5*sp.rhoFluid*s.chord(i)^2*s.dz(i)*CR*ws*vc*lcp*sD;
        end
    end
end
