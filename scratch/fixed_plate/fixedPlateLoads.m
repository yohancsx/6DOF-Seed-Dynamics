function L = fixedPlateLoads(sp, wBody, omegaBody)
% FIXEDPLATELOADS  The model's air loads on a seed or plate HELD in a steady stream,
% optionally turning at a fixed rate. No flight is simulated.
%
%   L = fixedPlateLoads(sp, wBody)              held still
%   L = fixedPlateLoads(sp, wBody, omegaBody)   turning at a prescribed, constant rate
%
% The model is called unchanged (seed6DOFODE3D, for its force and torque breakdown).
% The body sits at the identity attitude and moves at -wBody through still air, which
% is the same thing as air arriving at +wBody.
%
% INPUTS
%   sp        : seed parameters (buildSeedParams, or applyTuning's second output).
%   wBody     : 3x1 velocity of the AIR relative to the body, body axes (m/s).
%               Body axes: x = chord, y = plate normal, z = span.
%   omegaBody : 3x1 angular velocity of the body, body axes (rad/s). Default zero.
%
% OUTPUT  L, all in body axes and about the centre of mass:
%   .F        total force  = strips + edge drag + added-mass force
%   .M        total moment = strips + edge drag + added-mass moment
%   .F_strips, .M_strips   the quasi-steady strip part alone (incl. edge drag)
%   .F_am,     .M_am       the added-mass part
%   .q        dynamic pressure 0.5*rho*|w|^2
%
% ADDED MASS FOR A PRESCRIBED MOTION
%   In flight the model solves Kirchhoff's equations, so part of the fluid's reaction
%   sits on the left-hand side as added inertia. For a body held at a constant
%   velocity in the stream and turning steadily, the body-frame velocity changes as
%   Vdot = -omega x V with omegadot = 0, and the fluid's reaction is
%       F_am = A_t (omega x V) - omega x P
%       M_am = A_c'(omega x V) - omega x L_f - [V x P (+ in-section part, as the model applies it)]
%   with P = A_t V + A_c omega, L_f = A_c' V + A_r omega. Held still (omega = 0) this
%   is just minus the model's Munk moment, in whichever mode the seed is set to
%   ('residual' by default).

    if nargin < 3 || isempty(omegaBody); omegaBody = [0; 0; 0]; end
    wBody = wBody(:);  omegaBody = omegaBody(:);
    V = -wBody;                                         % body velocity through still air
    x = [0; 0; 0; 1; 0; 0; 0; V; omegaBody];
    [~, a] = seed6DOFODE3D(0, x, sp);
    mp = getMassProperties(0, sp);
    P  = mp.A_trans*V + mp.A_coup*omegaBody;
    Lf = mp.A_coup.'*V + mp.A_rot*omegaBody;
    wxV = cross(omegaBody, V);

    L.F_strips = a.F_aero_body;
    L.M_strips = a.tau_body;
    tauMunk = a.tau_addedMass;                          % as the model applies it
    L.F_extra = [0; 0; 0];  L.M_extra = [0; 0; 0];
    if isfield(sp, 'tuning')
        % the removable tuning layer (scratch/tuning_screen): the same blend of the
        % added-mass moment and the same extra terms that applyTuning uses in flight
        D = sp.tuning;
        if D.k ~= 0 || D.munkRoll ~= 1
            spR = sp;  spR.addedMassMomentMode = 'residual';  [~, aR] = seed6DOFODE3D(0, x, spR);
            spF = sp;  spF.addedMassMomentMode = 'full';      [~, aF] = seed6DOFODE3D(0, x, spF);
            tauMunk = D.munkRoll*aR.tau_addedMass + D.k*(aF.tau_addedMass - aR.tau_addedMass);
        end
        [L.F_extra, L.M_extra] = tuningExtraLoads(sp, V, omegaBody, a, D);
    end
    L.F_am = mp.A_trans*wxV - cross(omegaBody, P);
    L.M_am = mp.A_coup.'*wxV - cross(omegaBody, Lf) - tauMunk;
    L.F = L.F_strips + L.F_am + L.F_extra;
    L.M = L.M_strips + L.M_am + L.M_extra;
    L.q = 0.5*sp.rhoFluid*(wBody.'*wBody);
end
