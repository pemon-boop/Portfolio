function [dv0_plus,DV_0,DV_f,DV_total] = cw_twoimpulse(dr,drf,dv0,period,t)

% This function uses the equation form of the Clohessy-Wiltshire equations
% to calculate position and velocity (relative) with known input values.
% CIRCULAR ORBIS ONLY.

% INPUT time, period (in seconds), and delta_r vector (3x1)
% OUTPUT: delta_v +

n = 2*pi / period; % mean motion

% Matrix Method

rr = phi_rr(n, t);
rv = phi_rv(n, t);
vr = phi_vr(n, t);
vv = phi_vv(n, t);

% Final outputs
dv0_PLUS_start_burn = inv(rv)*(drf + (-rr*dr));
dvf_MINUS_off_burn = vr*dr + vv*dv0_PLUS_start_burn;

% Redefining to match common nomenclature equations
dv0_plus = dv0_PLUS_start_burn;
dv0_minus = dv0;
dvf_minus = dvf_MINUS_off_burn;

% Total Delta-V for initial burn
DV_0 = dv0_plus - dv0_minus;

% Total Delta-V for final (second) burn
DV_f = -dvf_minus;

% TOTAL DELTA V FOR MANEUVER
DV_total = norm(DV_0) + norm(DV_f);
end