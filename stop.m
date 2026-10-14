function [value, isterminal, direction] = stop(time, state, Cd, area, mass, drag, j2, Cr, jd, SRP, nbody)
mu_earth = 398600;
r_earth = 6378;

% Find COES
h = state(1);
ecc = state(2);
theta = state(3);
raan = state(4);
inc = state(5);
omega = state(6);

% From COES into perifocal frame
[rVect, ~] = COEs2rv(h, ecc, theta, raan, inc, omega, 'idk', mu_earth);
r = norm(rVect);

alt = r - r_earth;

if alt >= 100
    value = 1;
elseif alt < 100
    value = 0;
end

isterminal = 1;
direction = 0;
end
