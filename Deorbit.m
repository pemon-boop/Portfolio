function [value,isterminal,direction] = Deorbit(time, state, Cd, area, mass)
h = state(1);
ecc = state(2);
theta = state(3);
raan = state(4);
inc = state(5);
omega = state(6);

[rVect, ~] = COEs2rv(h, ecc, theta, raan, inc, omega, 'idk', mu_earth);
r = norm(rVect);

ALT = r - re;

value = ALT - 100;
isterminal = 1;
direction = -1;
end