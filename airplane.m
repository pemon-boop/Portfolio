function d_state = airplane(~, state, mu_earth)
% EQ of motion for a 2 body system
x = state(1);
y = state(2);
z = state(3);

dx = state(4);
dy = state(5);
dz = state(6);

r = norm([x y z]);

ddx = -mu_earth*x/r^3;
ddy = -mu_earth*y/r^3;
ddz = -mu_earth*z/r^3;

d_state = [dx; dy; dz; ddx; ddy; ddz]; % Must be a column vector
end