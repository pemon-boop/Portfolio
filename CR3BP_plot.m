function CR3BP_plot(rvect, vvect, t)
tspan = [0 t];
state1 = [rvect, vvect];

options = odeset('RelTol', 1e-8, 'AbsTol',1e-8);
[~, orbit] = ode45(@orbit_3body, tspan, state1, options);

plot(orbit(:, 1), orbit(:, 2))
title("Orbit Trajectory")
xlabel("X Position [~]")
ylabel("Y Position [~]")

function dstate = orbit_3body(~, state)
    mu = 0.0125;

    x = state(1);
    y = state(2);
    z = state(3);

    dx = state(4);
    dy = state(5);
    dz = state(6);

    r1 = sqrt((x-mu)^2 + y^2 + z^2);
    r2 = sqrt((x+1-mu)^2 + y^2 + z^2);

    ddx = -((1-mu)*(x-mu))/r1^3 - mu*(x+1-mu)/r2^3 + x + 2*dy;
    ddy = -((1-mu)*y)/r1^3 - (mu*y)/r2^3 + y - 2*dx;
    ddz = -((1-mu)*z)/r1^3 - (mu*z)/r2^3;

    dstate = [dx; dy; dz; ddx; ddy; ddz];
end
end