function orbitplot(rv, vv, tf, mu)
if tf == 'idk'
    epsilon = ((norm(vv)^2)/2)-(mu/norm(rv)); %solving for epsilon
    a = -1*(mu)/(2*epsilon); %semi-major axis calculation
    oneperiod = 2*pi*a^(3/2)/sqrt(mu);
    tspan = [0 oneperiod];
else
    tspan=[0 tf];
end
initial = [rv vv]; %state vector
options = odeset('RelTol',1e-8,'AbsTol',1e-8);
[~,statenew]=ode45(@accel,tspan,initial,options,mu);
plot3(statenew(:,1),statenew(:,2),statenew(:,3))
hold on
title("Orbit Trajectory")
xlabel("X Position (km)")
ylabel("Y Position (km)")
zlabel("Z Position (km)")
grid on

    function [statef] = accel(~,state,mu)
        x=state(1);
        y=state(2);
        z=state(3);
        dx=state(4);
        dy=state(5);
        dz=state(6);
        r = norm([x y z]);
        ddx = -mu*x/r^3;
        ddy = -mu*y/r^3;
        ddz = -mu*z/r^3;

        statef = [dx;dy;dz;ddx;ddy;ddz]; %Column vector!

    end
end