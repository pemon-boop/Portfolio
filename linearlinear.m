function linearlinear(Rvect, vvect, delr0, delv0, tf, mu)    
% Rvect - position of target
% vvect - velocity of target
% delr0 - relative position of chaser to target
% delv0 - relative velocity of chaser to target
% tf - time final
% mu - mu of governing body prob just earth for now
%
%

R = norm(Rvect);

hvect = cross(Rvect, vvect);

% find specific angular momentum (h)
% h = sqrt(2*mu*rp*ra/(ra + rp)); also works
h = norm(hvect);

tspan = [0 tf];
del = [delr0 delv0];
    
options = odeset('RelTol', 1e-8, 'AbsTol', 1e-8);
[t, statenew] = ode45(@bark, tspan, del, options);
    
    
    function dydt = bark(~, del, mu)
        
        % chaser stuff
        vc_x = vvect(1); % velocities
        vc_y = vvect(2);
        vc_z = vvect(3);
        
        ac_x = (2/(R^3) + h^2/(R^4))*Rvect(1) - 2*dot(vvect, Rvect)/(R^4)*h*Rvect(2) + 2*h/(R^2)*vc_y; % accelerations
        ac_y = -(mu/(R^3) - h^2/(R^4))*Rvect(2) + 2*dot(vvect, Rvect)/(R^4)*h*Rvect(1) - 2*h/(R^2)*vc_x;
        ac_z = -mu/(R^3)*Rvect(3);
        
        % target stuff
        vt_x = del(4); % velocities
        vt_y = del(5);
        vt_z = del(6);
        at_x = -mu * del(1) / R^3; % accelerations
        at_y = -mu * del(2) / R^3;
        at_z = -mu * del(3) / R^3;

        dydt = [vc_x vc_y vc_z ac_x ac_y ac_z vt_x vt_y vt_z at_x at_y at_z]'; % dydt(1:6) chaser stuff, dydt(7:12) target stuff
    end
end
