function [rho, drho] = rhosCW(rho0, drho0, T, t)
% rhor0 - initial rho [km]
% drho0 - initial rho_dot [km/s]
% T - period [sec]
% t - how much time [sec]

    n = 2*pi/T;

    delx = 4*rho0(1) + 2*drho0(2)/n + drho0(1)/n*sin(n*t) - (3*rho0(1) + 2*drho0(2)/n)*cos(n*t);
    dely = 2*drho0(1)/n*cos(n*t) + (6*rho0(1) + 4*drho0(2)/n)*sin(n*t) - (6*n*rho0(1) + 3*drho0(2))*t - 2*drho0(1)/n + rho0(2);
    delz = rho0(3)*cos(n*t) + drho0(3)/n*sin(n*t);

    rho = [delx dely delz];

    ddelx = drho0(1)*cos(n*t) + (3*n*rho0(1) + 2*drho0(2))*sin(n*t);
    ddely = (6*n*rho0(1) + 4*drho0(2))*cos(n*t) - 2*drho0(1)*sin(n*t) - (6*n*rho0(1) + 3*drho0(2));
    ddelz = -rho0(3)*n*sin(n*t) + drho0(3)*cos(n*t);

    drho = [ddelx ddely ddelz];
end

