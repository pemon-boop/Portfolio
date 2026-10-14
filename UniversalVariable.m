function [r,v] = UniversalVariable(r0, v0, del_time, TOL, mu)
% Universal Variable function
% Uses universal variable to calculate new state of an orbit after given amount of time
% Find specific energy
    v_mag = norm(v0);
    r_mag = norm(r0);
    E = ((v_mag^2)/2) - (mu/r_mag);
    % Find a
    a = -mu/(2*E);
    % Find initial iniversal variable
    UV = ((sqrt(mu))*del_time)/a;
    % Find new universal varialbe using stumpf functions and newtons iterator
    % Define functions for newtons iteration
    err = 1;
    % Newton's function
    while err > TOL
    % Stumpf functions
        z = (UV)^2/a;
    if z > 0
        S = (sqrt(z) - sin(sqrt(z)))/((sqrt(z))^3);
        C = (1 - cos(sqrt(z)))/z;
    elseif z < 0
        S = (sinh(sqrt(-z)) - sqrt(-z))/((sqrt(-z))^3);
        C = (cosh(sqrt(-z)) - 1)/(-z);
    else
        S = 1/6;
        C = 1/2;
    end
    % Define functions
        f = @(UV)(sqrt(mu)*del_time) - ((UV)^2*S + (dot(r0, v0))/(sqrt(mu))*(UV^2)*C + (r_mag * UV) * (1-(z*S)));
        fprime = @(UV) ((UV^2)*C + (dot(r0, v0))/(sqrt(mu))*UV*(1 - (z*S))+ (r_mag*(1-(z*C))));
        UV_new = UV + f(UV)/fprime(UV);
        err = abs(UV_new - UV);
        UV = UV_new;
    end
    % Lagrange Coefficients
    f_lagrange = 1 - ((UV^2)/r_mag)*C;
    g_lagrange = del_time - (1/sqrt(mu))*(UV^3)*S;
    
    % Define new r vector
    r = f_lagrange*r0 + g_lagrange*v0;
    
    % Lagrange coefficients for velo
    f_lagrange1 = (sqrt(mu)/(r_mag*norm(r)))*UV*(z*S -1);
    g_lagrange1 = 1 - (UV^2)/(norm(r))*C;
    
    % Define new velo vector
    v = f_lagrange1*r0 + g_lagrange1*v0;
end