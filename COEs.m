function [h, ecc, theta, RAAN, inc, AoP, a, T] = COEs(r0, v0, mu)
% Function for finding 6 classical orbital elements in rad
% and a lil extra
    r = norm(r0);
    v = norm(v0);
    v_r = dot(r0, v0)/r;
    % Magnitude of h
    h_vec = cross(r0, v0);
    h = norm(h_vec);
    % Inclination
    inc = acos(h_vec(3)/h);
    k = [0 0 1];
    node_line = cross(k, h_vec);
    N = norm(node_line);
    % Eccentricity
    e_vec = 1/mu * ((v^2 - mu/r)*r0 - (r*v_r*v0));
    ecc = norm(e_vec);

    if node_line(2) > 0
        RAAN = acos(node_line(1)/N);
    elseif node_line(2) < 0 
        RAAN = 2*pi - acos(node_line(1)/N);
    end
    
    % Argument of perigee
    if e_vec(3) < 0
        AoP = 2*pi - acos(dot(node_line, e_vec)/N/ecc);
    else
        AoP = acos(dot(node_line, e_vec)/N/ecc);
    end
    
    % True anomaly
    if v_r >= 0
        theta = acos(dot(e_vec, r0)/ecc/r);
    elseif v_r < 0
        theta = 2*pi - acos(dot(e_vec, r0)/ecc/r);
    end
    
    r_p = h^2/mu/(1+ecc);
    r_a = r_p * (-1 - ecc)/(ecc - 1);
    a =  (r_p + r_a)/2;
    T = 2*pi/sqrt(mu)*a^(3/2);
end
