function [timeout, stateout] = Encke(r_vec, v_vec, timespan,dt, Cd, A, mass, w_earth)
t = 0; % initial time
t_final = timespan;
r_osc = r_vec;
v_osc = v_vec;

% Define epoch
del_r_vec0 = 0;
del_r0 = 0;
q = 0;
F_q = 0;
del_v_vec0 = 0;
del_v0 = 0;

i = 2;
timeout = t:dt:t_final;

while t < t_final
    alt_osc = norm(r_osc) - 6378;

    if alt_osc <= 100
        break
    end

    v_rel_vec = v_osc - cross(w_earth,r_osc);
    v_rel = norm(v_rel_vec);

    h_ell = norm(r_osc) - 6378; % km
    [density] = expDrag(h_ell); % kg/m^3
    rho = density*1000^3; % kg/km^3;
    a_drag = -0.5*(Cd*A/mass)*rho*v_rel^2*(v_rel_vec/v_rel);

    del_a_vec = a_drag;
    del_v_vec = a_drag*dt + del_v_vec0;
    del_r_vec = 0.5*del_a_vec*dt^2 + del_v_vec*dt + del_r_vec0;

    % Use universal variable
    TOL = 1e-10;
    mu_earth = 398600; % kg^3/s^2

    % USING CURTIS' Universal Variable CODE
    [r_osc_prop, v_osc_prop] = Curtis_UV(r_osc, v_osc, v_osc, dt);

    if (norm(del_r_vec)/norm(r_osc)) > 0.000001 %Rectify
        r_vec = r_osc_prop + del_r_vec;
        v_vec = v_osc_prop + del_v_vec;

        stateout(i,:) = [r_vec; v_vec];

        r_osc = r_vec;
        v_osc = v_vec;

        del_r_vec0 = 0;
        del_r0 = 0;
        q = 0;
        F_q = 0;
        del_v_vec0 = 0;
        del_v0 = 0;
    else
        q = (dot(del_r_vec,(2*r_osc_prop - del_r_vec)))/norm(r_osc_prop)^2;
        F_q = ((q^2 - 3*q + 3)/(1 + (1 -q)^1.5))*q;

        del_a_vec = a_drag - (mu_earth/(norm(r_osc_prop)^3))*(del_r_vec - F_q*r_osc_prop);
        del_v_vec0 = a_drag*dt + del_v_vec0;
        del_r_vec0 = 0.5*del_a_vec*dt^2 + del_v_vec*dt + del_r_vec0;

        stateout(i,:) = [r_osc_prop; v_osc_prop];

        r_osc = r_osc_prop;
        v_osc = v_osc_prop;
    end

    t = t + dt;
    i = i + 1;
end
end