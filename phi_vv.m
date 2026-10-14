function vv_matrix = phi_vv(n, t)
% t - time in seconds
% n - mean motion in ???
    vv_matrix = [cos(n*t) 2*sin(n*t) 0;
                 -2*sin(n*t) (4*cos(n*t) -3) 0
                 0 0 cos(n*t)];
end

