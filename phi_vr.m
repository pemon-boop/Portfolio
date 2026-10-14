function vr_matrix = phi_vr(n, t)
% t - time in seconds
% n - mean motion in ???
    vr_matrix = [3*n*sin(n*t) 0 0;
                 6*n*(cos(n*t) -1) 0 0;
                 0 0 -n*sin(n*t)];
end

