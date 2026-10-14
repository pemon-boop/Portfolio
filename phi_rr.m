function rr_matrix = phi_rr(n, t)
% t - time in seconds
% n - mean motion in ???
    rr_matrix = [4-3*cos(n*t) 0 0; 
                 6*(sin(n*t)-n*t) 1 0;
                 0 0 cos(n*t)];
end

