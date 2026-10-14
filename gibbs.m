function v2 = gibbs(r1, r2, r3)
% rvect in eci
% All angles in RADS

mu = 398600;

p = cross(r2, r3);
q = cross(r3, r1);
w = cross(r1, r2);

a_cop =  asin(dot(p/norm(p), r1/norm(r1)));

if abs(a_cop) > deg2rad(1)
    warning('Not coplanar!')
end

theta12  = acos(dot(r1/norm(r1), r2/norm(r2)));
theta23 = acos(dot(r2/norm(r2), r3/norm(r3)));

if theta12 < deg2rad(1) || theta23 < deg2rad(1)
    warning('Angle separation is less than 1 degrees!')
end

d = p + q + w;
n = norm(r1)*p + norm(r2)*q + norm(r3)*w;

r1r2 = norm(r1) - norm(r2);
r3r1 = norm(r3) - norm(r1);
r2r3 = norm(r2) - norm(r3);

s = r1r2*r3 + r3r1*r2 + r2r3*r1;
b = cross(d, r2);
l = sqrt(mu / (norm(d)*norm(n)));
tover2 = l / norm(r2);
v2 = tover2 * b + l * s;
end


