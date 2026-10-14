clc; clear; close all

%%
% constants/givens
mu_earth = 398600;
r_earth = 6378;
alt = 250; % km
ecc = 0.1;
inc = 51; % degs
RAAN = 0;
AoP = 0;
theta = 0;

r_p = alt + r_earth;
r_a = r_p * (-1 - ecc)/(ecc - 1); % greater than r_p so we're good
a =  (r_p + r_a)/2; % semi major axis

% find period
T = 2*pi/sqrt(mu_earth)*a^(3/2); % [sec]
tf = 5*T;

delr0 = [-1 -1 0]; % diff b/w pos of chaser and target [m/s]
delv0 = [0 2 0]; % vel of chaser [m/s]

% target/chief stuff
[Rvect, vvect] = COEs2rv(theta, ecc, a, AoP, inc, RAAN, mu_earth);
R = norm(Rvect);

y0 = [delr0 delv0]';

options = odeset('RelTol', 1e-8, 'AbsTol', 1e-8);
[t, y] = ode45(@(t, y) LinearEOM(t, y, R, h, Rvect, vvect, delr0, delv0, mu_earth), [0 total_time], y0, options);


%%
Example_7_03

%% curtis code

% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% function Example_7_03
% ~~~~~~~~~~~~~~~
%{
 This function plots the motion of chaser B relative to target A
 for the data in Example 7.3. See Figures 7.6
and 7.7
.
 mu - gravitational parameter (kmˆ3/sˆ2)
 RE - radius of the earth (km)
 Target orbit at time t = 0:
 rp - perigee radius (km)
 e - eccentricity
 i - inclination (rad)
 RA - right ascension of the ascending node (rad)
 omega - argument of perigee (rad)
 theta - true anomaly (rad)
 ra - apogee radius (km)
 h - angular momentum (kmˆ2/s)
 a - semimajor axis (km)
 T - period (s)
 n - mean motion (rad/s)
 dr0, dv0 - initial relative position (km) and relative velocity (km/s)
 of B in the co-moving frame
 t0, tf - initial and final times (s) for the numerical integration
 R0, V0 - initial position (km) and velocity (km/s) of A in the
 geocentric equatorial frame
 y0 - column vector containing r0, v0
%}
% User M-functions required: sv_from_coe, rkf45
% User subfunctions required: rates
% –––––––––––––––––––––––––––––––––––––––––––––
clear all; close all; clc
global mu
mu = 398600;
RE = 6378;
%...Input data:
% Prescribed initial orbital parameters of target A:
rp = RE + 300;
e = 0.1;
i = 0;
RA = 0;
omega = 0;
theta = 0;
% Additional computed parameters:
ra = rp*(1 + e)/(1 - e);
h = sqrt(2*mu*rp*ra/(ra + rp));
a = (rp + ra)/2;
T = 2*pi/sqrt(mu)*a^1.5;
n = 2*pi/T;
% Prescribed initial state vector of chaser B in the co-moving frame:
dr0 = [-1 0 0];
dv0 = [ 0 -2*n*dr0(1) 0];
t0 = 0;
tf = 5*T;
%...End input data
%...Calculate the target's initial state vector using Algorithm 4.5:
[R0, V0] = sv_from_coe([h e RA i omega theta],mu);
%...Initial state vector of B's orbit relative to A
y0 = [dr0 dv0]';
%...Integrate Equations 7.34 using Algorithm 1.3:
[t,y] = ode45(@(t,f) rates(t, f, R0, V0), [t0 tf], y0);
plotit
return
% ~~~~~~~~~~~~~~~~~~~
function dydt = rates(t,f)
% ~~~~~~~~~~~~~~~~~~~
%{
 This function computes the components of f(t,y) in Equation 7.36
.
 t - time
 f - column vector containing the relative position and
 velocity vectors of B at time t
 R, V - updated state vector of A at time t
 X, Y, Z - components of R
 VX, VY, VZ - components of V
 R_ - magnitude of R
 RdotV - dot product of R and V
 h - magnitude of the specific angular momentum of A
 dx , dy , dz - components of the relative position vector of B
 dvx, dvy, dvz - components of the relative velocity vector of B
 dax, day, daz - components of the relative acceleration vector of B
 dydt - column vector containing the relative velocity
 and acceleration components of B at time t
 User M-function required: rv_from_r0v0
%}
% ––––––––––––––––––––––––
%...Update the state vector of the target orbit using Algorithm 3.4:
[R,V] = rv_from_r0v0(R0, V0, t);
X = R(1); Y = R(2); Z = R(3);
VX = V(1); VY = V(2); VZ = V(3);
R_ = norm([X Y Z]);
RdotV = dot([X Y Z], [VX VY VZ]);
h = norm(cross([X Y Z], [VX VY VZ]));
dx = f(1); dy = f(2); dz = f(3);
dvx = f(4); dvy = f(5); dvz = f(6);
dax = (2*mu/R_^3 + h^2/R_^4)*dx - 2*RdotV/R_^4*h*dy + 2*h/R_^2*dvy;
day = -(mu/R_^3 - h^2/R_^4)*dy + 2*RdotV/R_^4*h*dx - 2*h/R_^2*dvx;
daz = -mu/R_^3*dz;
dydt = [dvx dvy dvz dax day daz]';
end %rates
% ~~~~~~~~~~~
function plotit
% ~~~~~~~~~~~
%...Plot the trajectory of B relative to A:
% –––––––––––––
hold on
plot(y(:,2), y(:,1))
axis on
axis equal
axis ([0 40 -5 5])
xlabel('y (km)')
ylabel('x (km)')
grid on
box on
%...Label the start of B's trajectory relative to A:
text(y(1,2), y(1,1), 'o')
end %plotit
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

function [r, v] = sv_from_coe(coe,mu)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
 This function computes the state vector (r,v) from the
 classical orbital elements (coe).
 mu - gravitational parameter (kmˆ3/sˆ2)
 coe - orbital elements [h e RA incl w TA]
 where
 h = angular momentum (kmˆ2/s)
 e = eccentricity
 RA = right ascension of the ascending node (rad)
 incl = inclination of the orbit (rad)
 w = argument of perigee (rad)
 TA = true anomaly (rad)
 R3_w - Rotation matrix about the z-axis through the angle w
 R1_i - Rotation matrix about the x-axis through the angle i
 R3_W - Rotation matrix about the z-axis through the angle RA
 Q_pX - Matrix of the transformation from perifocal to geocentric
 equatorial frame
 rp - position vector in the perifocal frame (km)
 vp - velocity vector in the perifocal frame (km/s)
 r - position vector in the geocentric equatorial frame (km)
 v - velocity vector in the geocentric equatorial frame (km/s)
 User M-functions required: none
%}
% ––––––––––––––––––––––––––––––––––––––––––––––
h = coe(1);
e = coe(2);
RA = coe(3);
incl = coe(4);
w = coe(5);
TA = coe(6);
%...Equations 4.45 and 4.46 (rp and vp are column vectors):
rp = (h^2/mu) * (1/(1 + e*cos(TA))) * (cos(TA)*[1;0;0] + sin(TA)*[0;1;0]);
vp = (mu/h) * (-sin(TA)*[1;0;0] + (e + cos(TA))*[0;1;0]);
%...Equation 4.34:
R3_W = [ cos(RA) sin(RA) 0
 -sin(RA) cos(RA) 0
 0 0 1];
%...Equation 4.32:
R1_i = [1 0 0
 0 cos(incl) sin(incl)
 0 -sin(incl) cos(incl)];
%...Equation 4.34:
R3_w = [ cos(w) sin(w) 0
 -sin(w) cos(w) 0
 0 0 1];
%...Equation 4.49:
Q_pX = (R3_w*R1_i*R3_W)';
%...Equations 4.51 (r and v are column vectors):
r = Q_pX*rp;
v = Q_pX*vp;
%...Convert r and v into row vectors:
r = r';
v = v';
end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

function [R,V] = rv_from_r0v0(R0, V0, t)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
 This function computes the state vector (R,V) from the
 initial state vector (R0,V0) and the elapsed time.
 mu - gravitational parameter (kmˆ3/sˆ2)
 R0 - initial position vector (km)
 V0 - initial velocity vector (km/s)
 t - elapsed time (s)
 R - final position vector (km)
 V - final velocity vector (km/s)
% User M-functions required: kepler_U, f_and_g, fDot_and_gDot
%}
% ––––––––––––––––––––––––––––––––––––––––––––––
%...Magnitudes of R0 and V0:
r0 = norm(R0);
v0 = norm(V0);
%...Initial radial velocity:
vr0 = dot(R0, V0)/r0;
%...Reciprocal of the semimajor axis (from the energy equation):
alpha = 2/r0 - v0^2/mu;
%...Compute the universal anomaly:
x = kepler_U(t, r0, vr0, alpha);
%...Compute the f and g functions:
[f, g] = f_and_g(x, t, r0, alpha);
%...Compute the final position vector:
R = f*R0 + g*V0;
%...Compute the magnitude of R:
r = norm(R);
%...Compute the derivatives of f and g:
[fdot, gdot] = fDot_and_gDot(x, r, r0, alpha);
%...Compute the final velocity:
V = fdot*R0 + gdot*V0;
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
end

% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 function x = kepler_U(dt, ro, vro, a)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
 This function uses Newton's method to solve the universal
 Kepler equation for the universal anomaly.
 mu - gravitational parameter (kmˆ3/sˆ2)
 x - the universal anomaly (kmˆ0.5)
 dt - time since x = 0 (s)
 ro - radial position (km) when x = 0
 vro - radial velocity (km/s) when x = 0
 a - reciprocal of the semimajor axis (1/km)
 z - auxiliary variable (z = a*xˆ2)
 C - value of Stumpff function C(z)
 S - value of Stumpff function S(z)
 n - number of iterations for convergence
 nMax - maximum allowable number of iterations
 User M-functions required: stumpC, stumpS
%}
% ––––––––––––––––––––––––––––––––––––––––––––––

%...Set an error tolerance and a limit on the number of iterations:
error = 1.e-8;
nMax = 1000;
%...Starting value for x:
x = sqrt(mu)*abs(a)*dt;
%...Iterate on Equation 3.65
%until until convergence occurs within
%...the error tolerance:
n = 0;
ratio = 1;
while abs(ratio) > error && n <= nMax
 n = n + 1;
 C = stumpC(a*x^2);
 S = stumpS(a*x^2);
 F = ro*vro/sqrt(mu)*x^2*C + (1 - a*ro)*x^3*S + ro*x - sqrt(mu)*dt;
 dFdx = ro*vro/sqrt(mu)*x*(1 - a*x^2*S) + (1 - a*ro)*x^2*C + ro;
 ratio = F/dFdx;
 x = x - ratio;
end
%...Deliver a value for x, but report that nMax was reached:

% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

 end
% end