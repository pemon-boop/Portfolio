%% Improvement to Gauss Curtis
%...Use Algorithm 5.6 to improve the accuracy of the initial estimates.
    function [r1, r2, r3, v2] = AERO557GaussExtensionCurtis(r2,v2,q1,q2,q3,f1,g1,f3,g3,qhat1,qhat2,qhat3,mu,Do,D,tau1,tau3,R1,R2,R3)
%...Initialize the iterative improvement loop and set error tolerance:
q1_old = q1;  q2_old = q2;  q3_old = q3;
diff1    = 1;     diff2    = 1;     diff3    = 1;
n    = 0;
nmax = 1000;
tol  = 1.e-8;

%...Iterative improvement loop:
while ((diff1 > tol) && (diff2 > tol) && (diff3 > tol)) && (n < nmax)
    n = n+1;

%...Compute quantities required by universal kepler's equation:
    ro  = norm(r2);
    vo  = norm(v2);
    vro = dot(v2,r2)/ro;
    a   = 2/ro - vo^2/mu;

%...Solve universal Kepler's equation at times tau1 and tau3 for
%   universal anomalies x1 and x3:
    [rtemp1,vtemp1,ff1,gg1,fdot1,gdot1,xnew1] =  AERO557kepler( r2,v2, tau1);
    [rtemp3,vtemp3,ff3,gg3,fdot3,gdot3,xnew3] =  AERO557kepler( r2,v2, tau3);
    %[rtemp1,vtemp1,ff1,gg1] = rv2newUniVar(r2,v2, tau1) ;
    %[rtemp1,vtemp1,ff3,gg3] = rv2newUniVar(r2,v2, tau3);
%...Update the f and g functions at times tau1 and tau3 by 
%   averaging old and new:
    f1    = (f1 + ff1)/2;
    f3    = (f3 + ff3)/2;
    g1    = (g1 + gg1)/2;
    g3    = (g3 + gg3)/2;
    %f1 = ff1;
    %f3 = ff3;
    %g1 = gg1;
    %g3 = gg3;

%...Equations 5.96 and 5.97:
    c1    =  g3/(f1*g3 - f3*g1);
    c3    = -g1/(f1*g3 - f3*g1);

%...Equations 5.109a, 5.110a and 5.111a:
    q1  = 1/Do*(      -D(1,1) + 1/c1*D(2,1) - c3/c1*D(3,1));
    q2  = 1/Do*(   -c1*D(1,2) +      D(2,2) -    c3*D(3,2));
    q3  = 1/Do*(-c1/c3*D(1,3) + 1/c3*D(2,3) -       D(3,3));

%...Equations 5.86:
    r1    = R1 + q1*qhat1;
    r2    = R2 + q2*qhat2;
    r3    = R3 + q3*qhat3;

%...Equation 5.118:
    v2    = (-f3*r1 + f1*r3)/(f1*g3 - f3*g1);

%...Calculate differences upon which to base convergence:
    diff1 = abs(q1 - q1_old);
    diff2 = abs(q2 - q2_old);
    diff3 = abs(q3 - q3_old);

%...Update the slant ranges:
    q1_old = q1;  q2_old = q2;  q3_old = q3;
end
%...End iterative improvement loop

fprintf('\n( **Number of Gauss improvement iterations = %g)\n\n',n)
   
    %% Kepler

% ------------------------------------------------------------------------------
%
%                           function kepler
%
%  this function solves keplers problem for orbit determination and returns a
%    future geocentric equatorial (ijk) position and velocity vector.  the
%    solution uses universal variables.
%
%  author        : david vallado                  719-573-2600   22 jun 2002
%
%  revisions
%    vallado     - fix some mistakes                             13 apr 2004
%
%  inputs          description                    range / units
%    ro          - ijk position vector - initial  km
%    vo          - ijk velocity vector - initial  km / s
%    dtsec       - length of time to propagate    s
%
%  outputs       :
%    r           - ijk position vector            km
%    v           - ijk velocity vector            km / s
%    error       - error flag                     'ok', ...
%
%  locals        :
%    f           - f expression
%    g           - g expression
%    fdot        - f dot expression
%    gdot        - g dot expression
%    xold        - old universal variable x
%    xoldsqrd    - xold squared
%    xnew        - new universal variable x
%    xnewsqrd    - xnew squared
%    znew        - new value of z
%    c2new       - c2(psi) function
%    c3new       - c3(psi) function
%    dtsec       - change in time                 s
%    timenew     - new time                       s
%    rdotv       - result of ro dot vo
%    a           - semi or axis                   km
%    alpha       - reciprocol  1/a
%    sme         - specific mech energy           km2 / s2
%    period      - time period for satellite      s
%    s           - variable for parabolic case
%    w           - variable for parabolic case
%    h           - angular momentum vector
%    temp        - temporary real*8 value
%    i           - index
%
%  coupling      :
%    mag         - magnitude of a vector
%    findc2c3    - find c2 and c3 functions
%
%  references    :
%    vallado       2004, 95-103, alg 8, ex 2-4
%
% [r,v] =  kepler  ( ro,vo, dtsec );
% ------------------------------------------------------------------------------

function [r,v,f,g,fdot,gdot,xnew] =  AERO557kepler( ro,vo, dtseco)
%function [r,v,errork] =  kepler  ( ro,vo, dtseco, fid );

        % -------------------------  implementation   -----------------
        % set constants and intermediate printouts
        small = 1.0e-10;

        infinite  = 999999.9;
        

        % -------------------------  mathematical  --------------------
      
        twopi  = 2.0 * pi;
        halfpi = pi * 0.5;

        % -------------------------  conversions  ---------------------
        ft2m    =    0.3048;
        
        nm2m    = 1852;
        
        
        

% -----------------------  physical constants  ----------------
        % WGS-84/EGM-96 constants used here
        re         = 6378.137;         % km
        flat       = 1.0/298.257223563;
        omegaearth = 7.292115e-5;     % rad/s
        mue         = 398600.4418;      % km3/s2
        mum        = 3.986004418e14;   % m3/s2

        % derived constants from the base values
        eccearth = sqrt(2.0*flat - flat^2);
        eccearthsqrd = eccearth^2;

        renm = re / nm2m;
        reft = re * 1000.0 / ft2m;

        tusec = sqrt(re^3/mue);
        tumin = tusec / 60.0;
        tuday = tusec / 86400.0;

        omegaearthradptu  = omegaearth * tusec;
        omegaearthradpmin = omegaearth * 60.0;

        velkmps = sqrt(mue / re);
        velftps = velkmps * 1000.0/ft2m;
        velradpmin = velkmps * 60.0/re;
%for afspc
%velkmps1 = velradpmin*6378.135/60.0   7.90537051051763
%mu1 = velkmps*velkmps*6378.135        3.986003602567418e+005        
        degpsec = (180.0 / pi) / tusec;
        radpday = 2.0 * pi * 1.002737909350795;

        speedoflight = 2.99792458e8; % m/s
        au = 149597870.0;      % km
        earth2moon = 384400.0; % km
        moonradius =   1738.0; % km
        sunradius  = 696000.0; % km

        masssun   = 1.9891e30;
        massearth = 5.9742e24;
        massmoon  = 7.3483e22;

        show = 'n';
        numiter    =    50;
        
        if show =='y'
            fprintf(1,' ro %16.8f %16.8f %16.8f ER \n',ro/re );
            fprintf(1,' vo %16.8f %16.8f %16.8f ER/TU \n',vo/velkmps );
        end

        % --------------------  initialize values   -------------------
        ktr   = 0;
        xold  = 0.0;
        znew  = 0.0;
        errork = '      ok'; 
        dtsec = dtseco;
        mulrev = 0;
        
        if ( abs( dtseco ) > small )
            magro = mag( ro );
            magvo = mag( vo );
            rdotv= dot( ro,vo );

            % -------------  find sme, alpha, and a  ------------------
            sme= ( (magvo^2)*0.5  ) - ( mue /magro );
            alpha= -sme*2.0/mue;
            
            if ( abs( sme ) > small )
                a= -mue / ( 2.0 *sme );
            else
                a= infinite;
            end
            if ( abs( alpha ) < small )   % parabola
                alpha= 0.0;
            end

            if show =='y'
                fprintf(1,' sme %16.8f  a %16.8f alp  %16.8f ER \n',sme/(mue/re), a/re, alpha*re );
                fprintf(1,' sme %16.8f  a %16.8f alp  %16.8f km \n',sme, a, alpha );
                fprintf(1,' ktr      xn        psi           r          xn+1        dtn \n' );
            end

            % ------------   setup initial guess for x  ---------------
            % -----------------  circle and ellipse -------------------
            if ( alpha >= small )
                period= twopi * sqrt( abs(a)^3.0/mue  );
                % ------- next if needed for 2body multi-rev ----------
                if ( abs( dtseco ) > abs( period ) )
                    mulrev = floor(dtseco/period);
                end;
                if ( abs(alpha-1.0 ) > small )
                     xold = sqrt(mue)*dtsec * alpha;
                else
                     % - first guess can't be too close. ie a circle, r=a
                     xold = sqrt(mue) * dtsec * alpha * 0.97;
                end
            else
                % --------------------  parabola  ---------------------
                if ( abs( alpha ) < small )
                    h = cross( ro,vo );
                    magh = mag(h);
                    p= magh*magh/mue;
                    s= 0.5  * (halfpi - datan( 3.0 *sqrt( mue / (p*p*p) )* dtsec ) );
                    w= atan( tan( s )^(1.0 /3.0 ) );
                    xold = sqrt(p) * ( 2.0 *cot(2.0 *w) );
                    alpha= 0.0;
                else
                    % ------------------  hyperbola  ------------------
                    temp= -2.0 * mue * dtsec / ...
                          ( a*( rdotv + sign(dtsec)*sqrt(-mue*a)* ...
                          (1.0 -magro*alpha) ) );
                    xold= sign(dtsec) * sqrt(-a) *log(temp);
                end

             end

            ktr= 1;
            dtnew = -10.0;
            
            while ((abs(dtnew/sqrt(mue) - dtsec) >= small) && (ktr < numiter))
                xoldsqrd = xold*xold;
                znew     = xoldsqrd * alpha;

                % ------------- find c2 and c3 functions --------------
                [c2new,c3new] = findc2c3( znew );

                % ------- use a newton iteration for new values -------
                rval = xoldsqrd*c2new + rdotv/sqrt(mue) *xold*(1.0 -znew*c3new) + ...
                         magro*( 1.0  - znew*c2new );
                dtnew= xoldsqrd*xold*c3new + rdotv/sqrt(mue)*xoldsqrd*c2new + ...
                         magro*xold*( 1.0  - znew*c3new );

                % ------------- calculate new value for x -------------
                xnew = xold + ( dtsec*sqrt(mue) - dtnew ) / rval;


               if show =='y'
                   fprintf(1,'%3i %11.7f %11.7f %11.7f %11.7f %11.7f \n', ...
                          ktr,xold,znew,rval,xnew,dtnew);                      
                   fprintf(1,'%3i %11.7f %11.7f %11.7f %11.7f %11.7f \n', ...
                          ktr,xold/sqrt(re),znew,rval/re,xnew/sqrt(re),dtnew/sqrt(mue));
               end

                ktr = ktr + 1;
                xold = xnew;
            end

            if ( ktr >= numiter )
                errork= 'knotconv';
                fprintf(1,'not converged in %2i iterations \n',numiter );
                %v = zeros(1:3);
                %r = zeros(1:3);
                for i= 1 : 3
                    v(i)= 0.0;
                    r(i)= v(i);
                end
            else
                % --- find position and velocity vectors at new time --
                xnewsqrd = xnew*xnew;
                f = 1.0  - ( xnewsqrd*c2new / magro );
                g = dtsec - xnewsqrd*xnew*c3new/sqrt(mue);
                %v = zeros(1:3);
                %r = zeros(1:3);
                for i= 1 : 3
                    r(i)= f*ro(i) + g*vo(i);
                end
                magr = mag( r );
                gdot = 1.0  - ( xnewsqrd*c2new / magr );
                fdot = ( sqrt(mue)*xnew / ( magro*magr ) ) * ( znew*c3new-1.0  );
                for i= 1 : 3
                    v(i)= fdot*ro(i) + gdot*vo(i);
                end
                mag( v );
                temp= f*gdot - fdot*g;
                if ( abs(temp-1.0 ) > 0.00001  )
                    errork= 'fandg';
                end

                if show =='y'
                    fprintf(1,'f %16.8f g %16.8f fdot %16.8f gdot %16.8f \n',f, g, fdot, gdot );
                    fprintf(1,'f %16.8f g %16.8f fdot %16.8f gdot %16.8f \n',f, g/tusec, fdot*tusec, gdot );
                    fprintf(1,'r1 %16.8f %16.8f %16.8f ER \n',r/re );
                    fprintf(1,'v1 %16.8f %16.8f %16.8f ER/TU \n',v/velkmps );
                end
             end  % if
          else
            % ----------- set vectors to incoming since 0 time --------
            %v = zeros(1:3);
            %r = zeros(1:3);
            for i=1:3
                r(i)= ro(i);
                v(i)= vo(i);
            end
        end
end %kepler
% ------------------------------------------------------------------------------
%
%                           function findc2c3
%
%  this function calculates the c2 and c3 functions for use in the universal
%    variable calculation of z.
%
%  author        : david vallado                  719-573-2600   27 may 2002
%
%  revisions
%                -
%
%  inputs          description                    range / units
%    znew        - z variable                     rad2
%
%  outputs       :
%    c2new       - c2 function value
%    c3new       - c3 function value
%
%  locals        :
%    sqrtz       - square root of znew
%
%  coupling      :
%    sinh        - hyperbolic sine
%    cosh        - hyperbolic cosine
%
%  references    :
%    vallado       2001, 70-71, alg 1
%
% [c2new,c3new] = findc2c3 ( znew );
% ------------------------------------------------------------------------------

function [c2new,c3new] = findc2c3 ( znew );

        small =     0.000001;

        % -------------------------  implementation   -----------------
        if ( znew > small )
            sqrtz = sqrt( znew );
            c2new = (1.0 -cos( sqrtz )) / znew;
            c3new = (sqrtz-sin( sqrtz )) / ( sqrtz^3 );
        else
            if ( znew < -small )
                sqrtz = sqrt( -znew );
                c2new = (1.0 -cosh( sqrtz )) / znew;
                c3new = (sinh( sqrtz ) - sqrtz) / ( sqrtz^3 );
            else
                c2new = 0.5;
                c3new = 1.0 /6.0;
            end
        end
end

% ------------------------------------------------------------------------------
%
%                            function mag
%
%  this function finds the magnitude of a vector.  the tolerance is set to
%    0.000001, thus the 1.0e-12 for the squared test of underflows.
%
%  author        : david vallado                  719-573-2600   30 may 2002
%
%  revisions
%    vallado     - fix tolerance to match coe, eq, etc            3 sep 2002
%
%  inputs          description                    range / units
%    vec         - vector
%
%  outputs       :
%    mag         - magnitude
%
%  locals        :
%    none.
%
%  coupling      :
%    none.
%
% mag = ( vec );
% ----------------------------------------------------------------------------- }

function mag = mag ( vec )

        temp= vec(1)*vec(1) + vec(2)*vec(2) + vec(3)*vec(3);

        if abs( temp ) >= 1.0e-16
            mag= sqrt( temp );
        else
            mag= 0.0;
        end

end
    end %extension