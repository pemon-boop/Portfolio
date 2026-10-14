function [deltaV] = calcBurnDv(mu,rp,vinf)
        % Calculates 2-body patched conic delta-v for injection or
        % departure burn from/to a hyperbolic orbit to/from a circular
        % parking orbit
        
        vCirc = sqrt(mu/rp); % Velocity of circular parking orbit [km/s]
        % Curtis, Orbital Mechanics for Engineering Students 3rd Ed. 
        % Eq. 8.41
        
        vp = sqrt(vinf^2+2*mu/rp); % Velocity at periapsis of hyperbolic orbit [km/s]
        % Eq. 8.40
        
        deltaV = vp - vCirc; % delta-V required to get from circular
        % parking orbit to hyperbolic orbit or vice-versa
end
