classdef SameSideRight2
methods (Static)
    function U      = updateBoundary(U, mesh, t, params)

        umax        = params.umax;
        ubar        = params.ubar;
        ustar       = params.ustar;
        ngc         = mesh.ngc;
        nx          = mesh.nx;
        ndims       = mesh.ndims;
        m           = 1:ngc;  % Boundary index


        f           = params.f;
        F           = params.Fp;

        gammaV      = params.gammaV;
        gammaB      = params.gammaB;

        % Extract physical state
        Uphys       = stripPhysRow(U, ngc, nx(1));
        u_a         = Uphys(1);      
        u_b         = Uphys(end);   

        % Lyapunov & Barrier 
        V           = 0.5 * mean((Uphys - ustar).^2);
        H_raw       = ubar^2 - mean(Uphys.^2);

        % dV, dH
        dV_dt       = @(u_a, u_b) (u_a - ustar(1))*f(u_a) ...
                    - (u_b - ustar(end))*f(u_b) ...
                    - F(u_a) ...
                    + F(u_b);

        dH_dt       = @(u_a, u_b) -2 * u_a * f(u_a) ...
                    + 2 * u_b * f(u_b) ... 
                    + F(u_a) ...
                    - F(u_b);

        dv_constr   = @(z) dV_dt(u_a, z) + gammaV * V;
        dh_constr   = @(z) -dH_dt(u_a, z) - gammaB * H_raw;

        % fmincon constraints
        cost        = @(z) z.^2; 
            
        function [cineq, ceq] = constr_R(z)
            cineq   = [ dv_constr(z);
                      dh_constr(z) ];
            ceq     = [];
        end

        lb          = params.U1;
        ubnd        = umax;
        z0          = min(max(u_b, lb), ubnd);   

        opts        = optimoptions('fmincon','Display','off','MaxIterations',5);
        try
            ub_star = fmincon(cost, z0, [],[],[],[], lb, ubnd, @constr_R, opts);
        catch
            ub_star = z0;
        end

        global data
            data.Vvec           = [data.Vvec, V];
            data.Hvec           = [data.Hvec, H_raw];
            data.u_a            = [data.u_a, NaN];     
            data.u_b            = [data.u_b, ub_star]; 

        if  ndims >= 1
            U(:,m,:)            = U(:,ngc+1,:);
            U(:,m+ngc,:)        = U(:,ngc+1,:);
            U(:,nx(1)+m,:)      = ub_star;
            U(:,nx(1)+m+ngc,:)  = ub_star;
        end

    end
end
end

% helper
function Uphys      = stripPhysRow(Ufull, ngc, nx1)
    Ufull           = Ufull(:).';
    W               = numel(Ufull);

    if W == nx1
        Uphys       = Ufull;
    elseif W == nx1 + 2*ngc
        Uphys       = Ufull(ngc + (1:nx1));
    elseif W == nx1 + 4*ngc
        Uphys       = Ufull(2*ngc + (1:nx1));
    else
        error('Unexpected U length.');
    end
end
