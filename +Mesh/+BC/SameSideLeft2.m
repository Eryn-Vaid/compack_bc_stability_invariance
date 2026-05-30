classdef SameSideLeft2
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

        % Lyapunov & Barrier
        V           = 0.5 * mean((Uphys - ustar).^2);
        H_raw       = ubar^2 - mean(Uphys.^2);       

        % dV, dH
        dV_dt       = @(u_a, u_b) (u_a - ustar(1)) * f(u_a) ...
                    - (u_b - ustar(end)) * f(u_b) ...
                    - F(u_a) ...
                    + F(u_b);

        dH_dt       = @(u_a, u_b) -2 * u_a * f(u_a) ...
                    + 2 * u_b * f(u_b) ...
                    + F(u_a) ...
                    - F(u_b);


        dv_constr   = @(u_a, z1) dV_dt(u_a,z1) + gammaV * V;
        dh_constr   = @(u_a, z2) -dH_dt(u_a,z2) - gammaB * H_raw;

        % fmincon constraints       
        function [cineq, ceq] = constr_L(vars)
            u_a     = vars(1); 
            z1      = vars(2);
            z2      = vars(3);
            cineq   = [ dv_constr(u_a, z1);
                      dh_constr(u_a, z2) ];
            ceq = [];
        end

        cost        = @(x) x(1)^2;

        lb          = [0;     0;     0];
        u_b         = [umax;  umax;  umax];

        x0          = [u_b(1); 0; 0];

        opts        = optimoptions('fmincon','Display','off','MaxIterations',5);
        sol         = fmincon(cost, x0, [],[],[],[], lb, u_b, @constr_L, opts);

        u_a_star    = sol(1);

        global data
            data.Vvec           = [data.Vvec, V];
            data.Hvec           = [data.Hvec, H_raw];
            data.u_a            = [data.u_a, u_a_star];
            data.u_b            = [data.u_b, NaN];

        if ndims >= 1 
            U(:,m,:)            = u_a_star;
            U(:,m+ngc,:)        = u_a_star;
            U(:,nx(1)+m,:)      = U(:,nx(1),:);
            U(:,nx(1)+m+ngc,:)  = U(:,nx(1),:);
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
