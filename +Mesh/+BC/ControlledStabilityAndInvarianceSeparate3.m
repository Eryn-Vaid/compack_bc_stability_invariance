classdef ControlledStabilityAndInvarianceSeparate3
    methods (Static)
        function U      = updateBoundary(U, mesh, t, params)                        
         
            umax        = params.umax;
            ubar        = params.ubar;      
            ustar       = params.ustar;     
            ngc         = mesh.ngc;
            nx          = mesh.nx;
            ndims       = mesh.ndims;
            m           = 1:ngc;  % Boundary index

            if isfield(mesh,'dx')
                DX      = mesh.dx(1);
            else
                DX      = 1 / nx(1);
            end
            f           = params.f;          
            Fp          = params.Fp;         
     
            gammaV      = params.gammaV;     
            gammaH      = params.gammaB;     

            u_star      = ustar * ones(size(U));   
            u_bar       = ubar;                    

            F           = @(u) Fp(u);                   
            V           = @(u) 0.5 * sum((u - u_star).^2) * DX;
            H           = @(u) (u_bar)^2 - sum(u.^2) * DX;

            dV_dt       = @(u_a, u_b) (u_a - u_star(1)) * f(u_a) ...
                        - (u_b - u_star(end)) * f(u_b) ...
                        - F(u_a) ...
                        + F(u_b);

            dH_dt       = @(u_a, u_b) -2 * u_a * f(u_a) ...
                        + 2 * u_b * f(u_b) ...
                        + F(u_a) ...
                        - F(u_b);

            dv_constr   = @(u_a, z1) dV_dt(u_a, z1) + gammaV * V(U);
            dh_constr   = @(u_a, z2) -dH_dt(u_a, z2) - gammaH * H(U);

            function [cineq, ceq] = constr_V(ua_z1_z2)
                cineq   = [ dv_constr(ua_z1_z2(1), ua_z1_z2(2)); 
                          dh_constr(ua_z1_z2(1), ua_z1_z2(3)) ]; 
                ceq     = [];
            end

            function [cineq, ceq] = constr_H(ua_z1_z2)
                cineq   = [ dv_constr(ua_z1_z2(2), ua_z1_z2(1)) ;
                            dh_constr(ua_z1_z2(3), ua_z1_z2(1))];
                ceq     = [];
            end

            cost_V      = @(ua_z1_z2) ua_z1_z2(1)^2; 

            cost_H      = @(ub_z1_z2) ub_z1_z2(1)^2;   

            lb_V        = [0;              u_bar;          u_bar];
            ub_V        = [umax - u_bar;   umax;           umax];

            lb_H        = [u_bar;          0;              0];
            ub_H        = [umax;           umax - u_bar;   umax - u_bar];

            opts        = optimoptions('fmincon','Display','off','MaxIterations',5);

            
            ua_z1_z2_star           = fmincon( ...
                cost_V, [0; 0; 0], [], [], [], [], ...
                lb_V, ub_V, @constr_V, opts);

            ub_z1_z2_star           = fmincon( ...
                cost_H, [0; 0; 0], [], [], [], [], ...
                lb_H, ub_H, @constr_H, opts);

            global data
                data.Vvec           = [data.Vvec, V(U)];
                data.Hvec           = [data.Hvec, H(U)];
                data.u_a            = [data.u_a, ua_z1_z2_star(1)];
                data.u_b            = [data.u_b, ub_z1_z2_star(1)];
       
            if ndims >= 1
                U(:, m, :)          = ua_z1_z2_star(1);
                U(:, m+ngc, :)      = ua_z1_z2_star(1);
                U(:, nx(1)+m, :)    = ub_z1_z2_star(2);
                U(:, nx(1)+m+ngc,:) = ub_z1_z2_star(2);
            end
        end
    end
end
