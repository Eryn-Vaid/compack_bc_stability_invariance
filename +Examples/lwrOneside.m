function data_all = lwrOneside()

%% Declare variables

    close all;
    clear all;
 
    global data

    confBase            = Configuration();
    confBase.model      = Model.LWR;
    confBase.solver     = Flux.Rusanov;
    confBase.timeInt    = @TimeIntegration.FE;
    confBase.tMax       = 15;
    confBase.CFL        = 0.1;
    confBase.mesh       = Mesh.Cartesian([-1,1], 100);
    confBase.initial    = @(x) 0.1 - 0.1 * sin(pi * x); %better for left side
    
    % Choose flux (you can put in your own):

    % Greenshields flux
    f                   = @(u) u.*(1 - u);

    % Polynomial fluxes
    %f                   = @(u) u.*(1 - u).*(1 + 0.5*u);
    %f                   = @(u) 3*u - u.^2 - u.^3 - u.^4;
    %f                   = @(u) 4*u - u.^2 - u.^3 - u.^4 - u.^5;
    %f                   = @(u) 5*u - u.^2 - u.^3 - u.^4 - u.^5 - u.^6; 

    % Log flux
    %f                   = @(u) u .* log((1 + 0.1) ./ (u + 0.1));

    % Gammas (weightings)
    gammaV              = 1e-5; % Weights Stability
    gammaB              = 1e-1; % Weights Safety

    % Min and Max density    
    umax                = 1.0;
    umin                = 0;

    % Declare goals
    ubar                = 1/4;
    ustar               = 1/3;
    % ubar                = 1/5;
    % ustar               = 1/4;
    
    % Calculate integral
    try
        us              = sym('us','real');
        f_sym           = f(us);
        F_sym           = simplify( int(    f_sym, us, 0, us));
        Fp              = matlabFunction(   F_sym, 'Vars', us);
    catch ME
        Fp              = Fintegral(f);
    end

    % Calculate u1 and u2 
    U1                  = solveU(f, ustar, umin, umax);
    U2                  = solveU(f, 0,     umin, umax);
    fprintf(  'U1=%.4f  U2=%.4f  ustar=%.4f  ubar=%.4f\n', U1, U2,  ustar,   ubar);


    % Send over Parameters
    params              = struct('f', f, 'Fp', Fp, 'ustar', ustar,... 
                                'ubar', ubar, 'U1', U1, 'U2', U2, ...
                                'umin', umin, 'umax', umax, ...
                                'gammaV', gammaV, 'gammaB', gammaB );



    % call two-input controller 
    conf_two            = confBase;
    conf_two.bc         = struct();
    conf_two.bc.updateBoundary = @(U,mesh,t) Mesh.BC.ControlledStabilityAndInvarianceSeparate3.updateBoundary(U,mesh,t,params);
    data                = struct('Vvec',[],'Hvec',[],'u_a',[],'u_b',[]);
    tic;
    sol_two             = runSolver(conf_two);
    t_two               = toc;
    data_two            = data;

    % call left only controller
    conf_left           = confBase;
    conf_left.bc        = struct();
    conf_left.bc.updateBoundary =  @(U,mesh,t) Mesh.BC.SameSideLeft2.updateBoundary(U,mesh,t,params);
    data                = struct('Vvec',[],'Hvec',[],'u_a',[],'u_b',[]);
    tic;
    sol_left            = runSolver(conf_left);
    t_left              = toc;
    data_left           = data;

    % call right only controller
    conf_right          = confBase;
    conf_right.bc       = struct();
    conf_right.bc.updateBoundary = @(U,mesh,t) Mesh.BC.SameSideRight2.updateBoundary(U,mesh,t,params);
    data                = struct('Vvec',[],'Hvec',[],'u_a',[],'u_b',[]);
    tic;
    sol_right           = runSolver(conf_right);
    t_right             = toc;
    data_right          = data;


%% Plots
% Everything from this point onwards is just plotting related


%% Signal over time plot
    xphys               = sol_left.mesh.x;
    ngc                 = sol_left.mesh.ngc;
    nx1                 = sol_left.mesh.nx(1);
    %ts                  = [0.3 1.5 3.0 4.5 15.0, confBase.tMax ];
    ts                  = [0.3 1.5 3.0 4.5 15.0];
    Nsteps              = min([numel(data_two.Vvec), numel(data_left.Vvec), numel(data_right.Vvec)]);
    tgrid               = linspace(0, confBase.tMax, Nsteps); 

figure;

for k                   = 1:numel(ts)
    ttarget             = ts(k);
    %subplot(2,3,k); 
    subplot(1, numel(ts), k);
    hold on; 
    grid on;

    % 2 input
    [~, Ufull2]         = sol_two.getAtTime(ttarget);
    Uphys2              = stripPhys(Ufull2, ngc, nx1);
    plot(xphys, Uphys2, '--', 'Color',[0 0.2 0.6], ...
         'LineWidth',1.3, 'DisplayName','2-input');

    % left only
    [~, UfullL]         = sol_left.getAtTime(ttarget);
    UphysL              = stripPhys(UfullL, ngc, nx1);
    plot(xphys, UphysL, '-', 'Color',[0.7 0 0], ...
         'LineWidth',1.3, 'DisplayName','left-only');

    % right only
    [~, UfullR]         = sol_right.getAtTime(ttarget);
    UphysR              = stripPhys(UfullR, ngc, nx1);
    plot(xphys, UphysR, '-', 'Color',[0 0.5 0], ...
         'LineWidth',1.3, 'DisplayName','right-only');

    ylim([0 1]);
    title(sprintf('t = %.1f s', ttarget));
    xlabel('x'); 
    ylabel('u');

    if k == 1
        legend('Location','best');
    end
end

%% Lyapunov stability plots
figure; 
hold on; 
grid on

% 2 input
plot(tgrid, data_two.Vvec(1:Nsteps),  '--', 'Color',[0 0.2 0.6], ...
    'LineWidth',2.0, 'DisplayName','2-input');

% left only
plot(tgrid, data_left.Vvec(1:Nsteps), '-', 'Color',[0.7 0 0], ...
    'LineWidth',2.0, 'DisplayName','left-only');

% right only
plot(tgrid, data_right.Vvec(1:Nsteps),'-', 'Color',[0 0.5 0], ...
    'LineWidth',2.0, 'DisplayName','right-only');

xlabel('Time [t]');
ylabel('V(u(t))');
title('Lyapunov comparison');
legend('Location','northeast');


%% Invariance plots
figure; 
hold on; 
grid on

% 2 input
if isfield(data_two,'Hvec') && ~isempty(data_two.Hvec)
    plot(tgrid, data_two.Hvec(1:Nsteps), '--', 'Color',[0 0.2 0.6], ...
        'LineWidth',2.0, 'DisplayName','2-input');
end

% left only
if isfield(data_left,'Hvec') && ~isempty(data_left.Hvec)
    plot(tgrid, data_left.Hvec(1:Nsteps), '-', 'Color',[0.7 0 0], ...
        'LineWidth',2.0, 'DisplayName','left-only');
end

% right only
if isfield(data_right,'Hvec') && ~isempty(data_right.Hvec)
    plot(tgrid, data_right.Hvec(1:Nsteps), '-', 'Color',[0 0.5 0], ...
        'LineWidth',2.0, 'DisplayName','right-only');
end

xlabel('Time [t]');
ylabel('B(u(t))');
title('Barrier comparison');
legend('Location','northeast');

%% Input Plots
figure; 
hold on; 
grid on

% 2 input
if ~isempty(data_two.u_a)
    plot(tgrid, data_two.u_a(1:Nsteps), '--', 'Color',[0 0.2 0.6], ...
        'LineWidth',2.0, 'DisplayName','2-input u_a');
end
if ~isempty(data_two.u_b)
    plot(tgrid, data_two.u_b(1:Nsteps), '-', 'Color',[0 0.2 0.6], ...
        'LineWidth',1.6, 'DisplayName','2-input u_b');
end

% left only 
if ~isempty(data_left.u_a)
    plot(tgrid, data_left.u_a(1:Nsteps), '-', 'Color',[0.7 0 0], ...
        'LineWidth',1.6, 'DisplayName','left-only u_a');
end

% right only 
if ~isempty(data_right.u_b)
    plot(tgrid, data_right.u_b(1:Nsteps), '-', 'Color',[0 0.5 0], ...
        'LineWidth',1.6, 'DisplayName','right-only u_b');
end

xlabel('Time [t]');
ylabel('Boundary value');
title('Boundary inputs over time');
legend('Location','best');

    data_all = struct();
    data_all.sol_two    = sol_two;
    data_all.sol_left   = sol_left;
    data_all.sol_right  = sol_right;
    data_all.data_two   = data_two;
    data_all.data_left  = data_left;
    data_all.data_right = data_right;
    data_all.t_two      = t_two;
    data_all.t_left     = t_left;
    data_all.t_right    = t_right;

end

%% Helper Functions

%ghosts
function Uphys = stripPhys(Ufull, ngc, nx1)
    Ufull               = Ufull(:).';
    W                   = numel(Ufull);
    if W == nx1
        Uphys           = Ufull;
    elseif W == nx1 + 2*ngc
        Uphys           = Ufull(ngc     + (1:nx1));
    elseif W == nx1 + 4*ngc
        Uphys           = Ufull(2*ngc   + (1:nx1));
    else
        error('Incorrect length %d (nx1=%d,  ngc=%d).', W, nx1, ngc);
    end
end

%derivatives
function d = d1(fh,u)
    h                   = max(1e-6, 1e-6*(1+abs(u)));
    d                   = (fh(u+h) - fh(u-h)) ./ (2*h);
end
function d = d2(fh,u)
    h                   = max(1e-5, 1e-5*(1+abs(u)));
    d                   = (fh(u+h) - 2*fh(u) + fh(u-h)) ./ (h.^2);
end
function den = d2safe(fh,u)
    den                 = d2(fh,u); tiny = 1e-12; den(abs(den) < tiny) = tiny;
end

% Solve u + f'(u)/f''(u) = target
function U = solveU(fh, target, a, b)
    lo                  = a + 1e-8; 
    hi                  = b - 1e-8;
    phi                 = @(u) u + d1(fh,u)./d2safe(fh,u) - target;
    N                   = 400;
    grid                = linspace(lo,hi,N);
    vals                = arrayfun(phi,grid);
    good                = ~isnan(vals) & ~isinf(vals);
    grid                = grid(good); 
    vals                = vals(good);
    U                   = NaN;
    for i = 1:numel(grid)-1
        if vals(i)==0 || vals(i)*vals(i+1) < 0
            try
                U       = fzero(phi,[grid(i) grid(i+1)]);
                break
            catch
            end
        end
    end
    if isnan(U)
        obj             = @(u) (phi(u)).^2;
        try
            U           = fminbnd(obj, lo, hi);
        catch
            U           = max(min((a+b)/2,hi),lo);
        end
    end
    U                   = min(max(U,a),b);
end

% Integral
function Fp =   Fintegral(fh)
    Fp                  = @(u) integral_eval(fh,u);
end
function F = integral_eval(fh, u)
    u                   = double(u); 
    F                   = zeros(size(u));
    for i = 1:numel(u)
        ui              = u(i);
        if ~isfinite(ui) 
            F(i)        = NaN; 
            continue 
        end
        if ui >= 0
            F(i)        = integral(@(s) fh(s), 0, ui, ...
                'ArrayValued', true, 'RelTol',1e-8, 'AbsTol',1e-12);
        else
            F(i)        = -integral(@(s) fh(s), ui, 0, ...
                'ArrayValued', true, 'RelTol',1e-8, 'AbsTol',1e-12);
        end
    end
end
