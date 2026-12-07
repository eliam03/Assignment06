function mode_comparison()
    close all; clf;

    % System Parameters
    num_masses = 5;
    total_mass = 10;
    tension_force = total_mass*9.81;
    string_length = 50;
    damping_coeff = 1;
    
    dx = string_length/(num_masses+1);
    
    mode = 2;
    wrs = [1.22, 2.32, 3.21];

    amplitude_Uf = 0.1;
    omega_Uf = wrs(mode); %wr3
    
    %list of x points (including the two endpoints)
    xlist = linspace(0,string_length,num_masses+2);
    
    Uf_func = @(t_in) amplitude_Uf*cos(omega_Uf*t_in);
    dUfdt_func = @(t_in) -omega_Uf*amplitude_Uf*sin(omega_Uf*t_in);
    
    %generate the struct
    string_params = struct();
    string_params.n = num_masses;
    string_params.M = total_mass;
    string_params.Uf_func = Uf_func;
    string_params.dUfdt_func = dUfdt_func;
    string_params.Tf = tension_force;
    string_params.L = string_length;
    string_params.c = damping_coeff;
    string_params.dx = dx;
    
    %load string_params into rate function
    my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);
    
    
    %initial conditions
    U0 = zeros(string_params.n, 1);
    dUdt0 = zeros(string_params.n, 1);
    V0 = [U0;dUdt0];
    
    tspan = linspace(0,30,1000);
    
    %run the integration
    [tlist, Vlist] = ode45(my_rate_func,tspan,V0);

    % modal analysis bit
    [M_mat, K_mat] = construct_2nd_order_matrices(string_params);
    %Use MATLAB to solve the generalized eigenvalue problem
    [Ur_mat,lambda_mat] = eig(K_mat,M_mat);

    % mode shape 1
    U1 = Ur_mat(:, 1);
    wr1 = sqrt(lambda_mat(1, 1));

    % mode shape 1
    U2 = Ur_mat(:, 2);
    wr2 = sqrt(lambda_mat(2, 2));

    % mode shape 1
    U3 = Ur_mat(:, 3);
    wr3 = sqrt(lambda_mat(3, 3));

    wreal = [wr1, wr2, wr3];

    fontsize_val = 9;

% Create ONE figure that contains BOTH plots
fig1 = figure(1);
clf(fig1)

set(fig1, ...
    'Units','pixels', ...
    'Position',[100 100 1200 800]);

% Use tiledlayout instead of subplot
tl = tiledlayout(fig1,2,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

% Overall title

wr = wreal(mode);

sgtitle(tl, ...
    sprintf('Mode %d: Predicted $\\omega_n = %.3f$ rad/s', ...
    mode,wr), ...
    'Interpreter','latex', ...
    'FontSize',16);

%  TOP: Predicted Mode Shape

    ax1 = nexttile(tl,1);

% Select predicted mode shape
U_mode = -Ur_mat(:,mode);

% Eigenvectors have arbitrary amplitude, so normalize for visualization
U_mode = U_mode/max(abs(U_mode));

% Scale it so it fits nicely in the plot
y_n = 1.2;
U_mode_plot = 0.7*y_n*U_mode;

% For the unforced mode shape, both endpoints are zero
y_mode = [0;
          U_mode_plot;
          0]

plot(ax1, ...
    xlist,y_mode, ...
    'k-o', ...
    'LineWidth',2, ...
    'MarkerSize',12, ...
    'MarkerFaceColor','k');

ylabel(ax1, ...
    'Predicted Mode Shape $u_r(x)$ (-)', ...
    'Interpreter','latex', ...
    'FontSize',fontsize_val);

title(ax1, ...
    'Continuous vs. Discrete Mode Shapes', ...
    'Interpreter','latex', ...
    'FontSize',14);

set(ax1, ...
    'TickLabelInterpreter','latex', ...
    'FontSize',fontsize_val);

grid(ax1,'on')
xlim(ax1,[0 string_length])
ylim(ax1,[-y_n y_n])


ax2 = nexttile(tl,2);

% final string shape
U_end = Vlist(end,1:num_masses)';

y_end_temp = [0;
             U_end;
             Uf_func(tlist(end))]

y_end = -1*y_end_temp*(norm(y_mode)/norm(y_end_temp));

string_plot = plot(ax2, ...
    xlist,y_end, ...
    'k-o', ...
    'LineWidth',2, ...
    'MarkerSize',12, ...
    'MarkerFaceColor','r');

ylabel(ax2, ...
    'Simulated Displacement $u(x,t)$ (-)', ...
    'Interpreter','latex', ...
    'FontSize',fontsize_val);

title(ax2, ...
    'Actual Mode Shape $u_r(x)$ (-)', ...
    'Interpreter','latex', ...
    'FontSize',14);

set(ax2, ...
    'TickLabelInterpreter','latex', ...
    'FontSize',fontsize_val);

grid(ax2,'on')
xlim(ax2,[0 string_length])
ylim(ax2,[-y_n y_n])


% Shared x-axis label

xlabel(tl, ...
    'Position Along the String ($x$) (-)', ...
    'Interpreter','latex', ...
    'FontSize',fontsize_val);

    myfig = gcf();
    exportgraphics(myfig , '5_masses_mode_2.png', 'Resolution', 600);