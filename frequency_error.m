function frequency_error()
    close all; clf;

    % System Parameters
    mass_range = linspace(5, 104, 100);
    %num_masses = 500;
    total_mass = 5;
    tension_force = 10;
    string_length = 10;
    damping_coeff = 0.001;
    
    mode = 2;
    wrs = [1.22, 2.32, 3.21];

    amplitude_Uf = 0.1;
    omega_Uf = wrs(mode); %wr3
    
    w = 1;
    h = 5;
    Uf_func = @(t_in) amplitude_Uf*cos(omega_Uf*t_in);
    dUfdt_func = @(t_in) -omega_Uf*amplitude_Uf*sin(omega_Uf*t_in);

    string_params = struct();
    string_params.M = total_mass;
    string_params.Uf_func = Uf_func;
    string_params.dUfdt_func = dUfdt_func;
    string_params.Tf = tension_force;
    string_params.L = string_length;
    string_params.c = damping_coeff;

    L = string_params.L;
    rho = string_params.M/L;
    wavespeed = sqrt(string_params.Tf/rho);

    freqs_diff = zeros(1, length(mass_range));
    
    for i = 1:length(mass_range)
        num_masses = mass_range(i);
        string_params.n = num_masses;
        string_params.dx = string_params.L/(num_masses+1);

        string_params
        
        %load string_params into rate function
        my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);
        
        
        %initial conditions
        U0 = zeros(num_masses, 1);
        dUdt0 = zeros(num_masses, 1);
        V0 = [U0;dUdt0];
        
        tspan = linspace(0,30,1000);
        
        %run the integration
        % [tlist, Vlist] = ode45(my_rate_func,tspan,V0);
    
        % modal analysis bit
        [M_mat, K_mat] = construct_2nd_order_matrices(string_params);
        %Use MATLAB to solve the generalized eigenvalue problem
        [Ur_mat,lambda_mat] = eig(K_mat,M_mat)
        y = size(Ur_mat)
    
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
    
        freq_calc = (wavespeed*pi*mode)/string_params.L;
        freq_real = wr2;
        freq_diff(i) = freq_calc - freq_real;

    end


    semilogy(mass_range, freq_diff, "b.", MarkerSize=5); hold on
    ylabel("Difference (-)", 'Interpreter','latex');
    xlabel("Number of masses (-)", 'Interpreter','latex')
    title("Error in Frequency Prediction for Second Mode Shape", 'Interpreter','latex')
    myfig = gcf();
    exportgraphics(myfig , 'freq_error.png', 'Resolution', 600);

