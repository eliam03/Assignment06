function frequency_comparison()
    close all;

    % System Parameters
    total_mass = 1;
    tension_force = total_mass*9.81;
    string_length = 50;

    % Low and high number of discrete masses
    N_low = 5;
    N_high = 100;

    % Have the smae number of modes and masses
    num_modes = [N_low N_high];

    %String Properties (density and wave speed)
    rho = total_mass/string_length;
    c_wave = sqrt(tension_force/rho);
    
    %Figure Layout 
    fig = figure();
    set(fig,'Units','pixels', 'Position',[100 100 1200 500]);
    tl = tiledlayout(1,2,'TileSpacing','compact', 'Padding','compact');
    N_values = [N_low, N_high];

    %Compare low mass and high mass
    for j = 1:2

        N = N_values(j);

        % Distance between neighboring masses
        dx = string_length/(N+1);
        
        %Struct with system parameters
        string_params = struct();
        string_params.n = N;
        string_params.M = total_mass;
        string_params.Tf = tension_force;
        string_params.L = string_length;
        string_params.dx = dx;

        % Mass and stiffness matrices
        [M_mat,K_mat] = construct_2nd_order_matrices(string_params);

        % Discrete resonant frequencies
        [~,lambda_mat] = eig(K_mat,M_mat);
        lambda = real(diag(lambda_mat));
        omega_discrete = sqrt(lambda);
        omega_discrete = sort(omega_discrete);

        %data to plot
        % Harmonic index: n = 1, 2, 3, ...
        harmonic_index = (1:num_modes(j))';

        % Keep only the first modes
        omega_discrete = omega_discrete(1:num_modes(j));

        % Continuous resonant frequencies
        omega_continuous = c_wave*harmonic_index*pi/string_length;

        % Plot
        ax = nexttile;

        % Continuous frequencies
        plot(harmonic_index,omega_continuous, 'o-','LineWidth', 1.5,'MarkerSize',7); hold on;

        % Discrete frequencies
        plot(harmonic_index,omega_discrete,'o--','LineWidth',1.5, 'MarkerSize',7);

        %Labels, title, legend
        xlabel('Harmonic Index, $n$','Interpreter','latex','FontSize',13);
        ylabel('Resonant Frequency, $\omega_n$ (rad/s)','Interpreter','latex','FontSize',13);
        title(sprintf('$N=%d$ Masses',N),'Interpreter','latex','FontSize',14);
        legend('Continuous','Discrete','Interpreter','latex','FontSize',11,'Location','northwest');

        set(ax, 'TickLabelInterpreter','latex', 'FontSize',11);
        %xticks(1:num_modes(j));
        grid on;

    end

    % Overall Title
    title(tl, 'Continuous vs. Discrete Resonant Frequencies', 'Interpreter','latex', 'FontSize',16);
    % Save Figure
    exportgraphics(fig, 'frequency_comparison.png','Resolution',600);
end
