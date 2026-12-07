function string_simulation_template01()
    close all; clf;

    % System Parameters
    num_masses = 500;
    total_mass = 150;
    tension_force = 9.81;
    string_length = 50;
    damping_coeff = 0.001;
    
    dx = string_length/(num_masses+1);
    
    mode = 2;
    wrs = [1.22, 2.32, 3.21];

    amplitude_Uf = 0.1;
    omega_Uf = wrs(mode); %wr3
    
    %list of x points (including the two endpoints)
    xlist = linspace(0,string_length,num_masses+2);
    
    w = 1;
    h = 5;
    Uf_func = @(t_in) triangle_pulse(t_in, w, h);%amplitude_Uf*cos(omega_Uf*t_in);
    dUfdt_func = @(t_in) triangle_pulse_derivative(t_in, w, h);%-omega_Uf*amplitude_Uf*sin(omega_Uf*t_in);
    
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
    U0 = zeros(num_masses, 1);
    size(U0)
    dUdt0 = zeros(num_masses, 1);
    size(dUdt0)
    V0 = [U0;dUdt0];
    size(V0)
    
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

% Animation

    fname = 'traveling_animation.avi';

    writerObj = VideoWriter(fname);
    writerObj.FrameRate = 30;
    open(writerObj);

    % subplot(2, 1, 1)
    % wr = wreal(mode);
    % ylist = [0; Vlist(end,1:num_masses)'; Uf_func(tlist(end));];
    % plot(xlist, ylist, "b")

    fig1 = figure(); %subplot(2, 1, 2);

    xlabel('Position Along the String ($x$) (-)', 'Interpreter','latex');
    ylabel('Transverse Displacement $u(x,t) (-)$', 'Interpreter','latex');
    title('Vibrating String Simulation', 'Interpreter','latex');
    set(gca, 'TickLabelInterpreter','latex', 'FontSize',14);

    hold on;

    % Plot initial string
    U_initial = Vlist(1,1:num_masses)';

    y_initial = [0; U_initial; Uf_func(tlist(1))];

    string_plot = plot(xlist, y_initial, 'k-o', 'LineWidth',2, 'MarkerSize',1, 'MarkerFaceColor','r');

    % Keep axes fixed during animation
    xlim([0 string_length]);

    % Choose y limits based on the expected motion
    y_n = 6;
    ylim([-y_n y_n]);
    points = zeros(1, length(tlist));

    rho = total_mass/string_length;  
    wavespeed = sqrt(tension_force/rho);
    L = string_params.L;
    rho = string_params.M/L;
    c = sqrt(string_params.Tf/rho) % ??? 
    % Animation

    for frame = 1:length(tlist)

        %short blurb showing how to find x-coord of tracking line
        %x = x-coord of tracking line, t = current time
        %c = wave speed, w = pulse width (in time), L = string length
        
        x = L-c*frame+.5*w*c;
        x = mod(x,2*L);
        if x > L
            x = 2*L - x;
        end

        line = xline(x);
        

        % Displacements of all n masses
        U_current = Vlist(frame,1:num_masses)';

        % Right boundary displacement
        Uf_current = Uf_func(tlist(frame));
        points(frame) = Uf_current;
        % Complete string:
        % fixed left endpoint + masses + moving right endpoint
        y_current = [0; U_current; Uf_current];
        % 
        % text = "t: " + frame + ", x = " + U_current + ", c = 1";
        % a = annotation("textbox",String=text)

        % Update the string
        set(string_plot, 'XData',xlist, 'YData',y_current);

        title(sprintf('Traveling Wave', 'Interpreter','latex'));
        drawnow;

        % Capture and save frame
        current_frame = getframe(fig1);
        writeVideo(writerObj,current_frame);
        delete(line)
    end
    close(writerObj);
end
