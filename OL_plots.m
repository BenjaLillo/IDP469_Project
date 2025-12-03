function OL_plots(t, x_hist, model, ~)
% PLOTS_PAPER Generates analysis plots for PHS-FEM string simulation.
%
% Args:
%   t: Time vector
%   x_hist: Historical states matrix (Time x States)
%   model: Structure containing matrices (M, Ke, etc.) and parameters
%   meshFEM: (Optional) Mesh, can be ignored if model has node info.

    %% 0. Data Pre-processing
    fprintf('Processing data for plots...\n');
    
    % Dimensions
    [Nt, ~] = size(x_hist);
    np = size(model.M, 1);  % Momentum dimension
    ne = size(model.Ke, 1); % Strain dimension
    n_nodes = model.N_nodes;
    
    % Extract sub-states (Transposed to operate as columns per time step)
    p_hist = x_hist(:, 1:np)';
    eps_hist = x_hist(:, np+1:np+ne)';
    r_hist = x_hist(:, np+ne+1:end)';
    
    % Calculate Velocities (v = Minv * p)
    M = (model.M + model.M')/2;
    if rcond(M) < 1e-12, Minv = pinv(M); else, Minv = inv(M); end
    v_hist = Minv * p_hist;
    
    % Separate Y and Z components (Assuming order [y1..yN, z1..zN])
    idx_split = np / 2; 
    
    % Positions
    r_y = r_hist(1:idx_split, :);
    r_z = r_hist(idx_split+1:end, :);
    
    % Coordinate space X
    L = 1.0; 
    if isfield(model, 'prop') && isfield(model.prop, 'dom')
        L = model.prop.dom(2); 
    end
    x_dom = linspace(0, L, n_nodes);

    %% FIGURE 1: Energy Analysis (Hamiltonian)
    H_kin = zeros(1, Nt);
    H_pot = zeros(1, Nt);
    
    % Vectorized or loop calculation
    for k = 1:Nt
        pk = p_hist(:, k);
        epsk = eps_hist(:, k);
        H_kin(k) = 0.5 * pk' * (Minv * pk);
        H_pot(k) = 0.5 * epsk' * (model.Ke * epsk);
    end
    H_tot = H_kin + H_pot;

    figure('Name', 'Energy Analysis', 'Color', 'w', 'Position', [100 100 800 500]);
    tiledlayout(2,1, 'Padding', 'compact', 'TileSpacing', 'compact');
    
    nexttile;
    plot(t, H_tot, 'k-', 'LineWidth', 1.5); hold on;
    plot(t, H_kin, 'b--', 'LineWidth', 1.0);
    plot(t, H_pot, 'r--', 'LineWidth', 1.0);
    grid on; legend('H_{Total}', 'H_{Kinetic}', 'H_{Potential}', 'Location', 'best');
    ylabel('Energy [J]');
    title('\bf Hamiltonian Evolution');
    set(gca, 'FontSize', 10);
    
    nexttile;
    % Zoom to see dissipation/conservation details
    plot(t, H_tot, 'k-', 'LineWidth', 1.2);
    grid on; xlabel('Time [s]'); ylabel('H_{Total} [J]');
    title('Total Energy Detail (Conservation/Dissipation)');
    set(gca, 'FontSize', 10);

    %% FIGURE 2: Spatiotemporal Evolution (Waterfall/Surf)
    % Visualizes displacement magnitude sqrt(y^2 + z^2) over time
    r_mag = sqrt(r_y.^2 + r_z.^2);
    
    figure('Name', 'Spatiotemporal Evolution', 'Color', 'w');
    % Downsample for plotting if too dense
    ds_t = max(1, floor(Nt/200)); 
    [X_mesh, T_mesh] = meshgrid(x_dom, t(1:ds_t:end));
    
    surf(X_mesh, T_mesh, r_mag(:, 1:ds_t:end)', 'EdgeColor', 'none');
    view(0, 90); % Top view (Heatmap)
    colormap('turbo'); colorbar;
    xlabel('String Position (x) [m]');
    ylabel('Time [s]');
    title('\bf Displacement Magnitude |r(x,t)|');
    axis tight;
    
    %% FIGURE 3: Nodal Trajectories (Y-Z Plane)
    % Shows specific node movement in the transverse plane
    
    % Nodes of interest: 25%, 50%, 75%, 100% of length
    idx_interest = floor(n_nodes * [0.25, 0.50, 0.75, 1.0]);
    idx_interest(idx_interest < 1) = 1; 
    
    figure('Name', 'Nodal Trajectories', 'Color', 'w', 'Position', [150 150 700 600]);
    colors = lines(length(idx_interest));
    
    for i = 1:length(idx_interest)
        node = idx_interest(i);
        plot(r_y(node, :), r_z(node, :), '-', 'Color', colors(i,:), 'LineWidth', 1.2);
        hold on;
        % Mark the end position
        plot(r_y(node, end), r_z(node, end), 'o', 'MarkerFaceColor', colors(i,:), 'MarkerSize', 6);
    end
    grid on; axis equal;
    xlabel('Y Displacement [m]');
    ylabel('Z Displacement [m]');
    title('\bf Trajectories in Transverse Plane (Y-Z)');
    legend(arrayfun(@(x) sprintf('x = %.2f L', x/n_nodes), idx_interest, 'UniformOutput', false));
    
    %% FIGURE 4: 3D Snapshots
    % Shows the string shape at various time instants
    figure('Name', '3D Snapshots', 'Color', 'w');
    
    % Choose 6 time instants
    times_idx = floor(linspace(1, Nt, 6));
    cmap = parula(6);
    
    ax3 = axes;
    hold on; grid on; axis equal;
    
    for i = 1:length(times_idx)
        k = times_idx(i);
        plot3(x_dom, r_y(:, k), r_z(:, k), '.-', ...
            'Color', cmap(i,:), 'LineWidth', 1.5, ...
            'DisplayName', sprintf('t = %.1f s', t(k)));
    end
    
    view(35, 30);
    xlabel('X Axis (Length) [m]'); ylabel('Y Axis [m]'); zlabel('Z Axis [m]');
    title('\bf String Profile at Different Instants');
    legend('show', 'Location', 'northeastoutside');
    
    fprintf('Plots generated successfully.\n');
end