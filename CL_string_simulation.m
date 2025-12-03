%% string_simulation_CL.m
% Closed-Loop Simulation: Tracking + Controlled Stop
clc; close all; clear all; format shortg;

% Cargar Modelo
run('string_model.m'); 

%% 1. Parámetros de Control
Kp_val = 5;    % Ganancia Proporcional (Reduce un poco para menos pelea)
Ki_val = 15;    % Ganancia Integral

%% 2. Referencia con Fase de STOP
R_amp    = 0.1;
f_rot    = 3; 
w_rot    = 2*pi*f_rot;

% Tiempos
t_start = 0.5;  % Inicio suave
t_stop  = 5.0;  % Inicio del frenado (Regulación)
T_final = 8.0;  % Fin simulación

% Rampa de entrada (tanh) y Rampa de salida (tanh invertida)
ramp_in  = @(t) 0.5 * (tanh(4*(t - t_start)) + 1);
ramp_out = @(t) 0.5 * (tanh(4*(t_stop - t)) + 1); % Se va a 0 después de t_stop

% Referencia combinada: Sube -> Mantiene -> Baja a Cero
get_v_star = @(t) ramp_in(t) * ramp_out(t) * [
    -R_amp*w_rot*sin(w_rot*t);
    -R_amp*w_rot*sin(w_rot*t);
     R_amp*w_rot*cos(w_rot*t);
     R_amp*w_rot*cos(w_rot*t)
];

%% 3. Matrices PHS
M_mat  = (model.M + model.M')/2;
Ke_mat = model.Ke;
Fx_mat = model.Fx;
Bv_mat = model.Bv;
b_vec  = model.b;

if rcond(M_mat) < 1e-12, Minv = pinv(M_mat); else, Minv = inv(M_mat); end

dim_p   = size(M_mat, 1);
dim_eps = size(Ke_mat, 1);
dim_r   = dim_p;
dim_xi  = size(Bv_mat, 2);

Kp_mat = Kp_val * eye(dim_xi);
Ki_mat = Ki_val * eye(dim_xi);
Rv     = 0.005 * eye(dim_p); % Un mínimo de disipación natural ayuda numéricamente

%% 4. Integración
dt = 1e-3;
tspan = 0:dt:T_final;
x0 = zeros(dim_p + dim_eps + dim_r + dim_xi, 1);

opts = odeset('RelTol', 1e-4, 'AbsTol', 1e-6);
ode_wrapper = @(t, x) dyn_phs_closed_loop(t, x, Minv, Ke_mat, Fx_mat, Bv_mat, b_vec, Rv, get_v_star, Kp_mat, Ki_mat, dim_p, dim_eps, dim_r);

fprintf('Simulando Tracking + Frenado...\n');
[t_sim, x_sim] = ode15s(ode_wrapper, tspan, x0, opts);

%% 5. Procesamiento
p_res  = x_sim(:, 1:dim_p);
eps_res = x_sim(:, dim_p+1 : dim_p+dim_eps);
xi_res = x_sim(:, dim_p+dim_eps+dim_r+1 : end);

n_steps = length(t_sim);
y_out = zeros(n_steps, dim_xi);
v_ref = zeros(n_steps, dim_xi);
u_ctrl = zeros(n_steps, dim_xi);

for k = 1:n_steps
    % Reconstruir señales
    e_e = Ke_mat * eps_res(k,:)';
    y_k = Bv_mat' * e_e; % Salida PHS (Fuerza Generalizada)
    
    v_star_k = get_v_star(t_sim(k));
    
    y_out(k,:) = y_k';
    v_ref(k,:) = v_star_k';
    u_ctrl(k,:) = (v_star_k - Kp_mat*y_k - Ki_mat*xi_res(k,:)')';
end

%% 6. Gráficos para el Paper

error_signal = v_ref(:,1) - u_ctrl(:,1); 

figure('Color','w', 'Position', [100 100 700 600]); % Figura más alta para acomodar subplots

% --- Subplot 1: Tracking & Regulation ---
subplot(2,1,1);
plot(t_sim, v_ref(:,1), 'k--', 'LineWidth', 1.5); hold on;
plot(t_sim, u_ctrl(:,1), 'b-', 'LineWidth', 1.2); 
xline(t_stop, 'r:', 'LineWidth', 1.2);
% Texto indicativo (opcional)
text(t_stop+0.2, max(v_ref(:,1))*0.8, 'Stop Command', 'Color', 'r', 'FontSize', 10);

grid on;
legend('Reference $v^*(t)$', 'Control Input $u(t)$', 'Interpreter', 'latex', 'Location', 'Best');
ylabel('Velocity [m/s]', 'Interpreter', 'latex');
title('Closed-Loop Response: Tracking \& Regulation', 'Interpreter', 'latex');
xlim([0 T_final]);

% --- Subplot 2: Error Convergence ---
subplot(2,1,2);
plot(t_sim, error_signal, 'r-', 'LineWidth', 1.5);
xline(t_stop, 'k:', 'LineWidth', 1.2);

grid on;
xlabel('Time [s]', 'Interpreter', 'latex');
ylabel('Error $\tilde{y}$ [m/s]', 'Interpreter', 'latex');
title('Tracking Error Convergence', 'Interpreter', 'latex');
subtitle('Oscillation during tracking (Impedance) $\rightarrow$ Zero convergence in regulation', 'Interpreter', 'latex');
xlim([0 T_final]);

% Guardar gráfico (Opcional)
% print('closed_loop_results','-djpeg','-r300');
%% Función Dinámica
function dx = dyn_phs_closed_loop(t, x, Minv, Ke, Fx, Bv, b, Rv, get_v_star, Kp, Ki, np, ne, nr)
    p   = x(1:np);
    eps = x(np+1 : np+ne);
    xi  = x(np+ne+nr+1 : end);
    
    v   = Minv * p;
    sig = Ke * eps;
    y_plant = Bv' * sig; 
    v_star = get_v_star(t);
    
    u_control = v_star - Kp * y_plant - Ki * xi;
    
    dp   = -Fx' * sig + b - Rv * v; 
    deps = Fx * v + Bv * u_control; 
    dr   = v;
    dxi  = y_plant; 
    
    dx = [dp; deps; dr; dxi];
end