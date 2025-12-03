%% Parámetros de Simulación
T_final  = 10;
dt       = 1e-3;
tspan    = 0:dt:T_final;

%% Input Circular
R_amp    = 0.1;
f_rot    = 2.333;
w_rot    = 2*pi*f_rot;
t_ramp   = 0.5;
ramp     = @(t) 0.5 * (tanh(4*(t - t_ramp)) + 1);
get_input_vel = @(t) (t > 0) * [
    -R_amp*w_rot*sin(w_rot*t)*ramp(t);
    -R_amp*w_rot*sin(w_rot*t)*ramp(t);
     R_amp*w_rot*cos(w_rot*t)*ramp(t);
     R_amp*w_rot*cos(w_rot*t)*ramp(t)
];

%% Matrices PHS
M  = (model.M + model.M')/2;
Ke = model.Ke;
Fx = model.Fx;
Bv = model.Bv;
b  = model.b;
if rcond(M) < 1e-12
    Minv = pinv(M);
else
    Minv = inv(M);
end
n_nodes = model.N_nodes;
dim_p   = size(M, 1);
dim_eps = size(Ke, 1);
damping_ratio = 0.001;
Rv = damping_ratio * eye(dim_p);

%% Integración Temporal
x0 = zeros(dim_p + dim_eps + dim_p, 1);
ode_fun = @(t, x) dyn_phs(t, x, Minv, Ke, Fx, Bv, b, Rv, get_input_vel, dim_p, dim_eps);
opts = odeset('RelTol', 1e-4, 'AbsTol', 1e-6);
[t_sim, x_sim] = ode15s(ode_fun, tspan, x0, opts);

%% Post-Procesamiento
p_res   = x_sim(:, 1:dim_p);
eps_res = x_sim(:, dim_p+1 : dim_p+dim_eps);
r_res   = x_sim(:, dim_p+dim_eps+1 : end);
if isfield(model, 'prop') && isfield(model.prop, 'dom')
    L_domain = model.prop.dom(2);
else
    L_domain = 1.0;
end
x_coords = linspace(0, L_domain, n_nodes);

%% Visualización 3D
figure('Color', 'w');
ax = axes;
hStr = plot3(ax, x_coords, zeros(1,n_nodes), zeros(1,n_nodes), 'b.-', 'LineWidth', 1.4);
hold on; grid on; axis equal;
xlim([0 L_domain]); ylim([-0.2 0.2]); zlim([-0.2 0.2]);
xlabel('X'); ylabel('Y'); zlabel('Z');
view(35,25);
th = 0:0.1:2*pi;
plot3(repmat(L_domain,1,length(th)), R_amp*cos(th), R_amp*sin(th), 'k--');

%% Animación 
stride = 5;
get_boundary_pos = @(t) R_amp * ramp(t) * [cos(w_rot*t); sin(w_rot*t)]; 

for k = 1:stride:length(t_sim)
    t_curr = t_sim(k);
    
    % 1. Extraer estado calculado (nodos internos se mueven bien)
    r_k = r_res(k,:);
    y_k = r_k(1:dim_p/2);     % y_k = r_k(1:2:end);
    z_k = r_k(dim_p/2+1:end); % z_k = r_k(2:2:end);
    
    % 2. CALCULAR POSICIÓN DEL INPUT
    pos_input = get_boundary_pos(t_curr);
    y_target  = pos_input(1); % Coseno (para input v_y ~ Seno)
    z_target  = pos_input(2); % Seno   (para input v_z ~ Coseno)
    
    % 3. FORZAR LOS EXTREMOS (Visualización)
    % Asignamos la posición real a los nodos 1 y N
    y_k(1) = y_target;  y_k(end) = y_target; 
    z_k(1) = z_target;  z_k(end) = z_target;
    
    % Actualizar gráfica
    set(hStr, 'YData', y_k, 'ZData', z_k);
    
    % Mover también el "fantasma" (círculo guía) al final de la cuerda para referencia
    % (Opcional: esto solo mueve el círculo negro para que viaje con la onda si quisieras)
    
    title(ax, sprintf('t = %.3f s', t_curr));
    drawnow limitrate;
    
    if k < length(t_sim) - stride
        dt_real = t_sim(k+stride) - t_sim(k);
        pause(dt_real * 0.5);
    end
end

OL_plots(t_sim, x_sim, model);

%% Función Dinámica PHS
function dx = dyn_phs(t, x, Minv, Ke, Fx, Bv, b, Rv, u_fun, np, ne)
    p   = x(1:np);
    eps = x(np+1 : np+ne);
    v   = Minv * p;
    sig = Ke * eps;
    u   = u_fun(t);
    dp   = -Fx' * sig + b - Rv * v;
    deps = Fx * v + Bv * u;
    dr   = v;
    dx = [dp; deps; dr];
end