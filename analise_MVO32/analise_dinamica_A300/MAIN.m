clear all
close all
clc

global g
global aircraft

g = 9.80665;

aircraft = struct('S',260,'c',6.6,'b',44.8,...
	'm',130000,'Iyy',10.53e6,...
	'i_p_deg',2.17,'x_p',7.5,'z_p',2.65,...
	'Tmax',452000,'n_rho',0.8);
	
trim_par(1) = struct('V',77,'h',600,'gamma_deg',-3,...
	'thetadot_deg_s',0);
	
trim_par(2) = struct('V',131.5,'h',3000,'gamma_deg',0,...
	'thetadot_deg_s',0);
	
trim_par(3) = struct('V',264,'h',10000,'gamma_deg',0,...
	'thetadot_deg_s',0);
	
X_test = [trim_par(3).V
	2
	10
	5
	trim_par(3).h
	0];
	
U_test = [0.5
	-5
	-5];
	
Xdot_test = long_dynamics(0,X_test,U_test,3)
% -0.6966
% 8.7846
% 6.8756
% 10.000
% 13.8167
% 263.6382

options = optimset('Display','iter','TolX',1e-10,'TolFun',1e-10);

% Trimmed flight conditions

trim_output(3) = struct('X_eq',zeros(6,1),'U_eq',zeros(3,1),...
    'Y_eq',zeros(6,1));

for i_cond = 1:3
    x_eq_0 = zeros(4,1);
    x_eq = fsolve(@trim_function,x_eq_0,options,trim_par,i_cond);
    [~,X_eq,U_eq,Y_eq] = trim_function(x_eq,trim_par,i_cond);

    trim_output(i_cond).X_eq = X_eq;
    trim_output(i_cond).U_eq = U_eq;
    trim_output(i_cond).Y_eq = Y_eq;

    fprintf('\n---------A%d FLight Condition-------\n\n',i_cond)
    fprintf('    %-10s = %10.4f %-4s\n','gamma',trim_par(i_cond).gamma_deg,'deg');
    fprintf('    %-10s = %10.4f %-4s\n','theta_dot',trim_par(i_cond).thetadot_deg_s,'deg/s');
    fprintf('\n');
    fprintf('    %-10s = %10.2f %-4s\n','V',X_eq(1),'m/s');
    fprintf('    %-10s = %10.4f %-4s\n','alpha',X_eq(2),'deg');
    fprintf('    %-10s = %10.4f %-4s\n','q',X_eq(3),'deg/s');
    fprintf('    %-10s = %10.4f %-4s\n','theta',X_eq(4),'deg');
    fprintf('    %-10s = %10.1f %-4s\n','h',X_eq(5),'m');
    fprintf('\n');
    fprintf('    %-10s = %10.2f %-4s\n','throttle',U_eq(1)*100,'%');
    fprintf('    %-10s = %10.2f %-4s\n','Thrust',Y_eq(2),'N');
    fprintf('    %-10s = %10.4f %-4s\n','i_t',U_eq(2),'deg');
    fprintf('    %-10s = %10.4f %-4s\n','delta_e',U_eq(3),'deg');
    fprintf('\n');
    fprintf('    %-10s = %10.4f %-4s\n','Mach',Y_eq(3),'');
    fprintf('    %-10s = %10.4f %-4s\n','CD',Y_eq(4),'');
    fprintf('    %-10s = %10.4f %-4s\n','CL',Y_eq(5),'');
    fprintf('    %-10s = %10.4f %-4s\n','Cm',Y_eq(6),'');
end


% simulação da condição de equilíbrio

dt = 0.05;
t_f = 10;
T = 0:dt:t_f; % Time vector for simulation

i_cond = 1;
X0 = trim_output(i_cond).X_eq;
U0 = trim_output(i_cond).U_eq;
[X, YU] = ode4xy(@simula_eq,T,X0,U0,i_cond);

Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);

plot_long
plot_controls
plot_outputs
plot_path


% simulação da condição inicial de alpha perturbada
close all
dt = 0.05;
t_f = 10;
T = 0:dt:t_f; % Time vector for simulation

i_cond = 3;
X0 = trim_output(i_cond).X_eq;
X0(2) = X0(2) + 3;
U0 = trim_output(i_cond).U_eq;
[X, YU] = ode4xy(@simula_eq,T,X0,U0,i_cond);

Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);

plot_long
plot_controls
plot_outputs
plot_path


% simulação do doublet de profundor
close all
dt = 0.05;
t_f = 10;
T = 0:dt:t_f; % Time vector for simulation

i_cond = 3;
X0 = trim_output(i_cond).X_eq;
U0 = trim_output(i_cond).U_eq;
[X, YU] = ode4xy(@simula_doublet,T,X0,U0,i_cond);

Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);

plot_long
plot_controls
plot_outputs
plot_path

i_cond = 3;
X_eq = trim_output(i_cond).X_eq;
U_eq = trim_output(i_cond).U_eq;

% Exercício 05 - Linearização
step_val = 1e-5;
for j = 1:length(X_eq)
    dX = zeros(length(X_eq),1);
    dX(j) = step_val;
    Xdot_plus = long_dynamics(0,X_eq + dX,U_eq,i_cond);
    Xdot_minus = long_dynamics(0,X_eq - dX,U_eq,i_cond);
    A(:,j) = (Xdot_plus - Xdot_minus)/(2*step_val);
end

for j = 1:length(X_eq)
    dX = zeros(length(X_eq),1);
    dX(j) = step_val;
    Xdot_plus = long_dynamics(0,X_eq + dX,U_eq,i_cond);
    Xdot_minus = long_dynamics(0,X_eq - dX,U_eq,i_cond);
    A(:,j) = (Xdot_plus - Xdot_minus)/(2*step_val);
end
for j = 1:length(U_eq)
    dU = zeros(length(U_eq),1);
    dU(j) = step_val;
    Xdot_plus = long_dynamics(0,X_eq,U_eq + dU,i_cond);
    Xdot_minus = long_dynamics(0,X_eq,U_eq - dU,i_cond);
    B(:,j) = (Xdot_plus - Xdot_minus)/(2*step_val);
end
A = A(1:5, 1:5)
B
[autovetores, autovalores] = eig(A(1:5, 1:5))

% 2. Calcular os autovalores e os autovetores à direita (V)
[V, D] = eig(A);
lambda = diag(D); % Vetor com os autovalores (modos naturais)

% 3. Calcular os autovetores à esquerda (W)
% Como W = V^(-1), as linhas de W são os autovetores à esquerda
W = inv(V);

% 4. Matriz de Fatores de Participação (P)
% P(k,i) = V(k,i) * W(i,k)
% O produto elemento a elemento V .* (W.') calcula exatamente p_ki
P = V .* (W.');

% Magnitude dos fatores de participação (para lidar com autovalores complexos)
P_abs = abs(P);

% Percentual de participação por modo (normalizado pela soma das magnitudes)
P_perc = (P_abs ./ sum(P_abs, 1)) * 100;

% 5. Exibição dos Resultados no Console
n = size(A, 1);
fprintf('\n=======================================================\n');
fprintf('   ANÁLISE MODAL E VARIÁVEIS DE ESTADO DOMINANTES\n');
fprintf('=======================================================\n\n');

for i = 1:n
    if imag(lambda(i)) == 0
        fprintf('Modo %d: lambda = %.4f\n', i, real(lambda(i)));
    else
        fprintf('Modo %d: lambda = %.4f %+ .4fi\n', i, real(lambda(i)), imag(lambda(i)));
    end

    % Identificar o índice da variável com maior fator de participação
    [~, estado_dom] = max(P_abs(:, i));

    fprintf('  -> VARIÁVEL DOMINANTE: x_%d (Participação: %.1f%%)\n', ...
        estado_dom, P_perc(estado_dom, i));

    fprintf('  Detalhamento das participações no Modo %d:\n', i);
    for k = 1:n
        fprintf('    - Estado x_%d: |P_%d%d| = %.4f (%.1f%%)\n', ...
            k, k, i, P_abs(k, i), P_perc(k, i));
    end
    fprintf('-------------------------------------------------------\n');
end