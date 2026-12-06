clear all
close all
clc

global g
global aircraft

g = 9.80665;

aircraft = struct('S',260,'c',6.6,'b',44.8,...
    'm',130000,'Ixx',6.011e6,'Iyy',10.53e6,...
    'Izz',15.73e6,'Ixz',0.33e6, ...
    'i_p_deg',2.17,'x_p',7.5,'z_p',2.65,...
    'Tmax',452000,'n_rho',0.8);

psidot_deg_s_eq = 0;
	
trim_par(1) = struct('V',77,'h',600,'gamma_deg',-3,...
    'thetadot_deg_s',0,'psidot_deg_s',psidot_deg_s_eq);

trim_par(2) = struct('V',131.5,'h',3000,'gamma_deg',0,...
    'thetadot_deg_s',0,'psidot_deg_s',psidot_deg_s_eq);

trim_par(3) = struct('V',264,'h',10000,'gamma_deg',0,...
    'thetadot_deg_s',0,'psidot_deg_s',psidot_deg_s_eq);

% Test case:
X_test = [
    250
    2
    5
    5
    5000
    0
    2
    10
    10
    15
    10
    0
    ];
	
U_test = [
    0.5
    -5
    5
    5
    5
    ];

[Xdot_test,Y_test] = dynamics(0,X_test,U_test,3)
% Xdot_test =
%
%    -0.8153
%     0.9238
%    -7.5985
%     2.3193
%    11.6987
%   244.6043
%   -14.3637
%    11.3684
%   -30.5509
%   -10.3565
%    15.7001
%    50.3177

options = optimset('Display','iter','TolX',1e-10,'TolFun',1e-10);

% Trimmed flight conditions

trim_output(1:3) = struct('X_eq',zeros(12,1),'U_eq',zeros(5,1),...
   'Y_eq',zeros(9,1));

for i_cond = 1:3
    z_eq_0 = zeros(12,1);
    z_eq_0(1) = trim_par(i_cond).V;
    z_eq = fsolve(@trim_function_completo,z_eq_0,options,trim_par,i_cond);
    [~,X_eq,U_eq,Y_eq] = trim_function_completo(z_eq,trim_par,i_cond);

    trim_output(i_cond).X_eq = X_eq;
    trim_output(i_cond).U_eq = U_eq;
    trim_output(i_cond).Y_eq = Y_eq;

    fprintf('\n---------A%d FLight Condition-------\n\n',i_cond)
    fprintf('    %-10s = %10.4f %-4s\n','gamma',trim_par(i_cond).gamma_deg,'deg');
    fprintf('    %-10s = %10.4f %-4s\n','theta_dot',trim_par(i_cond).thetadot_deg_s,'deg/s');
    fprintf('    %-10s = %10.4f %-4s\n','psi_dot',trim_par(i_cond).psidot_deg_s,'deg/s');
    fprintf('\n');
    fprintf('    %-10s = %10.2f %-4s\n','V',X_eq(1),'m/s');
    fprintf('    %-10s = %10.4f %-4s\n','alpha',X_eq(2),'deg');
    fprintf('    %-10s = %10.4f %-4s\n','q',X_eq(3),'deg/s');
    fprintf('    %-10s = %10.4f %-4s\n','theta',X_eq(4),'deg');
    fprintf('    %-10s = %10.1f %-4s\n','h',X_eq(5),'m');
    fprintf('\n');
    fprintf('    %-10s = %10.4f %-4s\n','beta',X_eq(7),'deg');
    fprintf('    %-10s = %10.4f %-4s\n','phi',X_eq(8),'deg');
    fprintf('    %-10s = %10.4f %-4s\n','p',X_eq(9),'deg/s');
    fprintf('    %-10s = %10.4f %-4s\n','r',X_eq(10),'deg/s');
    fprintf('    %-10s = %10.4f %-4s\n','psi',X_eq(11),'deg');
    fprintf('\n');
    fprintf('    %-10s = %10.2f %-4s\n','throttle',U_eq(1)*100,'%');
    fprintf('    %-10s = %10.2f %-4s\n','Thrust',Y_eq(2),'N');
    fprintf('    %-10s = %10.4f %-4s\n','i_t',U_eq(2),'deg');
    fprintf('    %-10s = %10.4f %-4s\n','delta_e',U_eq(3),'deg');
    fprintf('    %-10s = %10.4f %-4s\n','delta_a',U_eq(4),'deg');
    fprintf('    %-10s = %10.4f %-4s\n','delta_r',U_eq(5),'deg');
    fprintf('\n');
    fprintf('    %-10s = %10.4f %-4s\n','Mach',Y_eq(3),'');
    fprintf('    %-10s = %10.4f %-4s\n','CD',Y_eq(4),'');
    fprintf('    %-10s = %10.4f %-4s\n','CL',Y_eq(5),'');
    fprintf('    %-10s = %10.4f %-4s\n','Cm',Y_eq(6),'');
    fprintf('    %-10s = %10.4f %-4s\n','CY',Y_eq(7),'');
    fprintf('    %-10s = %10.4f %-4s\n','Cl',Y_eq(8),'');
    fprintf('    %-10s = %10.4f %-4s\n','Cn',Y_eq(9),'');
end

% simulação da condição de equilíbrio

dt = 0.05;
t_f = 10;
T = 0:dt:t_f; % Time vector for simulation
 
i_cond = 1;
X0 = trim_output(i_cond).X_eq;
U0 = trim_output(i_cond).U_eq;
[X, YU] = ode4xy(@simula_eq_completo,T,X0,U0,i_cond);

Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);
 
plot_long
plot_latdir
plot_controls_completo
plot_outputs_completo
plot_path_completo


% Exercício 4 a)
lin_output(1:3) = struct('A',zeros(length(X_eq),length(X_eq)),...
    'B',zeros(length(X_eq),length(U_eq)),...
    'C',zeros(length(Y_eq),length(X_eq)),...
    'D',zeros(length(Y_eq),length(U_eq)));

for i_cond = 1:3
    X_eq = trim_output(i_cond).X_eq;
    U_eq = trim_output(i_cond).U_eq;
    Y_eq = trim_output(i_cond).Y_eq;
    
    step_val = 1e-5;
    for j = 1:length(X_eq)
        dX = zeros(length(X_eq),1);
        dX(j) = step_val;
        [Xdot_plus,Y_plus] = dynamics(0,X_eq + dX,U_eq,i_cond);
        [Xdot_minus,Y_minus] = dynamics(0,X_eq - dX,U_eq,i_cond);
        lin_output(i_cond).A(:,j) = (Xdot_plus - Xdot_minus)/(2*step_val);
        lin_output(i_cond).C(:,j) = (Y_plus - Y_minus)/(2*step_val);
    end
    for j = 1:length(U_eq)
        dU = zeros(length(U_eq),1);
        dU(j) = step_val;
        [Xdot_plus,Y_plus] = dynamics(0,X_eq,U_eq + dU,i_cond);
        [Xdot_minus,Y_minus] = dynamics(0,X_eq,U_eq - dU,i_cond);
        lin_output(i_cond).B(:,j) = (Xdot_plus - Xdot_minus)/(2*step_val);
        lin_output(i_cond).D(:,j) = (Y_plus - Y_minus)/(2*step_val);
    end
    
    % Exercício 4 b)

    A = lin_output(i_cond).A;
    damp(A);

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

    X_label = ["V","alpha","q","theta","h","x","beta","phi","p","r","psi","y"];

    for i = 1:n
        if imag(lambda(i)) == 0
            fprintf('Modo %d: lambda = %.4f\n', i, real(lambda(i)));
        else
            fprintf('Modo %d: lambda = %.4f %+ .4fi\n', i, real(lambda(i)), imag(lambda(i)));
        end

        % Identificar o índice da variável com maior fator de participação
        [~, estado_dom] = max(P_abs(:, i));

        fprintf('  -> VARIÁVEL DOMINANTE: x_%d (%s) (Participação: %.1f%%)\n', ...
            estado_dom, X_label(estado_dom), P_perc(estado_dom, i));

        fprintf('  Detalhamento das participações no Modo %d:\n', i);
        for k = 1:n
            fprintf('    - Estado x_%d (%s): |P_%d%d| = %.4f (%.1f%%)\n', ...
                k,X_label(k), k, i, P_abs(k, i), P_perc(k, i));
        end
        fprintf('-------------------------------------------------------\n');
    end
end

% Exercício 5
% simulação da condição inicial de beta perturbada
close all
dt = 0.05;
t_f = 20;
T = 0:dt:t_f; % Time vector for simulation

i_cond = 3;
X0 = trim_output(i_cond).X_eq;
X0(7) = X0(7) + 2;
U0 = trim_output(i_cond).U_eq;
[X,YU] = ode4xy(@simula_eq_completo,T,X0,U0,i_cond);

Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);

plot_long
plot_latdir
plot_controls_completo
plot_outputs_completo
plot_path_completo

% Exercício 6
% simulação da condição inicial de phi perturbada
close all
dt = 0.05;
t_f = 500;
T = 0:dt:t_f; % Time vector for simulation

i_cond = 3;
X0 = trim_output(i_cond).X_eq;
X0(8) = X0(8) + 20;
U0 = trim_output(i_cond).U_eq;
[X,YU] = ode4xy(@simula_eq_completo,T,X0,U0,i_cond);

Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);

plot_long
plot_latdir
plot_controls_completo
plot_outputs_completo
plot_path_completo

% Exercício 8
% simulação do doublet de leme
close all
dt = 0.05;
t_f = 30;
T = 0:dt:t_f; % Time vector for simulation

i_cond = 3;
X0 = trim_output(i_cond).X_eq;
U0 = trim_output(i_cond).U_eq;
[X,YU] = ode4xy(@simula_doublet_leme,T,X0,U0,i_cond);

Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);

plot_long
plot_latdir
plot_controls_completo
plot_outputs_completo
plot_path_completo


%% Aula Prática 3

% Exercício 1a)
i_cond = 3;
A = lin_output(i_cond).A;
B = lin_output(i_cond).B;

A_sp = A([2 3],[2 3]);
B_sp = B([2 3],3);
C_sp_alpha = [1 0];
D_sp_alpha = [0];

damp(A)
damp(A_sp)

ss_sp_alpha_delta_e = ss(A_sp,B_sp,C_sp_alpha,D_sp_alpha);
tf_sp_alpha_delta_e = tf(ss_sp_alpha_delta_e)

C_sp_q = [0 1];
D_sp_q = [0];
ss_sp_q_delta_e = ss(A_sp,B_sp,C_sp_q,D_sp_q);
tf_sp_q_delta_e = tf(ss_sp_q_delta_e)


% Exercício 1b)
k_alpha = -logspace(-2,1,1000);
figure
rlocus(tf_sp_alpha_delta_e,k_alpha)


% Exercício 1c)
k_q = -logspace(-3,0,1000);
figure
rlocus(tf_sp_q_delta_e,k_q)


% Exercício 1d)
k_alpha = -2.24;

fig_handle = OHara_plot;
[wn_sp_ol,zeta_sp_ol] = damp(A_sp);
plot(zeta_sp_ol,wn_sp_ol,'kx','MarkerSize',8,'LineWidth',2)

A_sp_cl_alpha = A_sp - B_sp*k_alpha*C_sp_alpha;
[wn_sp_cl_alpha,zeta_sp_cl_alpha] = damp(A_sp_cl_alpha);
plot(zeta_sp_cl_alpha,wn_sp_cl_alpha,'rx','MarkerSize',8,'LineWidth',2)

ss_sp_q_delta_e = ss(A_sp_cl_alpha,B_sp,C_sp_q,D_sp_q);
tf_sp_q_delta_e = tf(ss_sp_q_delta_e);
k_q = -logspace(-3,1,1000);
figure
rlocus(tf_sp_q_delta_e,k_q) % root locus variando q com a realimentação de alpha
k_q = -1.33;

A_sp_cl = A_sp_cl_alpha - B_sp*k_q*C_sp_q;
[wn_sp_cl,zeta_sp_cl] = damp(A_sp_cl);
set(0,'CurrentFigure',fig_handle)
plot(zeta_sp_cl,wn_sp_cl,'bx','MarkerSize',8,'LineWidth',2)

A_sp_cl_2 = A_sp - B_sp*[k_alpha k_q]*[C_sp_alpha; C_sp_q];
[wn_sp_cl_2,zeta_sp_cl_2] = damp(A_sp_cl_2);
set(0,'CurrentFigure',fig_handle)
plot(zeta_sp_cl_2,wn_sp_cl_2,'bo','MarkerSize',8,'LineWidth',2)


% Exercício 1e)
K = [k_alpha k_q];
C_state = eye(size(A,1));
C_alpha = C_state(2,:);
C_q = C_state(3,:);
C = [C_alpha;C_q];
A_cl = A - B(:,3)*K*C;
damp(A_cl)
damp(A_sp_cl)


% Exercício 1f)
% y = [Dalpha,q,delta_e_SAS,delta_e_piloto,delta_e_SAS+delta_e_piloto]
C_sim = [
    C_alpha
    C_q
    -K*C % delta_e_SAS
    zeros(1,size(A,2)) % delta_e_piloto
    -K*C
    ];
D_sim = [
    zeros(1,size(B,2))
    zeros(1,size(B,2))
    zeros(1,size(B,2))
    0 0 1 0 0
    0 0 1 0 0
    ];
ss_sim_cl = ss(A_cl,B,C_sim,D_sim);
dt = 0.01;
t_f = 15;
T = 0:dt:t_f; % Time vector for simulation
X0 = trim_output(i_cond).X_eq;
X0(2) = X0(2) + 1;
[y_cl,t_cl,x_cl] = initial(ss_sim_cl,X0,T);


K_alpha = [k_alpha 0];
A_cl_alpha = A - B(:,3)*K_alpha*C;
C_sim_alpha = [
    C_alpha
    C_q
    -K_alpha*C % delta_e_SAS
    zeros(1,size(A,2)) % delta_e_piloto
    -K_alpha*C
    ];
ss_sim_cl_alpha = ss(A_cl_alpha,B,C_sim_alpha,D_sim);
[y_cl_alpha,t_cl_alpha,x_cl_alpha] = initial(ss_sim_cl_alpha,X0,T);

K_q = [0 k_q];
A_cl_q = A - B(:,3)*K_q*C;
C_sim_q = [
    C_alpha
    C_q
    -K_q*C % delta_e_SAS
    zeros(1,size(A,2)) % delta_e_piloto
    -K_q*C
    ];
ss_sim_cl_q = ss(A_cl_q,B,C_sim_q,D_sim);
[y_cl_q,t_cl_q,x_cl_q] = initial(ss_sim_cl_q,X0,T);


C_sim_ol = [
    C_alpha
    C_q
    zeros(1,size(A,2))
    zeros(1,size(A,2))
    zeros(1,size(A,2))
];
ss_sim_ol = ss(A,B,C_sim_ol,D_sim);
[y_ol,t_ol,x_ol] = initial(ss_sim_ol,X0,T);

figure
subplot(3,1,1)
plot(t_ol,y_ol(:,1),t_cl_alpha,y_cl_alpha(:,1),t_cl_q,y_cl_q(:,1),t_cl,y_cl(:,1))
xlabel('t [s]')
ylabel('\Delta\alpha [deg]')

subplot(3,1,2)
plot(t_ol,y_ol(:,2),t_cl_alpha,y_cl_alpha(:,2),t_cl_q,y_cl_q(:,2),t_cl,y_cl(:,2))
xlabel('t [s]')
ylabel('q [deg/s]')

subplot(3,1,3)
plot(t_ol,y_ol(:,5),t_cl_alpha,y_cl_alpha(:,5),t_cl_q,y_cl_q(:,5),t_cl,y_cl(:,5))
xlabel('t [s]')
ylabel('\Delta\delta_e [deg]')
legend('ol','k_\alpha', 'k_q', 'k_\alpha k_q')


% Exercício 1g)
% y = [Dalpha,q,delta_e_SAS,delta_e_piloto,delta_e_SAS+delta_e_piloto]

X0 = trim_output(i_cond).X_eq;
X0(3) = X0(3) + 1;
[y_cl,t_cl,x_cl] = initial(ss_sim_cl,X0,T);
[y_cl_alpha,t_cl_alpha,x_cl_alpha] = initial(ss_sim_cl_alpha,X0,T);
[y_cl_q,t_cl_q,x_cl_q] = initial(ss_sim_cl_q,X0,T);
[y_ol,t_ol,x_ol] = initial(ss_sim_ol,X0,T);

figure
subplot(3,1,1)
plot(t_ol,y_ol(:,1),t_cl_alpha,y_cl_alpha(:,1),t_cl_q,y_cl_q(:,1),t_cl,y_cl(:,1))
xlabel('t [s]')
ylabel('\Delta\alpha [deg]')

subplot(3,1,2)
plot(t_ol,y_ol(:,2),t_cl_alpha,y_cl_alpha(:,2),t_cl_q,y_cl_q(:,2),t_cl,y_cl(:,2))
xlabel('t [s]')
ylabel('q [deg/s]')

subplot(3,1,3)
plot(t_ol,y_ol(:,5),t_cl_alpha,y_cl_alpha(:,5),t_cl_q,y_cl_q(:,5),t_cl,y_cl(:,5))
xlabel('t [s]')
ylabel('\Delta\delta_e [deg]')
legend('ol','k_\alpha', 'k_q', 'k_\alpha k_q')

close all

% Exercício 2a)
X0 = trim_output(i_cond).X_eq;
X0(2) = X0(2) + 2;
U0 = trim_output(i_cond).U_eq;
[X,YU] = ode4xy(@simula_eq_completo, T, X0, U0, i_cond);
Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);

plot_long_hold
plot_latdir_hold
plot_controls_completo_hold
plot_outputs_completo_hold
plot_path_completo_hold

Xe = trim_output(i_cond).X_eq;
alphae = Xe(2);
[X,YU] = ode4xy(@simula_eq_completo_cl, T, X0, U0, i_cond, k_alpha, k_q, alphae);
Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);

plot_long_hold
plot_latdir_hold
plot_controls_completo_hold
plot_outputs_completo_hold
plot_path_completo_hold

close all

% Exercício 2b)
X0 = trim_output(i_cond).X_eq;
U0 = trim_output(i_cond).U_eq;
[X,YU] = ode4xy(@simula_eq_completo_ol_doublet, T, X0, U0, i_cond);
Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);

plot_long_hold
plot_latdir_hold
plot_controls_completo_hold
plot_outputs_completo_hold
plot_path_completo_hold

Xe = trim_output(i_cond).X_eq;
alphae = Xe(2);
[X,YU] = ode4xy(@simula_eq_completo_cl_doublet, T, X0, U0, i_cond, k_alpha, k_q, alphae);
Y = YU(:,1:length(trim_output(i_cond).Y_eq));
U = YU(:,length(trim_output(i_cond).Y_eq)+1:end);

plot_long_hold
plot_latdir_hold
plot_controls_completo_hold
plot_outputs_completo_hold
plot_path_completo_hold

close all


% Exercício 3

dt = 0.010;
t_f = 15;
T = 0:dt:t_f; % Time vector for simulation

i_cond = 3;
X0 = trim_output(i_cond).X_eq;
X0(2) = X0(2) + 2;
U0 = trim_output(i_cond).U_eq;

t_vec = T';
modelname = 'A300_OL';
load_system(modelname);
U_pilot = repmat(U0.',length(T),1);
simout = sim(modelname,'StopTime',sprintf('%8.4f',t_f),'FixedStep',sprintf('%8.4f',dt));
T = simout.tout;
X = simout.xout;
U = simout.logsout.get('U').Values.Data;
XY = simout.logsout.get('XY').Values.Data;
Y = XY(:,length(X0)+1:end);

plot_long_hold
plot_latdir_hold
plot_controls_completo_hold
plot_outputs_completo_hold
plot_path_completo_hold

modelname = 'A300_CL';
load_system(modelname);
U_pilot = repmat(U0.',length(T),1);
simout = sim(modelname,'StopTime',sprintf('%8.4f',t_f),'FixedStep',sprintf('%8.4f',dt));
T = simout.tout;
X = simout.xout;
U = simout.logsout.get('U').Values.Data;
XY = simout.logsout.get('XY').Values.Data;
Y = XY(:,length(X0)+1:end);

plot_long_hold
plot_latdir_hold
plot_controls_completo_hold
plot_outputs_completo_hold
plot_path_completo_hold