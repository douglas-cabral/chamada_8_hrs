%% MAIN_NJ0502  Dinamica de voo da NJ-0502 (secao 2.5 do exame final)
% Trimagem, linearizacao, modos dinamicos, niveis de qualidade de voo
% (MIL-F-8785C, classe III, categoria B) e simulacoes nao lineares em malha
% aberta. Base: simulador do A300 do MVO-32 (../analise_dinamica_A300),
% com dynamics.m, cargas e trimagem sem alteracao. Os dados da NJ-0502 vem
% de dados_nj0502.m (gerado por gera_dados_nj0502.py a partir da Secao 3 do
% Lab 04: cruzeiro, M 0,85, 35 000 ft, CG traseiro).
%
% Rodar de dentro desta pasta:  matlab -batch "MAIN_NJ0502"
% Saidas em resultados/: log, modos.csv, tab_modos.tex, figuras .png

clear all; close all; clc  %#ok<CLALL>
global g aircraft
g = 9.80665;
RODA_SIMULACOES = true;

OUT = fullfile(pwd,'resultados');
if ~exist(OUT,'dir'), mkdir(OUT); end
if exist(fullfile(OUT,'log_MAIN_NJ0502.txt'),'file')
    delete(fullfile(OUT,'log_MAIN_NJ0502.txt'));
end
diary(fullfile(OUT,'log_MAIN_NJ0502.txt'));
set(0,'DefaultFigureVisible','off');

[aircraft, trim_par, ~, cond] = dados_nj0502();
i_cond = 1;

%% Trimagem (voo reto e nivelado; profundor em zero, trimagem pelo i_t)
options = optimset('Display','off','TolX',1e-10,'TolFun',1e-10);
z_eq_0 = zeros(12,1);
z_eq_0(1) = trim_par(i_cond).V;
[z_eq,~,exitflag] = fsolve(@trim_function_completo,z_eq_0,options,trim_par,i_cond);
[f_eq,X_eq,U_eq,Y_eq] = trim_function_completo(z_eq,trim_par,i_cond);

fprintf('\n=== NJ-0502: %s (M %.2f, h %.0f m, C_L %.3f) ===\n', ...
    cond(i_cond).nome, cond(i_cond).Mach, trim_par(i_cond).h, cond(i_cond).CL);
fprintf('fsolve exitflag = %d, max|f| = %.2e\n', exitflag, max(abs(f_eq)));
fprintf('  V = %.2f m/s, alpha = %.4f deg, theta = %.4f deg\n', X_eq(1), X_eq(2), X_eq(4));
fprintf('  throttle = %.2f %%, T = %.0f N, i_t = %.4f deg (AVL: %.4f)\n', ...
    100*U_eq(1), Y_eq(2), U_eq(2), cond(i_cond).it_avl_deg);
fprintf('  delta_e = %.4f, delta_a = %.4f, delta_r = %.4f deg\n', U_eq(3), U_eq(4), U_eq(5));
fprintf('  Mach = %.4f, CL = %.4f, CD = %.5f, Cm = %.2e\n', Y_eq(3), Y_eq(5), Y_eq(4), Y_eq(6));

%% Linearizacao e modos
[A,B,C,D] = lineariza(X_eq,U_eq,i_cond);
save(fullfile(OUT,'linearizacao.mat'),'A','B','C','D','X_eq','U_eq','Y_eq');

% (equivalente ao damp(A), que exige o Control System Toolbox)
lam = eig(A);
[~,k] = sort(abs(lam)); lam = lam(k);
fprintf('\nAutovalores da dinamica completa:\n');
fprintf('%22s %10s %10s\n','lambda','wn','zeta');
for k = 1:numel(lam)
    if abs(lam(k)) > 0, zz = -real(lam(k))/abs(lam(k)); else, zz = NaN; end
    fprintf('%+10.5f %+10.5fi %10.5f %10.4f\n', real(lam(k)), imag(lam(k)), abs(lam(k)), zz);
end

rho = ISA(trim_par(i_cond).h);
qbar = 0.5*rho*X_eq(1)^2;
[~,~,deriv] = dados_nj0502();
n_alpha = deriv(i_cond).CL_alpha*qbar*aircraft.S/(aircraft.m*g);   % g/rad

modos = modos_nj0502(A);
fprintf('\n%-24s %-22s %8s %8s %9s %9s %7s  %s\n','modo','lambda','wn','zeta', ...
    'periodo','t1/2|T2','nivel','criterio');
fid = fopen(fullfile(OUT,'modos.csv'),'w');
fprintf(fid,'modo,re_lambda,im_lambda,wn_rad_s,zeta,periodo_s,tau_s,t_meia_s,t_dobro_s,nivel,criterio\n');
for k = 1:numel(modos)
    m = modos(k);
    [niv,crit] = niveis_mil8785c(m,n_alpha);
    modos(k).nivel = niv; modos(k).criterio = crit;
    if isinf(m.t_dobro), tt = m.t_meia; else, tt = -m.t_dobro; end
    fprintf('%-24s %+9.4f %+9.4fi %8.4f %8.4f %9.2f %9.2f %7s  %s\n', m.nome, ...
        real(m.lambda), imag(m.lambda), m.wn, m.zeta, m.periodo, tt, ...
        num2str(niv), crit);
    fprintf(fid,'%s,%.6f,%.6f,%.6f,%.6f,%.4f,%.4f,%.4f,%.4f,%s,"%s"\n', m.nome, ...
        real(m.lambda), imag(m.lambda), m.wn, m.zeta, m.periodo, m.tau, ...
        m.t_meia, m.t_dobro, num2str(niv), crit);
end
fclose(fid);
fprintf('(t1/2 > 0: tempo para meia amplitude; < 0: tempo para dobrar, em modulo)\n');
fprintf('n/alpha = %.2f g/rad\n', n_alpha);

if ~RODA_SIMULACOES
    diary off
    return
end
%% Tabela LaTeX dos modos
nomes_tex = containers.Map( ...
    {'periodo curto','fugoide','altura','rolamento','espiral','dutch roll', ...
     'direcional aperiodico','longitudinal oscilatorio','longitudinal aperiodico'}, ...
    {'Período curto','Fugoide','Modo de altura','Rolamento','Espiral','\textit{Dutch roll}', ...
     'Direcional aperiódico','Longitudinal oscilatório','Longitudinal aperiódico'});
fid = fopen(fullfile(OUT,'tab_modos.tex'),'w','n','UTF-8');
fprintf(fid,'%% Gerado por MAIN_NJ0502.m (analise_MVO32/analise_dinamica_NJ0502)\n');
% (texto LaTeX passado como argumento '%s', para o fprintf nao interpretar
% as barras invertidas)
fprintf(fid,'%s\n','\begin{tabular}{lrrrrrc}','\toprule');
fprintf(fid,'%s\n',['Modo & $\lambda$ [1/s] & $\omega_n$ [rad/s] & $\zeta$ & $T$ [s] & ' ...
    '$t_{1/2}$ ou $T_2$ [s] & Nível \\'],'\midrule');
for k = 1:numel(modos)
    m = modos(k);
    if abs(imag(m.lambda)) > 1e-9
        sl = sprintf('$%.4f \\pm %.4fi$', real(m.lambda), abs(imag(m.lambda)));
        sT = sprintf('%.1f', m.periodo);
        sz = sprintf('%.3f', m.zeta);
    else
        sl = sprintf('$%+.4f$', real(m.lambda));
        sT = '---';
        sz = '---';
    end
    if isinf(m.t_dobro)
        st = sprintf('$t_{1/2} = %.2f$', m.t_meia);
    else
        st = sprintf('$T_2 = %.2f$', m.t_dobro);
    end
    if isnan(m.nivel), sn = '---';
    elseif m.nivel == 4, sn = 'não atende';
    else, sn = sprintf('%d', m.nivel); end
    linha = sprintf('%s & %s & %.4f & %s & %s & %s & %s \\\\', nomes_tex(m.nome), ...
        sl, m.wn, sz, sT, st, sn);
    fprintf(fid,'%s\n',strrep(linha,'.','{,}'));   % virgula decimal
end
fprintf(fid,'%s\n','\bottomrule','\end{tabular}');
fclose(fid);

%% Simulacoes nao lineares em malha aberta
X_eq = X_eq(:); U_eq = U_eq(:);
ny = numel(Y_eq);
gr = char(176);
sims = struct('nome',{},'T',{},'X',{},'U',{},'Y',{},'t_lim',{},'motivo',{});

% (1) equilibrio: o trim tem de se manter
[T,X,YU,tl,mt] = simula_ate_limite(@simula_eq_completo,0:0.05:100,X_eq,U_eq,i_cond);
sims(end+1) = struct('nome','equilibrio','T',T,'X',X,'U',YU(:,ny+1:end), ...
    'Y',YU(:,1:ny),'t_lim',tl,'motivo',mt);
figura_resposta(T,X,YU(:,ny+1:end),'eq','Equilíbrio (sem perturbação)', ...
    fullfile(OUT,'sim_equilibrio.png'),tl,mt);

% (2) doublet de profundor +-1 deg (1-3 s e 3-5 s): periodo curto e fugoide
[T,X,YU,tl,mt] = simula_ate_limite(@simula_doublet_profundor,0:0.05:600,X_eq,U_eq,i_cond);
sims(end+1) = struct('nome','doublet_profundor','T',T,'X',X,'U',YU(:,ny+1:end), ...
    'Y',YU(:,1:ny),'t_lim',tl,'motivo',mt);
figura_resposta(T,X,YU(:,ny+1:end),'lon',['Doublet de profundor \pm1' gr ' (0 a 40 s: período curto)'], ...
    fullfile(OUT,'sim_doublet_profundor_curto.png'),tl,mt,[0 40]);
figura_resposta(T,X,YU(:,ny+1:end),'lon',['Doublet de profundor \pm1' gr ' (0 a 600 s: fugoide)'], ...
    fullfile(OUT,'sim_doublet_profundor_fugoide.png'),tl,mt);

% (3) beta inicial de +2 deg
X0 = X_eq; X0(7) = X0(7) + 2;
[T,X,YU,tl,mt] = simula_ate_limite(@simula_eq_completo,0:0.01:30,X0,U_eq,i_cond);
sims(end+1) = struct('nome','beta_2graus','T',T,'X',X,'U',YU(:,ny+1:end), ...
    'Y',YU(:,1:ny),'t_lim',tl,'motivo',mt);
figura_resposta(T,X,YU(:,ny+1:end),'lat',['Condição inicial \beta_0 = +2' gr], ...
    fullfile(OUT,'sim_beta_2graus.png'),tl,mt);

% (4) doublet de leme +-5 deg
[T,X,YU,tl,mt] = simula_ate_limite(@simula_doublet_leme,0:0.01:30,X_eq,U_eq,i_cond);
sims(end+1) = struct('nome','doublet_leme','T',T,'X',X,'U',YU(:,ny+1:end), ...
    'Y',YU(:,1:ny),'t_lim',tl,'motivo',mt);
figura_resposta(T,X,YU(:,ny+1:end),'lat',['Doublet de leme \pm5' gr], ...
    fullfile(OUT,'sim_doublet_leme.png'),tl,mt);

% (5) doublet de aileron +-5 deg
[T,X,YU,tl,mt] = simula_ate_limite(@simula_doublet_aileron,0:0.01:30,X_eq,U_eq,i_cond);
sims(end+1) = struct('nome','doublet_aileron','T',T,'X',X,'U',YU(:,ny+1:end), ...
    'Y',YU(:,1:ny),'t_lim',tl,'motivo',mt);
figura_resposta(T,X,YU(:,ny+1:end),'lat',['Doublet de aileron \pm5' gr], ...
    fullfile(OUT,'sim_doublet_aileron.png'),tl,mt);

% (6) phi inicial de +20 deg (espiral)
X0 = X_eq; X0(8) = X0(8) + 20;
[T,X,YU,tl,mt] = simula_ate_limite(@simula_eq_completo,0:0.05:120,X0,U_eq,i_cond);
sims(end+1) = struct('nome','phi_20graus','T',T,'X',X,'U',YU(:,ny+1:end), ...
    'Y',YU(:,1:ny),'t_lim',tl,'motivo',mt);
figura_resposta(T,X,YU(:,ny+1:end),'lat',['Condição inicial \phi_0 = +20' gr], ...
    fullfile(OUT,'sim_phi_20graus.png'),tl,mt);

save(fullfile(OUT,'simulacoes.mat'),'sims','X_eq','U_eq','Y_eq');

fprintf('\nSimulacoes:\n');
for k = 1:numel(sims)
    s = sims(k);
    if isnan(s.t_lim)
        fprintf('  %-20s ate t = %6.1f s; max|dV| = %.3g m/s, max|dalpha| = %.3g deg, max|beta| = %.3g deg, max|phi| = %.3g deg\n', ...
            s.nome, s.T(end), max(abs(s.X(:,1)-X_eq(1))), max(abs(s.X(:,2)-X_eq(2))), ...
            max(abs(s.X(:,7))), max(abs(s.X(:,8))));
    else
        fprintf('  %-20s INTERROMPIDA em t = %6.2f s (%s)\n', s.nome, s.t_lim, s.motivo);
    end
end

%% Periodo curto no diagrama de O'Hara
k = find(strcmp({modos.nome},'periodo curto'),1);
if ~isempty(k)
    fig = OHara_plot;
    set(fig,'Position',[100 100 700 520],'Color','w');
    hold on
    plot(modos(k).zeta,modos(k).wn,'kx','MarkerSize',10,'LineWidth',2);
    text(modos(k).zeta*1.08,modos(k).wn+0.25, ...
        strrep(sprintf('NJ-0502 (\\zeta = %.2f; \\omega_n = %.2f rad/s)', ...
        modos(k).zeta,modos(k).wn),'.',','));
    title('Período curto: cruzeiro, M 0,85, CG traseiro');
    exportgraphics(fig,fullfile(OUT,'ohara_periodo_curto.png'),'Resolution',200);
    close(fig);
end

fprintf('\nSaidas em %s\n', OUT);
diary off
