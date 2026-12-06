function figura_resposta(T,X,U,tipo,titulo,arquivo,t_lim,motivo,xl)
% Figura 3x2 da resposta temporal e exportacao em PNG.
%  tipo 'eq'  : V, alpha, theta, h, beta, phi
%  tipo 'lon' : V, alpha, q, theta, h, delta_e
%  tipo 'lat' : beta, phi, p, r, psi, delta_a e delta_r
% t_lim/motivo: instante e causa da parada (simula_ate_limite); NaN se nao
% parou. xl (opcional): limites do eixo do tempo.

if nargin < 9, xl = []; end
gr = char(176);
switch tipo
    case 'eq'
        cols = {1, 2, 4, 5, 7, 8};
        rot = {'V [m/s]', ['\alpha [' gr ']'], ['\theta [' gr ']'], 'h [m]', ...
               ['\beta [' gr ']'], ['\phi [' gr ']']};
    case 'lon'
        cols = {1, 2, 3, 4, 5, 'de'};
        rot = {'V [m/s]', ['\alpha [' gr ']'], ['q [' gr '/s]'], ['\theta [' gr ']'], ...
               'h [m]', ['\delta_e [' gr ']']};
    case 'lat'
        cols = {7, 8, 9, 10, 11, 'ar'};
        rot = {['\beta [' gr ']'], ['\phi [' gr ']'], ['p [' gr '/s]'], ['r [' gr '/s]'], ...
               ['\psi [' gr ']'], ['\delta_a, \delta_r [' gr ']']};
end

fig = figure('Position',[100 100 900 720],'Color','w');
for k = 1:6
    ax = subplot(3,2,k); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
    c = cols{k};
    if ischar(c) && strcmp(c,'de')
        plot(T,U(:,3),'LineWidth',1.2);
    elseif ischar(c) && strcmp(c,'ar')
        plot(T,U(:,4),'LineWidth',1.2);
        plot(T,U(:,5),'--','LineWidth',1.2);
        legend({'\delta_a','\delta_r'},'Location','best','Box','off');
    else
        plot(T,X(:,c),'LineWidth',1.2);
    end
    ylabel(rot{k});
    if k >= 5, xlabel('t [s]'); end
    if ~isempty(xl), xlim(xl); else, xlim([T(1) max(T(end),T(1)+1e-6)]); end
    % evita eixo com faixa ~0 (estado que fica no equilibrio)
    yy = ylim; if diff(yy) < 1e-6, ylim(mean(yy) + [-1 1]); end
end
if isnan(t_lim)
    sgtitle(titulo,'FontWeight','bold');
else
    mt = strrep(motivo,' deg',gr);
    mt = strrep(mt,'beta','\beta'); mt = strrep(mt,'phi','\phi');
    mt = strrep(mt,'alpha','\alpha');
    st = strrep(sprintf('t = %.2f s', t_lim),'.',',');
    sgtitle({titulo, sprintf('simula%s interrompida em %s (%s)', ...
        char([231 227 111]), st, mt)},'FontWeight','bold');
end
exportgraphics(fig,arquivo,'Resolution',200);
close(fig);
end
