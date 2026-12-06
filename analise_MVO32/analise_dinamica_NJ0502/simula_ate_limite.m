function [T,X,Y,t_lim,motivo] = simula_ate_limite(odefun,tspan,x0,varargin)
% Integracao RK4 de passo fixo, identica a do ode4xy.m (MVO-32), mas que
% interrompe a simulacao quando o estado sai da faixa em que o banco
% aerodinamico linear tem sentido. Necessaria porque a NJ-0502 tem
% divergencia direcional (C_n_beta < 0): sem a parada, beta passa de 90 deg,
% u^2 + w^2 -> 0 em dynamics.m e a integracao gera NaN.
%
% Limites: |beta| > 30 deg, |phi| > 90 deg, alpha fora de [-10, 25] deg.
% Saidas: T, X, Y truncados no primeiro passo fora dos limites (inclusive),
% t_lim = instante da parada (NaN se nao parou) e motivo (texto).

LIM_BETA = 30; LIM_PHI = 90; LIM_ALPHA = [-10 25];

x0 = x0(:);
[~,y0] = feval(odefun,tspan(1),x0,varargin{:});
N = numel(tspan);
X = zeros(numel(x0),N); Y = zeros(numel(y0),N);
X(:,1) = x0;
t_lim = NaN; motivo = '';
n = N;
for i = 2:N
    ti = tspan(i-1); hi = tspan(i) - ti; xi = X(:,i-1);
    [f1,y1] = feval(odefun, ti,        xi,           varargin{:});
    f2      = feval(odefun, ti+0.5*hi, xi+0.5*hi*f1, varargin{:});
    f3      = feval(odefun, ti+0.5*hi, xi+0.5*hi*f2, varargin{:});
    f4      = feval(odefun, tspan(i),  xi+hi*f3,     varargin{:});
    X(:,i) = xi + (hi/6)*(f1 + 2*f2 + 2*f3 + f4);
    Y(:,i-1) = y1;
    xn = X(:,i);
    if abs(xn(7)) > LIM_BETA
        motivo = sprintf('|beta| > %d deg', LIM_BETA);
    elseif abs(xn(8)) > LIM_PHI
        motivo = sprintf('|phi| > %d deg', LIM_PHI);
    elseif xn(2) < LIM_ALPHA(1) || xn(2) > LIM_ALPHA(2)
        motivo = sprintf('alpha fora de [%d, %d] deg', LIM_ALPHA(1), LIM_ALPHA(2));
    end
    if ~isempty(motivo)
        n = i; t_lim = tspan(i);
        break
    end
end
[~,Y(:,n)] = feval(odefun, tspan(n), X(:,n), varargin{:});
T = tspan(1:n).';
X = X(:,1:n).';
Y = Y(:,1:n).';
end
