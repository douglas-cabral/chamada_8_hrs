function modos = modos_nj0502(A)
% Identifica os modos classicos a partir da matriz A completa (12 estados:
% V alpha q theta h x beta phi p r psi y). Usa as particoes desacopladas
% longitudinal [V alpha q theta h] e latero-direcional [beta phi p r]
% (x, psi e y nao realimentam a dinamica: autovalores nulos). O h entra na
% particao longitudinal porque a variacao de densidade e de empuxo com a
% altitude altera a fugoide (sem ele a fugoide sai com zeta 0,076 em vez
% de 0,041 da matriz completa).
%
% Longitudinal: dois pares complexos -> o de maior |lambda| e o periodo
% curto, o outro a fugoide; a raiz real restante e o modo de altura.
% Latero-direcional: par complexo -> dutch roll;
% raizes reais -> rolamento (maior |lambda|) e espiral (menor |lambda|).
% Se nao houver par complexo no latero-direcional (p.ex. C_n_beta < 0), as
% duas raizes reais restantes sao reportadas como modo direcional aperiodico.

modos = struct('nome',{},'lambda',{},'wn',{},'zeta',{},'periodo',{}, ...
               'tau',{},'t_dobro',{},'t_meia',{});

lon = eig(A(1:5,1:5));
lat = eig(A([7 8 9 10],[7 8 9 10]));

% ---- longitudinal
cpx = lon(imag(lon) > 1e-9);
re = lon(abs(imag(lon)) <= 1e-9);
if numel(cpx) == 2
    [~,k] = sort(abs(cpx),'descend');
    modos(end+1) = monta('periodo curto',cpx(k(1)));
    modos(end+1) = monta('fugoide',cpx(k(2)));
    for k = 1:numel(re), modos(end+1) = monta('altura',re(k)); end %#ok<AGROW>
else
    for k = 1:numel(cpx), modos(end+1) = monta('longitudinal oscilatorio',cpx(k)); end %#ok<AGROW>
    for k = 1:numel(re), modos(end+1) = monta('longitudinal aperiodico',re(k)); end %#ok<AGROW>
end

% ---- latero-direcional
cpx = lat(imag(lat) > 1e-9);
re = lat(abs(imag(lat)) <= 1e-9);
[~,k] = sort(abs(re),'descend');
re = re(k);
if numel(cpx) == 1
    modos(end+1) = monta('dutch roll',cpx(1));
    modos(end+1) = monta('rolamento',re(1));
    modos(end+1) = monta('espiral',re(end));
else
    % quatro raizes reais: rolamento = maior |lambda| negativa,
    % espiral = menor |lambda|, as outras duas = direcional aperiodico
    modos(end+1) = monta('rolamento',re(1));
    for k = 2:numel(re)-1
        modos(end+1) = monta('direcional aperiodico',re(k)); %#ok<AGROW>
    end
    modos(end+1) = monta('espiral',re(end));
end
end

function m = monta(nome,lambda)
m.nome = nome;
m.lambda = lambda;
m.wn = abs(lambda);
m.zeta = -real(lambda)/abs(lambda);
if abs(imag(lambda)) > 1e-9
    m.periodo = 2*pi/abs(imag(lambda));
else
    m.periodo = NaN;
end
if real(lambda) < 0
    m.tau = -1/real(lambda);
    m.t_meia = log(2)/(-real(lambda));
    m.t_dobro = Inf;
else
    m.tau = NaN;
    m.t_meia = Inf;
    m.t_dobro = log(2)/max(real(lambda),eps);
end
end
