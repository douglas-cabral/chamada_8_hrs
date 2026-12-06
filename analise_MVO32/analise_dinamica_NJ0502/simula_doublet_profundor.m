function [Xdot,YU] = simula_doublet_profundor(tempo,X,U0,i_cond)
% Doublet de profundor de +-1 deg (formato do simula_eq_completo_ol_doublet.m
% do A300, que usa +-3 deg). Na NJ-0502 +-3 deg leva alpha a +4,8 deg e o
% fator de carga a ~2,2 g, porque com margem estatica de 3,4% a razao
% Cm_delta_e/Cm_alpha e ~8,7: +-1 deg mantem a resposta no regime linear.

U = U0;

if tempo >= 1 && tempo < 3
    U(3) = U0(3) - 1;
elseif tempo >= 3 && tempo < 5
    U(3) = U0(3) + 1;
end

[Xdot,Y] = dynamics(tempo,X,U,i_cond);

YU = [
    Y
    U
    ];
