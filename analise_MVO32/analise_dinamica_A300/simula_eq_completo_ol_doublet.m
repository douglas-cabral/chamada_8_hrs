function [Xdot,YU] = simula_eq_completo_ol_doublet(tempo,X,U0,i_cond)

U = U0;

if tempo >= 1 && tempo < 3
    U(3) = U0(3) - 3;
elseif tempo >= 3 && tempo < 5
    U(3) = U0(3) + 3;
end

[Xdot,Y] = dynamics(tempo,X,U,i_cond);

YU = [
    Y
    U
    ];