function [Xdot,YU] = simula_doublet_leme(tempo,X,U0,i_cond)

U = U0;

if tempo >= 1 && tempo < 3
    U(5) = U0(5) - 5;
elseif tempo >= 3 && tempo < 5
    U(5) = U0(5) + 5;
end

[Xdot,Y] = dynamics(tempo,X,U,i_cond);

YU = [
    Y
    U
    ];