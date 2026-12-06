function [Xdot,YU] = simula_doublet_aileron(tempo,X,U0,i_cond)
% Doublet de aileron de +-5 deg (mesmo formato do simula_doublet_leme.m)

U = U0;

if tempo >= 1 && tempo < 3
    U(4) = U0(4) - 5;
elseif tempo >= 3 && tempo < 5
    U(4) = U0(4) + 5;
end

[Xdot,Y] = dynamics(tempo,X,U,i_cond);

YU = [
    Y
    U
    ];
