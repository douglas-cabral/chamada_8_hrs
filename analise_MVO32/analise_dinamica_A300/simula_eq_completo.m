function [Xdot,YU] = simula_eq_completo(tempo,X,U0,i_cond)

U = U0;

[Xdot,Y] = dynamics(tempo,X,U,i_cond);

YU = [
    Y
    U
    ];