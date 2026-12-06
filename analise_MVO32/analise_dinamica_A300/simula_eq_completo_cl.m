function [Xdot,YU] = simula_eq_completo_cl(tempo,X,U0,i_cond,k_alpha,k_q,alphae)

alpha = X(2);
q = X(3);
Dalpha = alpha - alphae;
DU_SAS = -k_alpha*Dalpha - k_q*q;

U = U0;
U(3) = U(3) + DU_SAS;

[Xdot,Y] = dynamics(tempo,X,U,i_cond);

YU = [
    Y
    U
    ];