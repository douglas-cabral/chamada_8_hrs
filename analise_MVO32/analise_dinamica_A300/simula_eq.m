function[Xdot, YU] = simula_eq(tempo,X,U0,i_cond)

U = U0;

[Xdot, Y] = long_dynamics(tempo,X,U,i_cond);

YU = [
    Y
    U
    ];

