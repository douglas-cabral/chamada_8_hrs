function[f,X_eq,U_eq,Y_eq] = trim_function(x_eq,trim_par,i_cond)

alphaeq = x_eq(1);
qeq = x_eq(2);
Throttleeq = x_eq(3);
i_teq = x_eq(4);

Veq = trim_par(i_cond).V;
thetaeq = trim_par(i_cond).gamma_deg + alphaeq;
heq = trim_par(i_cond).h;
xeq = 0;

X_eq = [Veq; alphaeq; qeq; thetaeq; heq; xeq];

delta_eeq = 0;
U_eq = [Throttleeq; i_teq; delta_eeq];


[Xdoteq,Y_eq] = long_dynamics (0, X_eq, U_eq, i_cond);

Vdoteq = Xdoteq(1);
alphadoteq = Xdoteq(2);
qdoteq = Xdoteq(3);
thetadoteq = Xdoteq(4);

f = [
    Vdoteq;
    alphadoteq;
    qdoteq;
    thetadoteq - trim_par(i_cond).thetadot_deg_s
    ];