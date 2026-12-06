function [f,X_eq,U_eq,Y_eq] = trim_function_completo(z,trim_par,i_cond)

V_eq = z(1);
alpha_eq = z(2);
q_eq = z(3);
theta_eq = z(4);
h_eq = trim_par(i_cond).h;
x_eq = 0;
beta_eq = 0;
phi_eq = z(5);
p_eq = z(6);
r_eq = z(7);
psi_eq = z(8);
y_eq = 0;

X_eq = [V_eq; alpha_eq; q_eq; theta_eq; h_eq; x_eq; beta_eq; phi_eq; p_eq; r_eq; psi_eq; y_eq];

throttle_eq = z(9);
i_t_eq = z(10);
delta_e_eq = 0;
delta_a_eq = z(11);
delta_r_eq = z(12);
U_eq = [throttle_eq; i_t_eq; delta_e_eq; delta_a_eq; delta_r_eq];

[Xdot_eq,Y_eq] = dynamics(0,X_eq,U_eq,i_cond);

Vdot_eq = Xdot_eq(1);
alphadot_eq = Xdot_eq(2);
qdot_eq = Xdot_eq(3);
thetadot_eq = Xdot_eq(4);
hdot_eq = Xdot_eq(5);
xdot_eq = Xdot_eq(6);
betadot_eq = Xdot_eq(7);
phidot_eq = Xdot_eq(8);
pdot_eq = Xdot_eq(9);
rdot_eq = Xdot_eq(10);
psidot_eq = Xdot_eq(11);
ydot_eq = Xdot_eq(12);

C_gamma = DCM(2,trim_par(i_cond).gamma_deg*pi/180);
V_t = [trim_par(i_cond).V; 0; 0];
V_i = C_gamma.'* V_t;
xdot_eq_calc = V_i(1);
ydot_eq_calc = V_i(2);
zdot_eq_calc = V_i(3);
hdot_eq_calc = -zdot_eq_calc;

f = [
    Vdot_eq;
    alphadot_eq;
    qdot_eq;
    thetadot_eq - trim_par(i_cond).thetadot_deg_s;
    hdot_eq - hdot_eq_calc;
    xdot_eq - xdot_eq_calc;
    betadot_eq
    phidot_eq
    pdot_eq
    rdot_eq
    psidot_eq - trim_par(i_cond).psidot_deg_s
    ydot_eq - ydot_eq_calc
    ];