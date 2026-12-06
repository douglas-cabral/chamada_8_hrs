function [Xdot ,Y] = long_dynamics (~, X, U, i_cond)

global g;
global aircraft;

V = X(1);
alpha_deg = X(2);
q_deg_s = X(3);
theta_deg = X(4);
h = X(5);
x = X(6);

q_rad_s = q_deg_s*(pi/180);

Throttle = U(1);
i_t = U(2);
delta_e = U(3);


m = aircraft.m;
Iyy = aircraft.Iyy;
x_p = aircraft.x_p;
z_p = aircraft.z_p;
iota_p_deg = aircraft.i_p_deg;

[T,M_prop] = prop_loads(X,U);
[D,L,M] = aero_loads(X,U,i_cond);



gamma_deg = theta_deg - alpha_deg;
Vdot = (1/m)*(-D + T*cosd(iota_p_deg + alpha_deg) - m*g*sind(gamma_deg));
alphadot_rad_s = q_rad_s + (1/(m*V))*(-L - T*sind(iota_p_deg + alpha_deg) + m*g*cosd(gamma_deg));
qdot_rad_s2 = (1/Iyy)*(M + M_prop);
thetadot_rad_s = q_rad_s;
hdot_m_s = V*sind(gamma_deg);
xdot_m_s = V*cosd(gamma_deg);


alphadot_deg_s = alphadot_rad_s*(180/pi);
qdot_deg_s2 = qdot_rad_s2*(180/pi);
thetadot_deg_s = thetadot_rad_s*(180/pi);


Xdot = [Vdot
    alphadot_deg_s
    qdot_deg_s2
    thetadot_deg_s
    hdot_m_s
    xdot_m_s];

[~,~,~,a] = ISA(h);
Mach = V/a;
[CD,CL,Cm] = aero_databank(X,U,i_cond);

Y = [gamma_deg
    T
    Mach
    CD
    CL
    Cm];

