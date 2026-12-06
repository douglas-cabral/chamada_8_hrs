function [F_aero_b,M_aero_b] = aero_loads_completo(X,U,i_cond)

global aircraft

[CD,CY,CL,Cl,Cm,Cn] = aero_databank_completo(X,U,i_cond);

V = X(1);
alpha_deg = X(2);
h = X(5);
beta_deg = X(7);

rho = ISA(h);

q_bar = 0.5*rho*V^2;

S = aircraft.S;
c = aircraft.c;
b = aircraft.b;

D = q_bar*S*CD;
Y = q_bar*S*CY;
L = q_bar*S*CL;

C_alpha = DCM(2,alpha_deg*pi/180);
C_mbeta = DCM(3,-beta_deg*pi/180);

C_ba = C_alpha*C_mbeta;

F_aero_a = [-D; -Y; -L];
F_aero_b = C_ba*F_aero_a;

l = q_bar*S*b*Cl;
m = q_bar*S*c*Cm;
n = q_bar*S*b*Cn;

M_aero_b = [l; m; n];