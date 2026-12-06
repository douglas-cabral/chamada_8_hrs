function [D,L,M] = aero_loads(X,U,i_cond)

global aircraft

[CD,CL,Cm] = aero_databank(X,U,i_cond);

V = X(1);
h = X(5);

rho = ISA(h);

q_bar = 0.5*rho*V^2;

S = aircraft.S;
c = aircraft.c;

D = q_bar*S*CD;
L = q_bar*S*CL;
M = q_bar*S*c*Cm;
