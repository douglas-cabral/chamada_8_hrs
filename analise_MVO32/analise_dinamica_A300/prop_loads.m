function [T,M_prop] = prop_loads(X,U)

global aircraft

h = X(5);

throttle = U(1);

Tmax = aircraft.Tmax;
rho = ISA(h);
rho_0 = 1.225;
n_rho = aircraft.n_rho;
z_p = aircraft.z_p;
x_p = aircraft.x_p;
iota_p_deg = aircraft.i_p_deg;

T = throttle*Tmax*(rho/rho_0)^n_rho;

M_prop = z_p*T*cosd(iota_p_deg) + x_p*T*sind(iota_p_deg);
