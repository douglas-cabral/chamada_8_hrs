function [CD,CY,CL,Cl,Cm,Cn] = aero_databank_completo(X,U,i_cond)
% Banco aerodinamico da NJ-0502. Mesmas expressoes do A300 (MVO-32); as
% derivadas vem de dados_nj0502.m (Secao 3 do Lab 04, ja na convencao do MVO).

global aircraft
persistent deriv
if isempty(deriv)
    [~,~,deriv] = dados_nj0502();
end
d = deriv(i_cond);

V = X(1);
alpha_rad = X(2)*pi/180;
q_rad_s = X(3)*pi/180;
beta_rad = X(7)*pi/180;
p_rad_s = X(9)*pi/180;
r_rad_s = X(10)*pi/180;

i_t_rad = U(2)*pi/180;
delta_e_rad = U(3)*pi/180;
delta_a_rad = U(4)*pi/180;
delta_r_rad = U(5)*pi/180;

cbar = aircraft.c;
b = aircraft.b;

CL = d.CL_0 + d.CL_alpha*alpha_rad + d.CL_q*(q_rad_s*cbar/(2*V)) + ...
     d.CL_it*i_t_rad + d.CL_delta_e*delta_e_rad;

CD = d.CD_0 + d.CD_alpha*alpha_rad + d.CD_alpha2*alpha_rad^2 + ...
     d.CD_it*i_t_rad + d.CD_delta_e*delta_e_rad;

Cm = d.Cm_0 + d.Cm_alpha*alpha_rad + d.Cm_q*(q_rad_s*cbar/(2*V)) + ...
     d.Cm_it*i_t_rad + d.Cm_delta_e*delta_e_rad;

CY = d.CY_beta*beta_rad + d.CY_p*(p_rad_s*b/(2*V)) + ...
     d.CY_r*(r_rad_s*b/(2*V)) + d.CY_delta_r*delta_r_rad;

Cl = d.Cl_beta*beta_rad + d.Cl_p*(p_rad_s*b/(2*V)) + ...
     d.Cl_r*(r_rad_s*b/(2*V)) + d.Cl_delta_a*delta_a_rad + ...
     d.Cl_delta_r*delta_r_rad;

Cn = d.Cn_beta*beta_rad + d.Cn_p*(p_rad_s*b/(2*V)) + ...
     d.Cn_r*(r_rad_s*b/(2*V)) + d.Cn_delta_a*delta_a_rad + ...
     d.Cn_delta_r*delta_r_rad;
end
