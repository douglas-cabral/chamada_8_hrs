function [A,B,C,D] = lineariza(X_eq,U_eq,i_cond)
% Jacobianas da dinamica completa por diferencas centrais (como no
% MAIN_completo.m do A300). Estados em m/s, deg, deg/s, m.

step_val = 1e-5;
[Xdot0,Y0] = dynamics(0,X_eq,U_eq,i_cond);
nx = length(X_eq); nu = length(U_eq); ny = length(Y0);
A = zeros(nx,nx); B = zeros(nx,nu); C = zeros(ny,nx); D = zeros(ny,nu);
for j = 1:nx
    dX = zeros(nx,1); dX(j) = step_val;
    [fp,yp] = dynamics(0,X_eq + dX,U_eq,i_cond);
    [fm,ym] = dynamics(0,X_eq - dX,U_eq,i_cond);
    A(:,j) = (fp - fm)/(2*step_val);
    C(:,j) = (yp - ym)/(2*step_val);
end
for j = 1:nu
    dU = zeros(nu,1); dU(j) = step_val;
    [fp,yp] = dynamics(0,X_eq,U_eq + dU,i_cond);
    [fm,ym] = dynamics(0,X_eq,U_eq - dU,i_cond);
    B(:,j) = (fp - fm)/(2*step_val);
    D(:,j) = (yp - ym)/(2*step_val);
end
end
