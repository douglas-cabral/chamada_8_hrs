function [nivel,criterio] = niveis_mil8785c(m,n_alpha)
% Nivel de qualidade de voo de um modo pela MIL-F-8785C, aviao classe III
% (grande, pesado), fase de voo categoria B (cruzeiro).
% Nivel 4 = nao atende nem o nivel 3. n_alpha [g/rad] so para o periodo curto.
%
% Limites usados (conferir com o material do MVO-32):
%  periodo curto  zeta: N1 0,30-2,00; N2 0,20-2,00; N3 >= 0,15
%                 CAP = wn^2/n_alpha [1/s^2]: N1 0,085-3,6; N2 0,038-10
%  fugoide        zeta >= 0,04 (N1); >= 0 (N2); T2 >= 55 s (N3)
%  dutch roll     N1: zeta >= 0,08, zeta*wn >= 0,15, wn >= 0,4
%                 N2: zeta >= 0,02, zeta*wn >= 0,05, wn >= 0,4
%                 N3: zeta >= 0, wn >= 0,4
%  rolamento      tau_R <= 1,4 s (N1); 3,0 s (N2); 10 s (N3)
%  espiral        tempo para dobrar >= 20 s (N1); 12 s (N2); 4 s (N3)

switch m.nome
    case 'periodo curto'
        z = m.zeta;
        if z >= 0.30 && z <= 2.0, nz = 1;
        elseif z >= 0.20 && z <= 2.0, nz = 2;
        elseif z >= 0.15, nz = 3;
        else, nz = 4; end
        cap = m.wn^2/n_alpha;
        if cap >= 0.085 && cap <= 3.6, nc = 1;
        elseif cap >= 0.038 && cap <= 10, nc = 2;
        else, nc = 3; end
        nivel = max(nz,nc);
        criterio = sprintf('zeta = %.3f, CAP = %.3f 1/s^2', z, cap);
    case 'fugoide'
        z = m.zeta;
        if z >= 0.04, nivel = 1;
        elseif z >= 0, nivel = 2;
        elseif m.t_dobro >= 55, nivel = 3;
        else, nivel = 4; end
        criterio = sprintf('zeta = %.4f', z);
    case 'dutch roll'
        z = m.zeta; w = m.wn; zw = z*w;
        if z >= 0.08 && zw >= 0.15 && w >= 0.4, nivel = 1;
        elseif z >= 0.02 && zw >= 0.05 && w >= 0.4, nivel = 2;
        elseif z >= 0 && w >= 0.4, nivel = 3;
        else, nivel = 4; end
        criterio = sprintf('zeta = %.3f, zeta*wn = %.3f, wn = %.3f rad/s', z, zw, w);
    case 'rolamento'
        t = m.tau;
        if isnan(t), nivel = 4;
        elseif t <= 1.4, nivel = 1;
        elseif t <= 3.0, nivel = 2;
        elseif t <= 10, nivel = 3;
        else, nivel = 4; end
        criterio = sprintf('tau_R = %.3f s', t);
    case 'espiral'
        t2 = m.t_dobro;
        if t2 >= 20, nivel = 1;
        elseif t2 >= 12, nivel = 2;
        elseif t2 >= 4, nivel = 3;
        else, nivel = 4; end
        if isinf(t2)
            criterio = sprintf('estavel (t_{1/2} = %.1f s)', m.t_meia);
        else
            criterio = sprintf('T_2 = %.1f s', t2);
        end
    otherwise
        % modo que nao existe num aviao convencional (p.ex. divergencia
        % direcional com C_n_beta < 0): nao atende
        if real(m.lambda) > 0
            nivel = 4;
            criterio = sprintf('instavel, T_2 = %.2f s', m.t_dobro);
        else
            nivel = NaN;
            criterio = sprintf('estavel, tau = %.2f s', m.tau);
        end
end
end
