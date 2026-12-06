'''
Gera dados_nj0502.m (aeronave, condicao de voo e derivadas da NJ-0502) para o
simulador do MVO-32, a partir da Secao 3 do Lab 04:
designTool/lab04_aero/resultados_s3/s3_estabilidade.json (asa final, CG
traseiro, M 0,85, 35 000 ft, C_L 0,470, massa do meio do cruzeiro).

As derivadas ja estao na convencao do MVO (o s3 aplica as inversoes de sinal
e o 180/pi pedidos no roteiro do Lab 04). Rode de novo sempre que o s3 mudar.
Uso: python gera_dados_nj0502.py
'''
import datetime
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DT = os.path.abspath(os.path.join(HERE, '..', '..', 'designTool'))
S3 = os.path.join(DT, 'lab04_aero', 'resultados_s3', 's3_estabilidade.json')
sys.path.insert(0, os.path.join(DT, 'lab02_opt', 'otimizacao_NJ0502'))
import opt_common as oc        # noqa: E402

# expoente da queda de tracao com a densidade (o mesmo do A300 do MVO-32)
N_RHO = 0.8

MAPA = [  # nome no simulador, chave no s3 (derivadas) ou None
    ('CL_0', 'CL0'), ('CL_alpha', 'CLa'), ('CL_q', 'CLq'), ('CL_it', 'CLg1'),
    ('CL_delta_e', 'CLd4'),
    ('CD_0', 'aj:CD0'), ('CD_alpha', 'aj:CDa'), ('CD_alpha2', 'aj:CDaa'),
    ('CD_q', 'CDq'), ('CD_it', 'CDg1'), ('CD_delta_e', 'CDd4'),
    ('Cm_0', 'CM0'), ('Cm_alpha', 'Cma'), ('Cm_q', 'Cmq'), ('Cm_it', 'Cmg1'),
    ('Cm_delta_e', 'Cmd4'),
    ('CY_beta', 'CYb'), ('CY_p', 'CYp'), ('CY_r', 'CYr'), ('CY_delta_r', 'CYd5'),
    ('Cl_beta', 'Clb'), ('Cl_p', 'Clp'), ('Cl_r', 'Clr'),
    ('Cl_delta_a', 'Cld3'), ('Cl_delta_r', 'Cld5'),
    ('Cn_beta', 'Cnb'), ('Cn_p', 'Cnp'), ('Cn_r', 'Cnr'),
    ('Cn_delta_a', 'Cnd3'), ('Cn_delta_r', 'Cnd5'),
]


def main():
    j = json.load(open(S3, encoding='utf-8'))
    g, pp = j['gerais'], j['ponto_projeto']
    cfg = j['configs']['torcida']
    der, aj = cfg['derivadas'], j['ajuste_torcida']
    inp = oc.get_baseline()

    # braco do motor em relacao ao CG (eixos do corpo do MVO: x a frente,
    # z para baixo). Com i_p = 0 so o z_p gera momento.
    x_p = g['xcg_aft'] - (inp['x_n'] + 0.5*inp['L_n'])
    z_p = -inp['z_n']

    def valor(chave):
        if chave.startswith('aj:'):
            return aj[chave[3:]]
        if chave in ('CL0', 'CM0'):
            return cfg[chave]
        return der[chave]

    L = []
    L.append('function [aircraft, trim_par, deriv, cond] = dados_nj0502()')
    L.append('% DADOS_NJ0502  Aeronave, condicao de voo e derivadas da NJ-0502.')
    L.append('%% GERADO por gera_dados_nj0502.py em %s a partir de'
             % datetime.date.today().isoformat())
    L.append('% designTool/lab04_aero/resultados_s3/s3_estabilidade.json.')
    L.append('% Nao edite a mao: rode o gerador de novo.')
    L.append('')
    L.append("aircraft = struct('S',%.6f,'c',%.6f,'b',%.6f,..." % (
        g['Sref'], g['cref'], g['bref']))
    L.append("    'm',%.3f,'Ixx',%.6e,'Iyy',%.6e,..." % (g['m_kg'], g['Ixx'], g['Iyy']))
    L.append("    'Izz',%.6e,'Ixz',%.6e, ..." % (g['Izz'], g['Ixz']))
    L.append("    'i_p_deg',%.4f,'x_p',%.4f,'z_p',%.4f,..." % (g['ip_deg'], x_p, z_p))
    L.append("    'Tmax',%.3f,'n_rho',%.2f);" % (g['Tmax_N'], N_RHO))
    L.append('')
    L.append('% cruzeiro (ponto de projeto do Lab 03/04): voo reto e nivelado')
    L.append("trim_par(1) = struct('V',%.6f,'h',%.3f,'gamma_deg',0,..." % (
        pp['V'], pp['h_m']))
    L.append("    'thetadot_deg_s',0,'psidot_deg_s',0);")
    L.append('')
    L.append("cond(1) = struct('nome','cruzeiro, CG traseiro','Mach',%.4f,..." % pp['M'])
    L.append("    'CL',%.4f,'xcg',%.4f,'Xnp_avl',%.4f,'it_avl_deg',%.4f);" % (
        pp['CL'], g['xcg_aft'], der['Xnp'], der['it_deg']))
    L.append('')
    L.append('% derivadas por rad (CL_q, Cm_q: por q c/2V; p, r: por p b/2V);')
    L.append('% CD_0, CD_alpha, CD_alpha2: ajuste quadratico do item 5.b (CG')
    L.append('% traseiro, sem trimagem, com i_t do cruzeiro).')
    L.append('deriv(1) = struct( ...')
    itens = ["    '%s',%.8g" % (nome, valor(ch)) for nome, ch in MAPA]
    L.append(', ...\n'.join(itens) + ');')
    L.append('end')
    txt = '\n'.join(L) + '\n'
    out = os.path.join(HERE, 'dados_nj0502.m')
    open(out, 'w', encoding='utf-8').write(txt)
    print('gravado:', out)
    print('  x_p = %.3f m (motor a frente do CG), z_p = %.3f m (abaixo)' % (x_p, z_p))


if __name__ == '__main__':
    main()
