'''
Etapas da otimizacao da NJ-0502 (secao 2.2 do exame final).

1. Reconstroi a partida (PRJ-22) e o otimo da 1a etapa (Lab 02: SLSQP com 11
   variaveis e nacele fixa) a partir de ../resultados_otimizacao_NJ0502/
   opt_variaveis.csv, com os parametros que valiam no Lab 02. Confere os W0
   contra os gravados naquela pasta.
2. Aplica ao otimo do Lab 02 os ajustes manuais feitos antes da 2a etapa
   (clmax_w, c_flap_c_wing, peso do motor) e refaz a 2a etapa (SLSQP com 13
   variaveis, nacele livre), gravando o historico.
3. Compara as etapas com a aeronave final (my_airplane): variaveis, restricoes
   (todas as 23 do opt_common) e grandezas. A coluna "final" das restricoes e a
   verificacao de requisitos da aeronave do relatorio.

Nao altera o my_airplane. Uso: python etapas_otimizacao.py
Saidas: resultados/etapas_*.csv, resultados/hist2_*.{csv,png},
        resultados/etapas_vistas.png, tex/tab_etapas_*.tex
'''
import copy
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
LAB02 = os.path.dirname(HERE)
OPTDIR = os.path.join(LAB02, 'otimizacao_NJ0502')
sys.path.insert(0, OPTDIR)

import opt_common as oc                      # noqa: E402
import run_3_otimizacao as r3                # noqa: E402

RESDIR = os.path.join(HERE, 'resultados')
TEXDIR = os.path.join(HERE, 'tex')
ETAPA1_DIR = os.path.join(LAB02, 'resultados_otimizacao_NJ0502')
G = oc.gravity
# Ativa/atendida com tolerancia de 0,1%: o my_airplane foi refinado depois do
# SLSQP (muda na 4a casa) e fica a ~4e-4 das restricoes ativas.
TOL_ATIVA = 1e-3

# Parametros que valiam no Lab 02 e mudaram antes da 2a etapa (comentarios
# "(Lab 02)" do standard_airplane.py). Nacele fixa no Lab 02.
FIXOS_LAB02 = {'x_n': 24.3, 'y_n': 11.0, 'z_n': -2.9,
               'clmax_w': 1.8, 'c_flap_c_wing': 0.32}
PESO_MOTOR_LAB02 = 7277.0*G

ETAPAS = [
    ('prj22', 'PRJ-22 (inicial)'),
    ('lab02', '1a etapa (Lab 02)'),
    ('partida2', 'Lab 02 + ajustes manuais'),
    ('otimo2', '2a etapa (refeita)'),
    ('final', 'Final (my_airplane)'),
]


def inputs_etapa1(coluna):
    '''Inputs do Lab 02: my_airplane com as variaveis e os parametros de entao.'''
    df = pd.read_csv(os.path.join(ETAPA1_DIR, 'opt_variaveis.csv'), index_col=0)
    inp = oc.get_baseline()
    for nome, row in df.iterrows():
        inp[nome] = float(row[coluna])
    inp.update(FIXOS_LAB02)
    inp['engine'] = dict(inp['engine'], weight=PESO_MOTOR_LAB02)
    return inp


def inputs_partida2(inp_lab02):
    '''Otimo do Lab 02 com os ajustes manuais (valores atuais do my_airplane).'''
    base = oc.get_baseline()
    inp = copy.deepcopy(inp_lab02)
    for k in ('clmax_w', 'c_flap_c_wing'):
        inp[k] = base[k]
    inp['engine'] = dict(inp['engine'], weight=base['engine']['weight'])
    return inp


def confere_etapa1(res_prj22, res_lab02):
    gr = pd.read_csv(os.path.join(ETAPA1_DIR, 'opt_grandezas.csv'), index_col=0)
    w_ini = float(gr.loc['W0 [kgf]', 'inicial'])
    w_ot = float(gr.loc['W0 [kgf]', 'otimo'])
    print('conferencia com a 1a etapa gravada:')
    for nome, w_rec, w_grav in (('PRJ-22', res_prj22['W0']/G, w_ini),
                                ('Lab 02', res_lab02['W0']/G, w_ot)):
        print('  %-7s W0 reconstruido %10.1f kgf | gravado %10.1f kgf | %+.4f%%'
              % (nome, w_rec, w_grav, 100*(w_rec/w_grav - 1)))
        if abs(w_rec/w_grav - 1) > 5e-4:
            print('  ATENCAO: a reconstrucao do %s difere do gravado' % nome)


def roda_etapa2(inp_partida):
    model = oc.Model(oc.DV_NAMES, baseline_inputs=inp_partida)
    t0 = time.time()
    res = minimize(model.objfun, model.x0, jac=model.objgrad,
                   constraints=[{'type': 'ineq', 'fun': model.confun,
                                 'jac': model.conjac}],
                   bounds=model.bounds, method='slsqp',
                   options={'maxiter': 300, 'ftol': 1e-6, 'disp': False})
    return model, res, time.time() - t0


def tabelas(inps, ress):
    specs = {s[0]: s for s in oc.DESIGN_VARS}
    rows = []
    for nome in oc.DV_NAMES:
        s = specs[nome]
        row = {'variavel': nome, 'label': s[1], 'unidade': s[2],
               'lim_inf': s[4]*s[3], 'lim_sup': s[5]*s[3]}
        for k, _ in ETAPAS:
            row[k] = inps[k][nome]*s[3]
        rows.append(row)
    df_dv = pd.DataFrame(rows).set_index('variavel')

    gs = {k: oc.constraint_vector(ress[k]) for k, _ in ETAPAS}
    rows = []
    for i, spec in enumerate(oc.CONSTRAINTS):
        row = {'restricao': spec[0], 'descricao': spec[1],
               'expressao': spec[2], 'origem': spec[4]}
        for k, _ in ETAPAS:
            row['g_' + k] = gs[k][i]
        row['ativa_final'] = bool(abs(gs['final'][i]) <= TOL_ATIVA)
        row['atende_final'] = bool(gs['final'][i] >= -TOL_ATIVA)
        rows.append(row)
    df_g = pd.DataFrame(rows).set_index('restricao')

    rel = {k: oc.physical_report(ress[k]) for k, _ in ETAPAS}
    rows = []
    for j, (lab, _) in enumerate(rel['final']):
        row = {'grandeza': lab}
        for k, _ in ETAPAS:
            row[k] = rel[k][j][1]
        rows.append(row)
    df_p = pd.DataFrame(rows).set_index('grandeza')
    return df_dv, df_g, df_p


def fmt(v, nd=4):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return '--'
    # virgula decimal, como no resto do relatorio
    return (('%.' + str(nd) + 'f') % v).replace('.', '{,}').replace('-', r'$-$')


def grava_tex(df_dv, df_g, df_p, w_ref):
    os.makedirs(TEXDIR, exist_ok=True)
    cols = ('prj22', 'lab02', 'final')
    cab = r'& PRJ-22 & 1ª etapa & Final'

    lin = [r'\begin{tabular}{lrrrrr}', r'\toprule',
           r'Variável ' + cab + r' & Lim.\ inf.\ & Lim.\ sup.\ \\', r'\midrule']
    for _, r in df_dv.iterrows():
        lin.append('%s [%s] & %s & %s & %s & %s & %s \\\\' % (
            r['label'], r['unidade'], *(fmt(r[c], 4) for c in cols),
            fmt(r['lim_inf'], 2), fmt(r['lim_sup'], 2)))
    lin += [r'\bottomrule', r'\end{tabular}']
    open(os.path.join(TEXDIR, 'tab_etapas_variaveis.tex'), 'w',
         encoding='utf-8').write('\n'.join(lin) + '\n')

    lin = [r'\begin{tabular}{llrrrc}', r'\toprule',
           r'Restrição & $g(x)$ ' + cab + r' & Ativa? \\', r'\midrule']
    for _, r in df_g.iterrows():
        ativa = r'\textbf{sim}' if r['ativa_final'] else 'não'
        lin.append('%s & %s & %s & %s & %s & %s \\\\' % (
            r['descricao'], r['expressao'],
            *(fmt(r['g_' + c], 4) for c in cols), ativa))
    lin += [r'\bottomrule', r'\end{tabular}']
    open(os.path.join(TEXDIR, 'tab_etapas_restricoes.tex'), 'w',
         encoding='utf-8').write('\n'.join(lin) + '\n')

    rotulos = {
        'W0 [kgf]': r'$W_0$ [kgf]', 'W_empty [kgf]': r'$W_e$ [kgf]',
        'W_fuel [kgf]': r'$W_f$ [kgf]', 'T0 [kgf]': r'$T_0$ [kgf]',
        'S_w [m2]': r'$S_w$ [m$^2$]', 'b_w [m]': r'$b_w$ [m]',
        'S_h [m2]': r'$S_h$ [m$^2$]', 'S_v [m2]': r'$S_v$ [m$^2$]',
        'SM_fwd [-]': r'$SM_{fwd}$', 'SM_aft [-]': r'$SM_{aft}$',
        'CLv [-]': r'$C_{Lv}$', 'x_n [m]': r'$x_n$ [m]',
        'y_n [m]': r'$y_n$ [m]', 'z_n [m]': r'$z_n$ [m]',
    }
    lin = [r'\begin{tabular}{lrrrr}', r'\toprule',
           r'Grandeza ' + cab + r' & $\Delta$ final/PRJ-22 [\%] \\',
           r'\midrule']
    for key, rot in rotulos.items():
        r = df_p.loc[key]
        d = 100*(r['final']/r['prj22'] - 1) if abs(r['prj22']) > 1e-12 else np.nan
        lin.append('%s & %s & %s & %s & %s \\\\' % (
            rot, *(fmt(r[c], 3) for c in cols), fmt(d, 2)))
    lin.append(r'$f = W_0/W_{0,\mathrm{PRJ\text{-}22}}$ & 1{,}0000 & %s & %s & -- \\'
               % (fmt(df_p.loc['W0 [kgf]', 'lab02']/w_ref, 4),
                  fmt(df_p.loc['W0 [kgf]', 'final']/w_ref, 4)))
    lin += [r'\bottomrule', r'\end{tabular}']
    open(os.path.join(TEXDIR, 'tab_etapas_grandezas.tex'), 'w',
         encoding='utf-8').write('\n'.join(lin) + '\n')
    print('tabelas LaTeX em %s' % TEXDIR)


def main():
    os.makedirs(RESDIR, exist_ok=True)
    inps = {'prj22': inputs_etapa1('inicial_si'),
            'lab02': inputs_etapa1('otimo_si')}
    inps['partida2'] = inputs_partida2(inps['lab02'])

    print('2a etapa: SLSQP com %d variaveis a partir do Lab 02 + ajustes'
          % len(oc.DV_NAMES))
    model, res, dt = roda_etapa2(inps['partida2'])
    inps['partida2'] = model.build_inputs(model.x0)      # z_n acompanha a asa
    inps['otimo2'] = model.build_inputs(res.x)
    inps['final'] = oc.get_baseline()
    ress = {k: oc.extract(oc.run_designTool(inps[k])) for k, _ in ETAPAS}
    confere_etapa1(ress['prj22'], ress['lab02'])

    print('  %s | n_iter=%d | n_f=%d | n_designTool=%d | %.1f s'
          % (res.message, res.nit, model.n_objfun, model.n_designTool, dt))
    for k, rot in ETAPAS:
        print('  %-26s W0 = %10.1f kgf' % (rot, ress[k]['W0']/G))
    dif = max(abs(inps['otimo2'][n]/inps['final'][n] - 1) for n in oc.DV_NAMES)
    print('  maior diferenca relativa 2a etapa refeita x my_airplane: %.2e' % dif)

    df_dv, df_g, df_p = tabelas(inps, ress)
    df_dv.to_csv(os.path.join(RESDIR, 'etapas_variaveis.csv'))
    df_g.to_csv(os.path.join(RESDIR, 'etapas_restricoes.csv'))
    df_p.to_csv(os.path.join(RESDIR, 'etapas_grandezas.csv'))
    viol = df_g.index[~df_g['atende_final']].tolist()
    print('  aeronave final: %d restricoes, %d ativas, violadas: %s'
          % (len(df_g), int(df_g['ativa_final'].sum()), viol or 'nenhuma'))

    df_h = r3.history_frame(model)
    df_h.to_csv(os.path.join(RESDIR, 'hist2_hist.csv'))
    pd.DataFrame([{
        'sucesso': bool(res.success), 'status': res.message,
        'n_vars': len(oc.DV_NAMES), 'n_iter': int(res.nit),
        'n_objfun': model.n_objfun, 'n_designTool': model.n_designTool,
        'tempo_s': dt, 'W0_partida_kgf': model.W0_ref/G,
        'W0_otimo_kgf': ress['otimo2']['W0']/G,
        'ganho_pct': 100*(1 - ress['otimo2']['W0']/model.W0_ref),
    }]).to_csv(os.path.join(RESDIR, 'hist2_corrida.csv'), index=False)
    r3.fig_variaveis(df_h, os.path.join(RESDIR, 'hist2_variaveis.png'))
    r3.fig_objetivo(df_h, os.path.join(RESDIR, 'hist2_objetivo.png'))
    k = 0
    for titulo, fname, nomes in r3.GRUPO_G:
        k = r3.fig_restricoes(df_h, os.path.join(
            RESDIR, fname.replace('opt_hist_', 'hist2_')), titulo, nomes, k)
    r3.vistas(inps['prj22'], inps['final'],
              os.path.join(RESDIR, 'etapas_vistas.png'),
              rotulos=('PRJ-22 (inicial)', 'final (2ª etapa)'),
              nacele_opt=True)

    grava_tex(df_dv, df_g, df_p, ress['prj22']['W0']/G)


if __name__ == '__main__':
    main()
