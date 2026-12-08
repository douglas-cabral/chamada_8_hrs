'''
Junta o estudo da asa (AVL) com o cruzeiro dos perfis (Euler) e monta a
frente de Pareto C_Lmax trimado x arrasto de onda.

Indicador de cruzeiro da asa: cd do Euler (M 0,85, cl_ref) ponderado pela
area EXPOSTA (y >= 2,98 m) que cada perfil governa - o AVL interpola a linha
media linearmente entre y = 2,98 m (perfil da raiz) e y = 21,01 m (perfil
externo), o que da peso 0,43 ao perfil da raiz e 0,57 ao externo. E um
indicador relativo (o Euler 2D em M 0,85 sem enflechamento e a convencao do
Lab 03), comparado com o da asa entregue (Lab 03 em toda a asa).

Referencias de C_Lmax (diagrama V-n da Atividade 06, inicio do cruzeiro):
  1,085 -> V_A = V_D ; 1,262 -> V_A = V_C ; 1,304 -> C_Lmax do designTool.

Uso: python pareto.py
Saidas: resultados/pareto.csv, resultados/figuras/pareto.png
'''

import csv
import glob
import json
import os

import comum as c                                           # noqa: I001 (antes do numpy: fixa 1 thread de BLAS)
import numpy as np

import avaliador as av
import estudo_asa as ea

PESO_RAIZ = 0.430
CL_VA_VD = 1.0847
CL_VA_VC = 1.2620
CL_DT = 1.303953078473012
CD_LIM = 1.01*0.02084              # CD de cruzeiro da asa do Lab 04 + 1%


def tabela():
    linhas = []
    cache = av._le(av.CACHE_EU)
    for arq in sorted(glob.glob(os.path.join(ea.OUT, '*.json'))):
        r = json.load(open(arq, encoding='utf-8'))
        if not r.get('ok'):
            continue
        cds = []
        for n in (r['raiz'], r['ponta']):
            e = cache.get(av.chave(ea.x_de(n)))
            cds.append(e['cd'] if e else np.nan)
        cd_asa = PESO_RAIZ*cds[0] + (1 - PESO_RAIZ)*cds[1]
        linhas.append({'raiz': r['raiz'], 'ponta': r['ponta'],
                       'washout_deg': r['washout_deg'],
                       'iw_deg': r['iw_deg'], 'it_deg': r['it_deg'],
                       'CLmax_trim': r['CLmax_trim'],
                       'CLmax_livre': r['CLmax_livre'],
                       'eta_estol': r['eta_estol'],
                       'delta_e_estol_deg': r['delta_e_estol_deg'],
                       'CD_cr_avl': r['CD_cr'], 'e_cr': r['e_cr'],
                       'cd_eu_raiz': cds[0], 'cd_eu_ponta': cds[1],
                       'cd_eu_asa': cd_asa})
    cd0 = av.avalia_euler({'lab03': c.PERFIS['lab03']},
                          verbose=False)['lab03']['cd']
    for ln in linhas:
        ln['dcd_onda_pct'] = 100*(ln['cd_eu_asa']/cd0 - 1)
    # admissivel: CD de cruzeiro do AVL ate 1% acima do da asa do Lab 04
    # (mesma restricao do configuracao_final.py)
    for ln in linhas:
        ln['admissivel'] = ln['CD_cr_avl'] <= CD_LIM
    # frente de Pareto entre as admissiveis: maior C_Lmax para cada nivel de
    # arrasto de onda
    ordem = sorted((ln for ln in linhas if ln['admissivel']),
                   key=lambda d: (d['dcd_onda_pct'], -d['CLmax_trim']))
    melhor = -np.inf
    for ln in linhas:
        ln['pareto'] = False
    for ln in ordem:
        ln['pareto'] = ln['CLmax_trim'] > melhor + 1e-6
        melhor = max(melhor, ln['CLmax_trim'])
    return linhas


def figura(linhas, arquivo, final=None):
    """Frente de Pareto com eixo x quebrado (a asa do Magrinho fica em
    ~+130%, longe das demais). Pontos cheios: CD de cruzeiro do AVL dentro do
    limite; vazados: acima do limite. final = (raiz, ponta, washout)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    AZUL, LARANJA, AQUA = '#257de0', '#f47230', '#00b894'
    TXT, TXT2, GRADE, REF = '#191919', '#666666', '#e5e5e5', '#9c9c9c'

    def grupo(ln):
        if ln['raiz'] == 'lab03' and ln['ponta'] == 'lab03':
            return 'entregue'
        if ln['raiz'] == 'raiz2_cm06' and ln['ponta'] == 'ponta2_cm14':
            return 'magrinho'
        return 'compromisso'

    fig, (ax, ax2) = plt.subplots(
        1, 2, sharey=True, figsize=(8.6, 5.4), dpi=200,
        gridspec_kw={'width_ratios': [5, 1], 'wspace': 0.06})
    grupos = (('compromisso', AQUA, 'Asas de compromisso (perfis novos)'),
              ('entregue', AZUL, 'Asa entregue (perfil do Lab 03)'),
              ('magrinho', LARANJA, 'Asa do Magrinho'))
    for eixo in (ax, ax2):
        for g, cor, rot in grupos:
            for adm in (True, False):
                pts = [ln for ln in linhas if grupo(ln) == g
                       and ln['admissivel'] == adm]
                if not pts:
                    continue
                eixo.scatter([p['dcd_onda_pct'] for p in pts],
                             [p['CLmax_trim'] for p in pts], s=36,
                             facecolor=cor if adm else 'white',
                             edgecolor=cor if not adm else 'white',
                             linewidth=1.2 if not adm else 1.0, zorder=3,
                             label=rot if (adm and eixo is ax) else None)
        for y in (CL_VA_VD, CL_VA_VC, CL_DT):
            eixo.axhline(y, color=REF, lw=0.8, ls=':', zorder=1)
        eixo.grid(color=GRADE, lw=0.6)
        eixo.set_axisbelow(True)
        eixo.tick_params(colors=TXT2, labelsize=8)
        for sp in ('top', 'right'):
            eixo.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            eixo.spines[sp].set_color('#bdbdbd')
    ax.scatter([], [], s=36, facecolor='white', edgecolor=TXT2,
               linewidth=1.2, label='CD de cruzeiro (AVL) acima do limite')
    par = sorted((ln for ln in linhas if ln['pareto']
                  and ln['dcd_onda_pct'] < 60),
                 key=lambda d: d['dcd_onda_pct'])
    ax.step([p['dcd_onda_pct'] for p in par], [p['CLmax_trim'] for p in par],
            where='post', color=TXT2, lw=1.1, ls='--', zorder=2,
            label='Frente de Pareto (admissíveis)')
    if final:
        fl = [ln for ln in linhas if (ln['raiz'], ln['ponta']) == final[:2]
              and abs(ln['washout_deg'] - final[2]) < 1e-6]
        if fl:
            p = fl[0]
            ax.scatter([p['dcd_onda_pct']], [p['CLmax_trim']], s=160,
                       facecolor='none', edgecolor=TXT, linewidth=1.6,
                       zorder=4)
            ax.annotate('Asa final\n%s + %s, %.0f°'
                        % (p['raiz'], p['ponta'], p['washout_deg']),
                        (p['dcd_onda_pct'], p['CLmax_trim']),
                        xytext=(-118, 22), textcoords='offset points',
                        fontsize=8, color=TXT,
                        arrowprops={'arrowstyle': '-', 'color': TXT2,
                                    'lw': 0.8})
    # rotulos das referencias em regioes sem pontos (canto esquerdo para as
    # duas de cima; meio do grafico para V_A = V_D, onde a esquerda tem a
    # asa entregue)
    for y, rot, xr in ((CL_VA_VD, r'$V_A = V_D$ (início do cruzeiro)', 0.47),
                       (CL_VA_VC, r'$V_A = V_C$', 0.015),
                       (CL_DT, r'$C_{L,max}$ do designTool (1,304)', 0.015)):
        ax.text(xr, y + 0.003, rot, fontsize=7.5, color=TXT2,
                transform=ax.get_yaxis_transform(), ha='left', va='bottom')
    ax.set_xlim(-2, 36)
    mg = [ln['dcd_onda_pct'] for ln in linhas if grupo(ln) == 'magrinho']
    c0 = np.mean(mg) if mg else 129
    ax2.set_xlim(c0 - 4, c0 + 4)
    ax2.spines['left'].set_visible(False)
    ax2.tick_params(left=False)
    d = 0.012
    kw = dict(transform=ax.transAxes, color='#bdbdbd', clip_on=False, lw=0.8)
    ax.plot((1 - d, 1 + d), (-d, d), **kw)
    kw['transform'] = ax2.transAxes
    ax2.plot((-5*d, 5*d), (-d, d), **kw)
    ax.set_ylabel(r'$C_{L,max}$ trimado (CG dianteiro, AVL)', color=TXT,
                  fontsize=9)
    fig.supxlabel('Arrasto de onda da asa em relação ao Lab 03 [%]  '
                  r'($c_d$ do Euler em M 0,85, ponderado pela área exposta)',
                  color=TXT, fontsize=9)
    ax.legend(loc='lower right', fontsize=7.5, frameon=False)
    fig.subplots_adjust(left=0.08, right=0.98, top=0.97, bottom=0.12)
    os.makedirs(os.path.dirname(arquivo), exist_ok=True)
    fig.savefig(arquivo)
    plt.close(fig)


def main():
    linhas = tabela()
    os.makedirs(c.RES, exist_ok=True)
    with open(os.path.join(c.RES, 'pareto.csv'), 'w', newline='',
              encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(linhas[0].keys()))
        w.writeheader()
        w.writerows(linhas)
    fin = None
    arq_fin = os.path.join(c.RES, 'final.json')
    if os.path.exists(arq_fin):
        d = json.load(open(arq_fin, encoding='utf-8'))
        fin = (d['raiz'], d['ponta'], d['washout_deg'])
    figura(linhas, os.path.join(c.RES, 'figuras', 'pareto.png'), fin)
    print('%-22s %-22s %5s %7s %8s %6s %7s %s'
          % ('raiz', 'ponta', 'eps', 'CLmax', 'CD_avl', 'e', 'donda%',
             'pareto'))
    for ln in sorted(linhas, key=lambda d: d['dcd_onda_pct']):
        print('%-22s %-22s %5.1f %7.4f %8.5f %6.3f %+6.1f%% %s'
              % (ln['raiz'], ln['ponta'], ln['washout_deg'],
                 ln['CLmax_trim'], ln['CD_cr_avl'], ln['e_cr'],
                 ln['dcd_onda_pct'], '*' if ln['pareto'] else ''))


if __name__ == '__main__':
    main()
