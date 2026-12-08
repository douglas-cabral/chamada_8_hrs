'''
Figuras do estudo:
  - resultados/figuras/perfis.png: geometria do Lab 03, dos perfis da asa
    final e dos perfis do Magrinho, com detalhe do bordo de ataque;
  - resultados/figuras/estol_final.png: cl_norm / cl_max ao longo da
    envergadura no estol (asa final, CG dianteiro, trimado).

Uso: python figuras.py
'''

import json
import os

import comum as c                                           # noqa: I001
import numpy as np

import estudo_asa as ea

FIG = os.path.join(c.RES, 'figuras')
TXT, TXT2, GRADE = '#191919', '#666666', '#e5e5e5'
# ordem fixa da paleta categorica de referencia (skill de dataviz)
CORES = {'lab03': '#257de0', 'raiz2_cm06': '#f47230',
         'otim_au1_175': '#00b894', 'ponta2_cm14': '#ee7fac',
         'otim_au1_225': '#008a17'}
ROTULOS = {'lab03': 'Lab 03 (asa entregue)',
           'otim_au1_175': 'otim_au1_175 (raiz da asa final)',
           'otim_au1_225': 'otim_au1_225 (região externa da asa final)',
           'raiz2_cm06': 'raiz2_cm06 (Magrinho, raiz)',
           'ponta2_cm14': 'ponta2_cm14 (Magrinho, externo)'}


def _estilo(ax):
    ax.grid(color=GRADE, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(colors=TXT2, labelsize=8)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)
    for sp in ('left', 'bottom'):
        ax.spines[sp].set_color('#bdbdbd')


def perfis(nomes):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, (a1, a2) = plt.subplots(
        1, 2, figsize=(9.0, 2.7), dpi=200,
        gridspec_kw={'width_ratios': [3, 1.1], 'wspace': 0.18})
    for n in nomes:
        xy, _ = c.geometria(ea.x_de(n))
        for ax in (a1, a2):
            ax.plot(xy[:, 0], xy[:, 1], color=CORES[n], lw=1.4,
                    ls='--' if n in ('raiz2_cm06', 'ponta2_cm14') else '-',
                    label=ROTULOS[n] if ax is a1 else None)
    a1.set_aspect('equal')
    a1.set_xlabel('x/c', color=TXT, fontsize=9)
    a1.set_ylabel('y/c', color=TXT, fontsize=9)
    a1.legend(loc='upper center', bbox_to_anchor=(0.55, -0.32), ncol=2,
              fontsize=7.5, frameon=False)
    a2.set_xlim(-0.005, 0.08)
    a2.set_ylim(-0.055, 0.07)
    a2.set_aspect('equal')
    a2.set_title('Bordo de ataque', fontsize=8, color=TXT2)
    for ax in (a1, a2):
        _estilo(ax)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.93, bottom=0.33)
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, 'perfis.png'))
    plt.close(fig)


def estol_final():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    d = json.load(open(os.path.join(c.RES, 'final.json'), encoding='utf-8'))
    t = d['fwd']['trim']
    dist = t['dist']
    eta = np.array(dist['eta'])
    fig, ax = plt.subplots(figsize=(7.0, 3.6), dpi=200)
    ax.plot(eta, dist['razao'], color='#257de0', lw=2,
            label=r'$c_{\ell,norm}/c_{\ell,max}$ (asa final, estol trimado)')
    ax.axhline(1.0, color='#9c9c9c', lw=0.8, ls=':')
    ax.axvspan(0.68, 1.0, color='#f2f2f2', zorder=0)
    ax.text(0.84, 0.03, 'aileron', transform=ax.get_xaxis_transform(),
            ha='center', fontsize=8, color=TXT2)
    i = int(np.argmax(dist['razao']))
    ax.annotate(('início do estol, η = %.2f' % eta[i]).replace('.', ','),
                (eta[i], 1.0),
                xytext=(-110, -40), textcoords='offset points', fontsize=8,
                color=TXT, arrowprops={'arrowstyle': '-', 'color': TXT2,
                                       'lw': 0.8})
    ax.set_xlabel(r'$\eta = 2y/b$', color=TXT, fontsize=9)
    ax.set_ylabel(r'$c_{\ell,norm}/c_{\ell,max}$', color=TXT, fontsize=9)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.1)
    _estilo(ax)
    ax.legend(loc='lower left', fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'estol_final.png'))
    plt.close(fig)


if __name__ == '__main__':
    perfis(['lab03', 'otim_au1_175', 'otim_au1_225', 'raiz2_cm06',
            'ponta2_cm14'])
    estol_final()
    print('figuras em', FIG)
