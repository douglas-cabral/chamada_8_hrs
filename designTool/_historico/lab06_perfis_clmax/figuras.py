'''
Figuras do estudo: geometria dos perfis, cl_max(Re), historico da otimizacao,
varredura de washout e distribuicoes de cl_norm x cl_max no estol.

Uso: python figuras.py   (le resultados/ e grava em resultados/figuras/)
'''

import csv
import glob
import json
import os

os.environ.setdefault('MPLBACKEND', 'Agg')

import numpy as np
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'resultados')
FIG = os.path.join(RES, 'figuras')
LAB03_DAT = os.path.join(HERE, '..', 'AVL_package', 'airfoil_lab03.dat')


def _carrega_perfis(pasta='perfis'):
    out = {'lab03': np.loadtxt(LAB03_DAT)}
    for arq in sorted(glob.glob(os.path.join(RES, pasta, '*.dat'))):
        out[os.path.splitext(os.path.basename(arq))[0]] = np.loadtxt(
            arq, skiprows=1)
    return out


def geometria(pasta='perfis', nome_fig='perfis_geometria.png'):
    import xfoil_tools as xt
    perfis = _carrega_perfis(pasta)
    if len(perfis) == 1:
        return
    perfis['NACA 4412 (ref.)'] = xt.naca_xy('4412')
    fig, axs = plt.subplots(2, 1, figsize=(9, 6.5),
                            gridspec_kw={'height_ratios': [1, 1.3]})
    for ax in axs:
        for nome, xy in perfis.items():
            ref = nome == 'lab03'
            ax.plot(xy[:, 0], xy[:, 1], lw=2.2 if ref else 1.2,
                    color='k' if ref else None,
                    ls='--' if nome.startswith('NACA') else '-',
                    label='Lab 03' if ref else nome)
        ax.set_aspect('equal')
        ax.set_xlabel('x/c')
        ax.set_ylabel('y/c')
        ax.grid(alpha=0.3)
    axs[1].set_xlim(-0.01, 0.25)
    axs[1].set_title('Zoom no bordo de ataque', fontsize=9)
    axs[0].legend(fontsize=8, ncol=4, loc='lower center',
                  bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, nome_fig), dpi=200)
    plt.close(fig)


def curvas():
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for arq in sorted(glob.glob(os.path.join(RES, 'curvas', '*.json'))):
        d = json.load(open(arq, encoding='utf-8'))
        c = sorted(d['casos'], key=lambda c: c['Re'])
        nome = d['nome']
        ax.semilogx([k['Re'] for k in c], [k['clmax'] for k in c], 'o-',
                    color='k' if nome == 'airfoil_lab03' else None,
                    lw=2.2 if nome == 'airfoil_lab03' else 1.2,
                    label='Lab 03' if nome == 'airfoil_lab03' else nome)
    ax.set_xlabel('Re (V2, M = 0,253)')
    ax.set_ylabel(r'$c_{\ell,max}$ (XFOIL)')
    ax.grid(alpha=0.3, which='both')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'clmax_Re.png'), dpi=200)
    plt.close(fig)


def historico(pasta='perfis', nome_fig='historico_otimizacao.png'):
    arqs = sorted(glob.glob(os.path.join(RES, pasta, '*_historico.csv')))
    if not arqs:
        return
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for arq in arqs:
        nome = os.path.basename(arq).replace('_historico.csv', '')
        rows = list(csv.DictReader(open(arq, encoding='utf-8')))
        ax.plot([int(r['geracao']) for r in rows],
                [float(r['clmax']) for r in rows], '.-', label=nome)
    ax.set_xlabel('Geração')
    ax.set_ylabel(r'$c_{\ell,max}$ do melhor indivíduo')
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, nome_fig), dpi=200)
    plt.close(fig)


def washout(alvo=1.303953078473012):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for arq in sorted(glob.glob(os.path.join(RES, 'asa', '*.json'))):
        d = json.load(open(arq, encoding='utf-8'))
        v = sorted(d['varredura'], key=lambda r: r['washout_deg'])
        son = d.get('criterio') == 'sonico'
        ax.plot([r['washout_deg'] for r in v], [r['CLmax'] for r in v],
                'o--' if son else 'o-', ms=3,
                label=d['config'] + (' (sônico)' if son else ''))
    ax.axhline(alvo, color='k', ls='--', lw=1)
    ax.text(ax.get_xlim()[0], alvo, '  alvo 1,304 (designTool)', va='bottom',
            fontsize=8)
    ax.set_xlabel('Washout na ponta [°]')
    ax.set_ylabel(r'$C_{L,max}$ (CG dianteiro, trimado)')
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'washout_CLmax.png'), dpi=200)
    plt.close(fig)


def distribuicoes():
    for arq in sorted(glob.glob(os.path.join(RES, 'asa', '*.json'))):
        d = json.load(open(arq, encoding='utf-8'))
        e = d['escolha']
        if e is None:
            continue
        fig, axs = plt.subplots(1, 2, figsize=(11, 4))
        for ax, cg in zip(axs, ('fwd', 'aft')):
            dist = e[cg]['trim']['dist']
            eta = np.array(dist['eta'])
            ax.plot(eta, dist['cl_norm'], label=r'$c_{\ell,norm}$ no estol')
            ax.plot(eta, dist['clmax_lim'], 'k--',
                    label=r'$c_{\ell,max}$ do perfil (Re local)')
            ax.plot(eta, dist['cl'], ':', label=r'$c_\ell$')
            ax.axvline(e[cg]['trim']['eta_estol'], color='r', lw=0.8)
            ax.set_title('%s, trimado: C_Lmax = %.3f (washout %.1f°)'
                         % ('CG dianteiro' if cg == 'fwd' else 'CG traseiro',
                            e[cg]['trim']['CLmax'], e['washout_deg']),
                         fontsize=10)
            ax.set_xlabel(r'$\eta = 2y/b$')
            ax.grid(alpha=0.3)
        axs[0].set_ylabel('coeficiente de sustentação da seção')
        axs[0].legend(fontsize=8)
        fig.tight_layout()
        tag = os.path.splitext(os.path.basename(arq))[0]
        fig.savefig(os.path.join(FIG, 'estol_%s.png' % tag), dpi=200)
        plt.close(fig)


def final():
    arq = os.path.join(RES, 'final.json')
    if not os.path.exists(arq):
        return
    d = json.load(open(arq, encoding='utf-8'))
    crits = [c for c in ('xfoil', 'sonico') if c in d]
    fig, axs = plt.subplots(1, len(crits), figsize=(5.5*len(crits) + 1, 4),
                            sharey=True, squeeze=False)
    axs = axs[0]
    for ax, crit in zip(axs, crits):
        r = d[crit]['fwd']['trim']
        dist = r['dist']
        eta = np.array(dist['eta'])
        ax.plot(eta, dist['cl_norm'], label=r'$c_{\ell,norm}$ no estol')
        ax.plot(eta, dist['clmax_lim'], 'k--',
                label=r'limite $c_{\ell,max}$ (Re local)')
        ax.plot(eta, dist['cl'], ':', label=r'$c_\ell$')
        ax.axvline(r['eta_estol'], color='r', lw=0.8)
        ax.axvline(21.01/31.84, color='0.6', lw=0.8, ls='-.')
        ax.set_title('critério %s: $C_{L,max}$ = %.3f, $\\delta_e$ = %.1f°'
                     % ('Lab 04 (XFOIL)' if crit == 'xfoil' else 'sônico',
                        r['CLmax'], r['delta_e_deg']), fontsize=10)
        ax.set_xlabel(r'$\eta = 2y/b$')
        ax.grid(alpha=0.3)
    axs[0].set_ylabel('coeficiente de sustentação da seção')
    axs[0].legend(fontsize=8)
    fig.suptitle('%s, washout %.0f° — CG dianteiro, trimado\n(linha '
                 'traço-ponto: início do perfil de ponta)'
                 % (d['config'], d['washout_deg']), fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'estol_final.png'), dpi=200)
    plt.close(fig)


def main():
    os.makedirs(FIG, exist_ok=True)
    final()
    geometria()
    geometria('perfis_v2', 'perfis_geometria_v2.png')
    curvas()
    historico()
    historico('perfis_v2', 'historico_otimizacao_v2.png')
    washout()
    distribuicoes()
    print('figuras em', FIG)


if __name__ == '__main__':
    main()
