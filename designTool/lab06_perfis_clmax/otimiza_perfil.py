'''
Reotimizacao do perfil do Lab 03 para cl_max em baixa velocidade (XFOIL).

Problema (por estacao da asa):

    max   cl_max(Re_estacao, M_V2 = 0,253)          [XFOIL, viscoso]
    w.r.t. Au(4), Al(4)       CST com N1 = 0,5 e N2 = 1, como no Lab 03
    s.t.  (t/c)_max >= (t/c) do perfil do Lab 03 = 0,1220
          cm0 >= CM_LIM       (cm em alpha = 0 no XFOIL, mesmo Re/M)
          Au em [0,05; 0,50]  (Au_lower = 0,05 do Lab 03 mantido)
          Al em [-0,40; 0,15] (Al_upper = -0,05 do Lab 03 aliviado: o
                               intradorso concavo atras e o recurso classico
                               de alta sustentacao e era proibido no Lab 03)

O ponto de partida e o perfil do Lab 03 (ajuste CST exato, erro 1e-13).
Otimizador: evolucao diferencial (scipy) com restricoes por penalidade; o
cl_max do XFOIL e ruidoso e as vezes nao converge, por isso nao se usa
gradiente. Durante a busca usa-se xfoil_tools.clmax_rapido; o perfil final e
reavaliado com o procedimento completo em todos os Re da asa.

O limite de cm0 e o que segura o arqueamento: sem ele o otimizador vai para
perfis muito arqueados, que exigem mais carga negativa na EH (menor C_Lmax
trimado e mais arrasto de trimagem em cruzeiro). O cruzeiro transonico NAO e
avaliado aqui (o solver Euler do Lab 03 so roda no Windows) - ver
cruzeiro_euler_windows.py.

Formulacao v2 (casos '*2_*', saidas em resultados/perfis_v2/)
-------------------------------------------------------------
A v1 acima estava subrestrita: o otimizador fez perfis em gota (nariz
bulboso com Au1 ~ 0,48, espessura maxima a 11% da corda e ~5% de espessura
em 60% da corda), com cl_max ~3 no XFOIL. A v2 corrige isso:

    s.t.  t(x/c) >= t do perfil do Lab 03 em x/c = 0,2 | 0,4 | 0,6
                    (0,1046 | 0,1177 | 0,1066, espessura vertical) - protege
                    o caixao de longarinas e o tanque (20-60% da corda)
          cm0 >= CM_LIM
          Al_upper = -0,05 e Au_lower = 0,05 (batentes do professor, Lab 03)
          Au1 em [0,05; 0,25] e Al1 em [-0,25; -0,05] (limitam o raio do
                    bordo de ataque; Lab 03: 0,125/-0,232, NACA 4412:
                    0,195/-0,145)
          Au2..4 em [0,05; 0,50], Al2..4 em [-0,40; -0,05]

Uso: python otimiza_perfil.py <caso> [--maxiter N] [--proc P]
     casos em CASOS abaixo; saidas em resultados/perfis/<caso>.* (v1) ou
     resultados/perfis_v2/<caso>.* (v2)
'''

import csv
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
from scipy.optimize import differential_evolution

import airfoil_mod as am
import xfoil_tools as xt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'resultados', 'perfis')
OUT_V2 = os.path.join(HERE, 'resultados', 'perfis_v2')

M_V2 = 0.25274924699440315          # lab04 resultados_comum/ponto_projeto.json
RE_M = 5813912.058924929            # Re por metro na V2

# perfil do Lab 03 (AVL_package/airfoil_lab03.dat) em CST, ajuste exato
AU_LAB03 = [0.12500009, 0.06519291, 0.25440676, 0.14671492]
AL_LAB03 = [-0.23215128, -0.0790825, -0.29435541, -0.04999951]
TC_MIN = 0.1220                     # (t/c)_max do perfil do Lab 03 (cstfoil)

LIM_AU = (0.05, 0.50)
LIM_AL = (-0.40, 0.15)
X_CST = (1 - np.cos(np.linspace(0, 1, 81)*np.pi))/2   # igual ao Lab 03

# v2: batentes do professor (Al_upper = -0,05, Au_lower = 0,05) e raio do BA
# limitado por Au1/Al1; ordem de x = [Al1..Al4, Au1..Au4]
LIMS_V2 = [(-0.25, -0.05)] + [(-0.40, -0.05)]*3 + \
          [(0.05, 0.25)] + [(0.05, 0.50)]*3
X_ESP = (0.2, 0.4, 0.6)
T_ESP_LAB03 = (0.10463, 0.11766, 0.10655)  # espessura vertical do Lab 03

# caso -> (corda de referencia [m], cm_lim, versao da formulacao)
CASOS = {
    'raiz_cm06':   (10.0221, -0.06, 1),
    'raiz_cm10':   (10.0221, -0.10, 1),
    'ponta_cm10':  (3.0,     -0.10, 1),
    'ponta_cm14':  (3.0,     -0.14, 1),
    'unico_cm08':  (5.0,     -0.08, 1),
    'unico_cm10':  (5.0,     -0.10, 1),
    'raiz2_cm06':  (10.0221, -0.06, 2),
    'raiz2_cm10':  (10.0221, -0.10, 2),
    'ponta2_cm10': (3.0,     -0.10, 2),
    'ponta2_cm14': (3.0,     -0.14, 2),
}


def geometria(x):
    Au, Al = list(x[4:]), list(x[:4])
    af = am.cstfoil(Au, Al, X_CST)
    # cstfoil devolve intradorso primeiro; o XFOIL e o AVL aceitam as duas
    # ordens (verificado), mas grava-se no padrao extradorso primeiro
    xy = np.column_stack([af['x_coord'], af['y_coord']])[::-1]
    return xy, af


def espessura(xy, xs=X_ESP):
    '''Espessura vertical do perfil nas posicoes xs.'''
    i = int(np.argmin(xy[:, 0]))
    a, b = xy[:i + 1][::-1], xy[i:]
    a = a[np.argsort(a[:, 0])]
    b = b[np.argsort(b[:, 0])]
    return [float(abs(np.interp(x, a[:, 0], a[:, 1])
                      - np.interp(x, b[:, 0], b[:, 1]))) for x in xs]


def avalia(x, Re, cm_lim, versao=1):
    '''(f, info) para a evolucao diferencial. x = [Al(4), Au(4)].'''
    xy, af = geometria(x)
    t = float(af['max_thickness'])
    info = {'tc': t, 'camber': float(af['max_camber'])}
    if versao == 2:
        te = espessura(xy)
        info['t_esp'] = te
        pen = 20.0*sum(max(0.0, tr - tt) for tr, tt in zip(T_ESP_LAB03, te))
    else:
        pen = 20.0*max(0.0, TC_MIN - t)
    if pen > 0.2:                       # muito fino: nem chama o XFOIL
        return 1.0 + pen, info
    s = xt.clmax_rapido(xy, Re, M_V2)
    info.update({'clmax': s['clmax'], 'cm0': s['cm0'],
                 'alpha_clmax': s['alpha_clmax']})
    if not np.isfinite(s['clmax']) or not np.isfinite(s['cm0']):
        return 1.0 + pen, info
    pen += 5.0*max(0.0, cm_lim - s['cm0'])
    return -s['clmax'] + pen, info


# sementes arqueadas (ajustes CST dos NACA 4412 e 6412 gerados pelo XFOIL)
SEMENTES = [
    [-0.1454, 0.0098, -0.0646, 0.0159, 0.1950, 0.3123, 0.2156, 0.2928],
    [-0.1330, 0.0901, -0.0265, 0.0927, 0.2075, 0.3927, 0.2535, 0.3700],
]


def populacao_inicial(lims, popsize, semente, dx=0.08):
    '''Perfil do Lab 03 + perturbacoes uniformes de +-dx em torno dele, mais
    as sementes arqueadas e misturas Lab 03 / semente. Evita os perfis
    absurdos de um hipercubo latino nos batentes inteiros (o XFOIL leva ate
    2 min para desistir deles) e mantem o carater de REotimizacao.'''
    rng = np.random.default_rng(semente)
    lo = np.array([l[0] for l in lims])
    hi = np.array([l[1] for l in lims])
    x0 = np.clip(np.array(AL_LAB03 + AU_LAB03), lo, hi)
    n = popsize*len(lims)
    pop = [x0]
    for sd in SEMENTES:
        sd = np.clip(np.array(sd), lo, hi)
        pop.append(sd)
        for t in (0.25, 0.5, 0.75):
            pop.append(x0 + t*(sd - x0))
    while len(pop) < n:
        pop.append(np.clip(x0 + rng.uniform(-dx, dx, len(lims)), lo, hi))
    return np.array(pop[:n])


class Objetivo:
    def __init__(self, Re, cm_lim, versao=1):
        self.Re, self.cm_lim, self.versao = Re, cm_lim, versao

    def __call__(self, x):
        return avalia(x, self.Re, self.cm_lim, self.versao)[0]


def otimiza(caso, maxiter=30, popsize=10, processos=8, semente=1):
    corda, cm_lim, versao = CASOS[caso]
    Re = RE_M*corda
    out_dir = OUT_V2 if versao == 2 else OUT
    os.makedirs(out_dir, exist_ok=True)
    x0 = np.array(AL_LAB03 + AU_LAB03)
    lims = LIMS_V2 if versao == 2 else [LIM_AL]*4 + [LIM_AU]*4
    x0 = np.clip(x0, [l[0] for l in lims], [l[1] for l in lims])
    f0, i0 = avalia(x0, Re, cm_lim, versao)
    print('[%s] Re=%.3e cm_lim=%.2f | Lab 03: clmax=%.4f cm0=%.4f t/c=%.4f'
          % (caso, Re, cm_lim, i0.get('clmax', np.nan), i0.get('cm0', np.nan),
             i0['tc']), flush=True)

    hist = []
    t0 = time.time()
    obj = Objetivo(Re, cm_lim, versao)

    def cb(xk, convergence=None):
        f, inf = avalia(xk, Re, cm_lim, versao)
        hist.append({'geracao': len(hist) + 1, 'f': f,
                     'clmax': inf.get('clmax'), 'cm0': inf.get('cm0'),
                     'tc': inf['tc'], 'camber': inf['camber'],
                     'tempo_s': time.time() - t0})
        te = inf.get('t_esp')
        print('  ger %2d  clmax=%.4f cm0=%+.4f t/c=%.4f camber=%.4f%s  (%.0f s)'
              % (len(hist), inf.get('clmax', np.nan), inf.get('cm0', np.nan),
                 inf['tc'], inf['camber'],
                 '  t(.2/.4/.6)=%.3f/%.3f/%.3f' % tuple(te) if te else '',
                 time.time() - t0), flush=True)

    with Pool(processos) as pool:
        res = differential_evolution(
            obj, lims, maxiter=maxiter, tol=1e-4,
            mutation=(0.5, 1.0), recombination=0.7, seed=semente,
            polish=False, init=populacao_inicial(lims, popsize, semente),
            updating='deferred', workers=pool.map, callback=cb)

    x = res.x
    xy, af = geometria(x)
    s, _ = xt.clmax(xy, Re, M_V2)
    out = {'caso': caso, 'versao': versao, 'Re': Re, 'corda_ref_m': corda,
           'cm_lim': cm_lim, 'limites': [list(l) for l in lims],
           't_esp': espessura(xy), 't_esp_lab03': list(T_ESP_LAB03),
           'Al': x[:4].tolist(), 'Au': x[4:].tolist(),
           'tc': float(af['max_thickness']),
           'x_tc': float(af['x_max_thickness']),
           'camber': float(af['max_camber']),
           'x_camber': float(af['x_max_camber']),
           'clmax_completo': s['clmax'], 'cm0_completo': s['cm0'],
           'alpha_clmax': s['alpha_clmax'], 'alpha_zl': s['alpha_zl'],
           'lab03': {'clmax_rapido': i0.get('clmax'), 'cm0': i0.get('cm0'),
                     'tc': i0['tc']},
           'n_aval': int(res.nfev), 'geracoes': int(res.nit),
           'tempo_s': time.time() - t0, 'mensagem': str(res.message)}
    with open(os.path.join(out_dir, caso + '.json'), 'w',
              encoding='utf-8') as f:
        json.dump(out, f, indent=2)
    with open(os.path.join(out_dir, caso + '_historico.csv'), 'w', newline='',
              encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(hist[0].keys()))
        w.writeheader()
        w.writerows(hist)
    xt.escreve_dat(xy, os.path.join(out_dir, caso + '.dat'), caso)
    print('[%s] final: clmax=%.4f cm0=%.4f t/c=%.4f camber=%.4f@%.2f '
          '(%d aval., %.0f s)'
          % (caso, s['clmax'], s['cm0'], out['tc'], out['camber'],
             out['x_camber'], res.nfev, out['tempo_s']), flush=True)
    return out


if __name__ == '__main__':
    caso = sys.argv[1]
    mi = int(sys.argv[sys.argv.index('--maxiter') + 1]) \
        if '--maxiter' in sys.argv else 30
    pr = int(sys.argv[sys.argv.index('--proc') + 1]) \
        if '--proc' in sys.argv else 8
    otimiza(caso, maxiter=mi, processos=pr)
