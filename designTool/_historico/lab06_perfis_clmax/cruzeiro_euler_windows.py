'''
Verificacao do CRUZEIRO TRANSONICO dos perfis reotimizados, com o mesmo
solver Euler, malha e ponto de projeto do Lab 03 (M = 0,85, cl_ref = 0,4710).

*** So roda no Windows ***: usa o eulerblock.exe de
lab03_perfil/eulerblock/package/eulerblock/. No macOS o .exe nao executa e o
modulo euler_f2py nao veio no pacote - por isso esta verificacao nao foi
feita junto com a reotimizacao.

Para cada perfil (o do Lab 03 e cada resultados/perfis/<caso>.json) procura
o alpha que da cl = cl_ref (tres sondas + secante, como o find_alpha.py do
Lab 03) e grava cd e cm. O criterio de aceitacao sugerido e o cd de onda nao
piorar muito em relacao ao perfil do Lab 03 (cd = 0,0516 no relatorio).

Uso (Windows, a partir desta pasta):  python cruzeiro_euler_windows.py
Saida: resultados/cruzeiro_euler.csv
'''

import csv
import glob
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EB_PATH = os.path.abspath(os.path.join(HERE, '..', 'lab03_perfil',
                                       'eulerblock', 'package'))
sys.path.insert(0, EB_PATH)
from eulerblock import euler_mod as eb                     # noqa: E402

import otimiza_perfil as op                                 # noqa: E402

CL_REF = 0.470976947932197
MACH = 0.85
# solver/malha do single_run.py do Lab 03
ORDER, ITER, DT, CFL, LOCAL_DT, RES_NK, RES_TOL = 2, 20000, 1e-3, 0.2, 1, \
    1e-4, 1e-6
NCHORD, NJ, S0 = 31, 49, 0.5e-2
WORK = os.path.join(HERE, '_euler_tmp')
SAIDA = os.path.join(HERE, 'resultados', 'cruzeiro_euler.csv')


def roda(Al, Au, alpha_deg, reinit):
    t0 = time.time()
    r = eb.run_cst(Al, Au, NCHORD, np.radians(alpha_deg), MACH, 1.4, ORDER,
                   ITER, DT, CFL, LOCAL_DT, RES_NK, RES_TOL, reinit,
                   adj_funcs=[], plot=False, NJ=NJ, s0=S0)
    print('  sonda alpha=%.2f cl=%.4f cd=%.5f (%.0f s)'
          % (alpha_deg, r['CL'], r['CD'], time.time() - t0), flush=True)
    return float(r['CL']), float(r['CD']), float(r['CM'])


def alpha_para_cl(Al, Au):
    # Em torno do alpha de projeto do Lab 03. Alpha negativo neste Mach
    # nao converge no Euler (o residuo oscila e estoura as 20 mil iteracoes).
    pts = []
    for k, a in enumerate((0.0, 1.0, 2.0)):
        pts.append((a,) + roda(Al, Au, a, 0 if k == 0 else 1))
    a = np.array([p[0] for p in pts])
    cl = np.array([p[1] for p in pts])
    alvo = float(np.polyval(np.polyfit(cl, a, 1), CL_REF))
    for _ in range(3):
        cl1, cd1, cm1 = roda(Al, Au, alvo, 0)
        pts.append((alvo, cl1, cd1, cm1))
        if abs(cl1 - CL_REF) < 5e-4:
            break
        j = int(np.argmin([abs(p[1] - CL_REF) for p in pts[:-1]]))
        a0, c0 = pts[j][0], pts[j][1]
        alvo = alvo - (cl1 - CL_REF)*(alvo - a0)/(cl1 - c0)
    return pts[-1]


ADOTADOS = ('raiz2_cm06', 'ponta2_cm14')


def _perfis(so_adotados):
    perfis = [('lab03', op.AL_LAB03, op.AU_LAB03)]
    pasta = 'perfis_v2' if so_adotados else 'perfis'
    for arq in sorted(glob.glob(os.path.join(HERE, 'resultados', pasta,
                                             '*.json'))):
        d = json.load(open(arq, encoding='utf-8'))
        if so_adotados and d['caso'] not in ADOTADOS:
            continue
        perfis.append((d['caso'], d['Al'], d['Au']))
    return perfis


def main():
    so_adotados = '--adotados' in sys.argv
    os.makedirs(WORK, exist_ok=True)
    os.chdir(WORK)                       # o euler_mod escreve na pasta atual
    perfis = _perfis(so_adotados)
    linhas = []
    for nome, Al, Au in perfis:
        t0 = time.time()
        a, cl, cd, cm = alpha_para_cl(Al, Au)
        print('%-12s alpha=%.3f cl=%.4f cd=%.5f cm=%.4f (%.0f s)'
              % (nome, a, cl, cd, cm, time.time() - t0), flush=True)
        linhas.append({'perfil': nome, 'alpha_deg': a, 'cl': cl, 'cd': cd,
                       'cm': cm})
    cd0 = linhas[0]['cd']
    for ln in linhas:
        ln['cd_rel_lab03'] = ln['cd']/cd0 - 1.0
    os.makedirs(os.path.dirname(SAIDA), exist_ok=True)
    with open(SAIDA, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(linhas[0].keys()))
        w.writeheader()
        w.writerows(linhas)
    print('gravado', SAIDA)


if __name__ == '__main__':
    main()
