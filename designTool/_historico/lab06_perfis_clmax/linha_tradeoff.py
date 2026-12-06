'''
Cinco perfis na reta, em coeficientes CST, do Lab 03 ate ponta2_cm14.

Em cada passo: cl_max no XFOIL (Re da estacao externa, M da V2) e cd no
Euler (M = 0,85, cl = 0,471), o mesmo solver do Lab 03. Os extremos do
Euler ja foram medidos em resultados/cruzeiro_euler.csv e sao reaproveitados.

Uso (Windows, nesta pasta): python linha_tradeoff.py
Saida: resultados/linha_tradeoff/resumo.json
'''

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'lab03_perfil', 'airfoil_mod',
                                'airfoil_mod', 'airfoil_mod'))

import airfoil_mod as am                                # noqa: E402
import otimiza_perfil as op                             # noqa: E402
import xfoil_tools as xt                                # noqa: E402
import cruzeiro_euler_windows as eu                     # noqa: E402

AL_PONTA = [-0.2278979878436165, -0.06426292908398529,
            -0.06252330871180742, -0.05541863529375882]
AU_PONTA = [0.24668755124497882, 0.0502239023265057,
            0.456893187925567, 0.38153435838634975]
FRACOES = (0.0, 0.25, 0.5, 0.75, 1.0)
RE_PONTA = 3.0 * op.RE_M
# cd do Euler ja medido nesta maquina, nos extremos
EULER_PRONTO = {
    0.0: {'alpha_deg': 1.789903562774312, 'cl': 0.470876782,
          'cd': 0.0539341948, 'cm': -0.163621661},
    1.0: {'alpha_deg': 1.0885351028524801, 'cl': 0.458474003,
          'cd': 0.132544574, 'cm': -0.278386998},
}
OUT = os.path.join(HERE, 'resultados', 'linha_tradeoff')


def coefs(f):
    Al = (1.0 - f)*np.array(op.AL_LAB03) + f*np.array(AL_PONTA)
    Au = (1.0 - f)*np.array(op.AU_LAB03) + f*np.array(AU_PONTA)
    return Al, Au


def main():
    os.makedirs(OUT, exist_ok=True)
    linhas = []
    for f in FRACOES:
        Al, Au = coefs(f)
        xy, af = op.geometria(list(Al) + list(Au))
        te = op.espessura(xy)
        nome = 'f%03d' % int(round(100*f))
        xt.escreve_dat(xy, os.path.join(OUT, nome + '.dat'), nome)
        t0 = time.time()
        s, _ = xt.clmax(xy, RE_PONTA, op.M_V2)
        print('%-5s clmax=%.3f a %.2f deg  cm0=%.4f  tc=%.3f  (%.0f s)'
              % (nome, s['clmax'], s['alpha_clmax'], s['cm0'],
                 af['max_thickness'], time.time() - t0), flush=True)
        linhas.append({
            'fracao': f, 'nome': nome,
            'Al': [float(v) for v in Al], 'Au': [float(v) for v in Au],
            'clmax': s['clmax'], 'alpha_clmax': s['alpha_clmax'],
            'cm0': s['cm0'], 'stall_captured': s['stall_captured'],
            'tc': float(af['max_thickness']),
            'camber': float(af['max_camber']),
            't_020_040_060': te,
            'Re': RE_PONTA, 'M_xfoil': op.M_V2,
        })

    os.chdir(eu.WORK if os.path.isdir(eu.WORK) else OUT)
    os.makedirs(eu.WORK, exist_ok=True)
    os.chdir(eu.WORK)
    for ln in linhas:
        f = ln['fracao']
        if f in EULER_PRONTO:
            ln['euler'] = EULER_PRONTO[f]
            print('%-5s euler reaproveitado  cd=%.5f' % (ln['nome'],
                  ln['euler']['cd']), flush=True)
            continue
        t0 = time.time()
        a, cl, cd, cm = eu.alpha_para_cl(ln['Al'], ln['Au'])
        ln['euler'] = {'alpha_deg': a, 'cl': cl, 'cd': cd, 'cm': cm}
        print('%-5s euler alpha=%.3f cl=%.4f cd=%.5f (%.0f s)'
              % (ln['nome'], a, cl, cd, time.time() - t0), flush=True)
        _grava(linhas)

    _grava(linhas)
    print('gravado', os.path.join(OUT, 'resumo.json'))


def _grava(linhas):
    with open(os.path.join(OUT, 'resumo.json'), 'w', encoding='utf-8') as f:
        json.dump(linhas, f, indent=2)


if __name__ == '__main__':
    main()
