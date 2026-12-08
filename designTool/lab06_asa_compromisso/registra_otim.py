'''
Registra o melhor ponto viavel de cada otimizacao Euler (otimiza_euler.py)
como perfil 'otim_au1_XXX' em resultados/perfis_extra.json, para o
estudo_asa.py, e imprime a geometria (espessura no caixao, raio do BA,
arqueamento) ao lado da do Lab 03.

Uso: python registra_otim.py
'''

import glob
import json
import os

import comum as c                                           # noqa: I001 (antes do numpy: fixa 1 thread de BLAS)
import numpy as np

import familia as fa

REG = os.path.join(c.RES, 'perfis_extra.json')


def registra():
    reg = json.load(open(REG, encoding='utf-8')) if os.path.exists(REG) \
        else {}
    novos = {}
    for arq in sorted(glob.glob(os.path.join(c.RES, 'otim_euler',
                                             'au1_*.json'))):
        d = json.load(open(arq, encoding='utf-8'))
        m = d['melhor_viavel']
        if m['k'] < 0:
            continue
        nome = 'otim_au1_%03d' % round(1000*d['au1_min'])
        x = list(m['Al']) + list(m['Au'])
        reg[nome] = x
        novos[nome] = (x, d, m)
    json.dump(reg, open(REG, 'w', encoding='utf-8'), indent=1)
    return reg, novos


def main():
    reg, novos = registra()
    print('%-14s %5s %8s %7s %6s %6s %6s %-20s %7s %7s'
          % ('perfil', 'aval', 'cd_eu', 'cl', 'tc', 'x_tc', 'camb',
             't(.2/.4/.6)', 'rBA_up', 'parcial'))
    for nome, x in [('lab03', c.PERFIS['lab03'])] + \
            [(n, v[0]) for n, v in novos.items()]:
        g = fa.geometria_ok(np.array(x))
        info = novos.get(nome)
        print('%-14s %5s %8s %7s %6.4f %6.3f %6.4f %-20s %7.4f %7s'
              % (nome, info[1]['n_aval'] if info else '-',
                 '%.5f' % info[2]['CD'] if info else '0.05395',
                 '%.4f' % info[2]['CL'] if info else '0.4710',
                 g['tc'], g['x_tc'], g['camber'],
                 '/'.join('%.4f' % t for t in g['t_esp']),
                 x[4]**2/2, info[1]['parcial'] if info else '-'))


if __name__ == '__main__':
    main()
