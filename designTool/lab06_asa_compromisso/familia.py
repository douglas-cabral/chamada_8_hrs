'''
Familia de perfis entre o Lab 03 (otimizado para o cruzeiro no Euler) e um
perfil do Magrinho (otimizado para cl_max no XFOIL), em CST:

    x(tf, tr) = x_lab03 + tf*D_frente + tr*D_tras,   D = x_mag - x_lab03

D_frente: coeficientes 1 e 2 de cada superficie (bordo de ataque e dianteira:
pesos de Bernstein (1-x)^3 e x(1-x)^2);
D_tras:   coeficientes 3 e 4 (metade traseira e bordo de fuga).

O Lab 03 (relatorio, Atividade 6) mostrou que a reducao do arrasto de onda
esta na metade traseira, e a dianteira fica livre para a baixa velocidade.
A familia separa as duas alavancas. Como a espessura e linear nos
coeficientes CST e os dois extremos respeitam t >= t_Lab03 em 20/40/60% e os
batentes do professor, toda combinacao convexa tambem respeita os batentes;
a espessura de cada ponto e conferida mesmo assim (tf != tr nao e convexa).

Uso: python familia.py <perfil_mag> [--grade 0,0.25,0.5,0.75,1]
Saida: resultados/familia_<perfil_mag>.json
'''

import json
import os
import sys

import comum as c                                           # noqa: I001 (antes do numpy: fixa 1 thread de BLAS)
import numpy as np

import avaliador as av

FRENTE = np.array([1, 1, 0, 0, 1, 1, 0, 0], dtype=float)   # Al1 Al2 Au1 Au2
TRAS = 1.0 - FRENTE
T_ESP_LAB03 = (0.10463, 0.11766, 0.10655)


def perfil(mag, tf, tr):
    x0 = np.array(c.PERFIS['lab03'])
    d = np.array(c.PERFIS[mag]) - x0
    return x0 + tf*FRENTE*d + tr*TRAS*d


def nome(mag, tf, tr):
    return '%s_f%03d_t%03d' % (mag, round(100*tf), round(100*tr))


def geometria_ok(x):
    xy, af = c.geometria(x)
    te = c.espessura(xy)
    folga = min(t - r for t, r in zip(te, T_ESP_LAB03))
    return {'t_esp': te, 'folga_esp': folga, 'tc': float(af['max_thickness']),
            'x_tc': float(af['x_max_thickness']),
            'camber': float(af['max_camber']),
            'x_camber': float(af['x_max_camber'])}


def main():
    mag = sys.argv[1]
    grade = [0, 0.25, 0.5, 0.75, 1.0]
    if '--grade' in sys.argv:
        grade = [float(v) for v in sys.argv[sys.argv.index('--grade') + 1]
                 .split(',')]
    corda = 10.0221 if mag.startswith('raiz') else 3.0
    perfis, geo = {}, {}
    for tf in grade:
        for tr in grade:
            x = perfil(mag, tf, tr)
            n = nome(mag, tf, tr)
            perfis[n] = x
            geo[n] = geometria_ok(x)
    eu = av.avalia_euler(perfis)
    xf = av.avalia_clmax(perfis, cordas=[corda])
    cd0 = av.avalia_euler({'lab03': c.PERFIS['lab03']},
                          verbose=False)['lab03']['cd']
    linhas = []
    for tf in grade:
        for tr in grade:
            n = nome(mag, tf, tr)
            linhas.append(dict(nome=n, tf=tf, tr=tr, cd=eu[n]['cd'],
                               dcd_pct=100*(eu[n]['cd']/cd0 - 1),
                               alpha_cr=eu[n]['alpha'], cl_cr=eu[n]['cl'],
                               cm_cr=eu[n]['cm'],
                               clmax=xf[n][0]['clmax'],
                               cm0=xf[n][0].get('cm0'),
                               corda=corda, x=list(perfis[n]), **geo[n]))
    out = os.path.join(c.RES, 'familia_%s.json' % mag)
    json.dump({'mag': mag, 'cd_lab03': cd0, 'grade': grade,
               'linhas': linhas}, open(out, 'w', encoding='utf-8'), indent=1)
    print('\n%-26s %6s %8s %7s %7s %7s %7s' % ('perfil', 'clmax', 'cd_eu',
                                              'dcd%', 'cm0', 'tc', 'folga'))
    for ln in linhas:
        print('%-26s %6.3f %8.5f %+6.1f%% %+7.4f %7.4f %+7.4f'
              % (ln['nome'], ln['clmax'], ln['cd'], ln['dcd_pct'],
                 ln['cm0'] if ln['cm0'] is not None else np.nan, ln['tc'],
                 ln['folga_esp']))


if __name__ == '__main__':
    main()
