'''
cl_max(Re) de um perfil no XFOIL, em M = M_V2 (0,253), nos Reynolds que
ocorrem na asa (corda de 2,0 m na ponta a 10,0 m na raiz). Grava tambem o cl
em que o pico de succao no bordo de ataque fica sonico (Cp_min = Cp*), usado
no criterio conservador 'sonico'. Cache em
resultados/curvas/<nome>.json. Interpolacao linear em log(Re), patamar fora
da faixa - igual ao Lab 04.
'''

import json
import os
from multiprocessing import Pool

import numpy as np

import xfoil_tools as xt
from asa_avl import M_BV, RE_M

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, 'resultados', 'curvas')
CORDAS = np.array([2.0044, 3.0, 4.0, 5.0, 6.9041, 10.0221])
RES = RE_M*CORDAS


def _job(a):
    xy, Re = a
    xy = np.asarray(xy)
    s, data = xt.clmax(xy, Re, M_BV)
    try:
        s['cl_sonico'] = xt.cl_sonico(xy, Re, M_BV, data) if len(data) else \
            float('nan')
    except (ValueError, OSError, IndexError):
        s['cl_sonico'] = float('nan')
    return s


def levanta(nome, xy, refaz=False, processos=6):
    os.makedirs(CACHE, exist_ok=True)
    arq = os.path.join(CACHE, nome + '.json')
    if os.path.exists(arq) and not refaz:
        return json.load(open(arq, encoding='utf-8'))
    with Pool(processos) as p:
        casos = p.map(_job, [(np.asarray(xy).tolist(), float(R)) for R in RES])
    d = {'nome': nome, 'mach': float(M_BV), 'casos': casos}
    with open(arq, 'w', encoding='utf-8') as f:
        json.dump(d, f, indent=2)
    return d


def interpolador(d, criterio='xfoil'):
    '''criterio 'xfoil': cl_max da polar (Lab 04, oficial);
    'sonico': min(cl_max, cl em que o pico de succao fica sonico).'''
    ok = sorted((c for c in d['casos'] if np.isfinite(c['clmax'])),
                key=lambda c: c['Re'])
    lR = np.log10([c['Re'] for c in ok])
    cm = np.array([c['clmax'] for c in ok])
    if criterio == 'sonico':
        cs = np.array([c.get('cl_sonico', np.nan) for c in ok])
        cm = np.where(np.isfinite(cs), np.minimum(cm, cs), cm)

    def fn(Re):
        return np.interp(np.log10(np.atleast_1d(Re)), lR, cm)
    return fn
