'''cℓ_max(Re) da asa padrão, a partir de parametros.json.

Entre y = 2,98 m e y = 21,01 m o valor mistura os dois perfis, como o AVL
mistura os .dat. Fora desse intervalo vale o perfil daquela região.
'''

import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def tabela():
    with open(os.path.join(HERE, 'parametros.json'), encoding='utf-8') as f:
        return json.load(f)


def clmax_de_Re(Re_por_metro):
    '''Devolve clmax(Re) no plano da corrente, para as cordas desta asa.'''
    p = tabela()
    y_in = float(p['y_perfil_interno_m'])
    y_out = float(p['y_perfil_externo_m'])
    b2 = float(p['b_m']) / 2.0
    cr = float(p['corda_raiz_m'])
    ct = float(p['corda_ponta_m'])
    interno = p['clmax_xfoil']['otim_au1_175']
    externo = p['clmax_xfoil']['otim_au1_225']
    c_i = np.asarray(interno['corda_m'], dtype=float)
    v_i = np.asarray(interno['clmax'], dtype=float)
    c_e = np.asarray(externo['corda_m'], dtype=float)
    v_e = np.asarray(externo['clmax'], dtype=float)

    def fn(Re):
        Re = np.atleast_1d(np.asarray(Re, dtype=float))
        c = Re / float(Re_por_metro)
        y = (cr - c) / (cr - ct) * b2
        f = np.clip((y - y_in) / (y_out - y_in), 0.0, 1.0)
        return ((1.0 - f) * np.interp(c, c_i, v_i)
                + f * np.interp(c, c_e, v_e))

    return fn
