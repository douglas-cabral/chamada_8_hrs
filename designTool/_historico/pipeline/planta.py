'''Lab 02: SLSQP da planta com as restricoes vigentes do designTool.'''

import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
OPTDIR = os.path.join(ROOT, 'lab02_opt', 'otimizacao_NJ0502')
for p in (ROOT, OPTDIR, HERE):
    if p not in sys.path:
        sys.path.insert(0, p)

from opt_common import (CONSTRAINTS, DESIGN_VARS, DV_NAMES, Model,
                        constraint_vector, extract, gravity, run_designTool)
from pipeline import estado, requisitos

OPTIONS = {'maxiter': 300, 'ftol': 1e-6, 'disp': True}


def _con_names():
    names = [c[0] for c in CONSTRAINTS]
    for extra in requisitos.RESTRICOES_EXTRA:
        if extra[0] not in names:
            names.append(extra[0])
    return names


def otimiza(baseline_inputs=None):
    '''Devolve (airplane, result, summary).'''
    import opt_common as oc
    for extra in requisitos.RESTRICOES_EXTRA:
        if extra[0] not in oc.CON_NAMES:
            oc.CONSTRAINTS.append(extra)
            oc.CON_NAMES.append(extra[0])
            oc.CON_INDEX[extra[0]] = len(oc.CONSTRAINTS) - 1
    model = Model(DV_NAMES, baseline_inputs=baseline_inputs,
                  con_names=_con_names())
    cons = [{'type': 'ineq', 'fun': model.confun, 'jac': model.conjac}]
    t0 = time.time()
    result = minimize(model.objfun, model.x0, jac=model.objgrad,
                      constraints=cons, bounds=model.bounds,
                      method='slsqp', options=OPTIONS)
    dt = time.time() - t0
    inputs = model.build_inputs(result.x)
    ap = run_designTool(inputs)
    res = extract(ap)
    g = constraint_vector(res)
    ok_g = bool(np.all(g >= -1e-4))
    print('SLSQP: success=%s  nfev=%s  W0=%.0f kgf  (%.1f s)'
          % (result.success, result.nfev, res['W0']/gravity, dt))
    print('  restricoes DT: %s  min(g)=%.4f'
          % ('OK' if ok_g else 'FALHOU', float(np.min(g))))
    return ap, result, {
        'success': bool(result.success),
        'nfev': int(result.nfev),
        'tempo_s': float(dt),
        'W0_kgf': float(res['W0']/gravity),
        'restricoes_ok': ok_g,
        'min_g': float(np.min(g)),
        'g': {spec[0]: float(v) for spec, v in zip(CONSTRAINTS, g)},
        'dvs': {name: float(ap['inputs'][name]) for name in DV_NAMES},
    }


def aplica_estado(ap, meta):
    st = estado.load() or estado.default_from_dt()
    st['planta'] = meta
    if not meta.get('restricoes_ok'):
        st['fonte'] = 'pipeline.planta_falhou'
        estado.save(st, sync_dt=False)
        print('  planta inviavel: my_airplane / inputs vigentes nao foram sobrescritos')
        return st
    st['ativo'] = True
    st['fonte'] = 'pipeline.planta'
    st['inputs'] = estado.json_safe(ap['inputs'])
    st['perfil'] = st.get('perfil') or {}
    st['avl'] = st.get('avl') or {}
    estado.save(st)
    return st
