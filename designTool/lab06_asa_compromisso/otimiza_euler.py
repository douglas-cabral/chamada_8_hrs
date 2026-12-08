'''
Reotimizacao do perfil para o CRUZEIRO com o raio do bordo de ataque
imposto - a mesma formulacao e o mesmo otimizador do Lab 03
(lab03_perfil/eulerblock/package/run_cases/03_optimize/optimize.py), so com
o batente inferior de Au1 elevado:

    min   cd_Euler(M 0,85)
    w.r.t. Al(4), Au(4), alpha
    s.t.  cl = cl_ref = 0,4710
          (t/c)_max >= 0,12  (KS do eulerblock, como no Lab 03)
          (t/c)_min >= 0,01
          Al <= -0,05 ; Au >= 0,05            batentes do professor
          Au1 >= AU1_MIN                      raio do BA: r/c = Au1^2/2

No Lab 03 o perfil da equipe saiu desta formulacao com AU1_MIN = 0,125. O
estudo da familia (familia.py) mostrou que o ganho de cl_max do perfil do
Magrinho vem quase todo de Au1 (raio do bordo de ataque), enquanto a
metade traseira dele custa muito arrasto de onda e pouco cl_max. Aqui o
otimizador do Lab 03 reorganiza o resto do perfil para o menor cd possivel
com o raio de bordo de ataque maior.

SLSQP com gradientes pelo adjunto do eulerblock.exe (cl_jlow, cd_jlow) e os
da espessura pela parametrizacao CST - igual ao Lab 03. Ponto de partida:
perfil do Lab 03 com Au1 levado ao novo batente.

Uso: python otimiza_euler.py <AU1_MIN> [--maxiter 40]
Saida: resultados/otim_euler/au1_<AU1_MIN>.json (+ historico)
'''

import json
import os
import sys
import time

import comum as c                                           # noqa: I001 (antes do numpy: fixa 1 thread de BLAS)
import numpy as np
from scipy.optimize import Bounds, minimize


OUT = os.path.join(c.RES, 'otim_euler')

# parametros do optimize.py do Lab 03
TREF, TLOWER = 0.12, 0.01
ORDER, ITER, DT, CFL, LOCAL_DT = 2, 20000, 1e-3, 0.2, 1
RES_NK, RES_TOL = 1e-5, 1e-8
NCHORD = 31
ALPHA_MIN, ALPHA_MAX = np.radians(-3), np.radians(7)


def main():
    au1_min = float(sys.argv[1])
    maxiter = int(sys.argv[sys.argv.index('--maxiter') + 1]) \
        if '--maxiter' in sys.argv else 40
    tag = 'au1_%.3f' % au1_min
    wd = os.path.join(c.HERE, '_euler_opt', tag)
    os.makedirs(wd, exist_ok=True)
    os.makedirs(OUT, exist_ok=True)
    os.chdir(wd)                        # o eulerblock escreve na pasta atual
    eb = c._eb()

    x_lab = np.array(c.PERFIS['lab03'])
    Al0, Au0 = list(x_lab[:4]), list(x_lab[4:])
    Au0[0] = max(Au0[0], au1_min)
    xx0 = np.hstack([Al0, Au0, np.radians(1.79)])

    hist = {'xx': [], 'CL': [], 'CD': [], 'CM': [], 'maxt': [], 'mint': [],
            'grads': []}
    reinit = [0]
    t0 = time.time()

    def avalia(xx, force=False):
        for k, xh in enumerate(hist['xx']):
            if not force and np.sqrt(np.sum((xh - xx)**2)) < 1e-11:
                return k
        sys.stdout.flush()
        fd = os.dup(1)
        nul = os.open(os.devnull, os.O_WRONLY)
        os.dup2(nul, 1)
        try:
            r = eb.run_cst(xx[:4], xx[4:8], NCHORD, xx[8], c.MACH_CR,
                           gamma=1.4, order=ORDER, iter=ITER, dt=DT, CFL=CFL,
                           use_local_dt=LOCAL_DT, res_NK=RES_NK,
                           res_tol=RES_TOL, reinitialize=reinit[0],
                           plot=False, adj_funcs=['cl_jlow', 'cd_jlow'])
        finally:
            sys.stdout.flush()
            os.dup2(fd, 1)
            os.close(fd)
            os.close(nul)
        g = r['grads']
        grads = {
            'CL': np.hstack([g['cl_jlow']['dAl'], g['cl_jlow']['dAu'],
                             [g['cl_jlow']['alpha']]]),
            'CD': np.hstack([g['cd_jlow']['dAl'], g['cd_jlow']['dAu'],
                             [g['cd_jlow']['alpha']]]),
            'maxt': np.hstack([g['maxt']['dAl'], g['maxt']['dAu'], [0.0]]),
            'mint': np.hstack([g['mint']['dAl'], g['mint']['dAu'], [0.0]])}
        reinit[0] = 0 if (np.isnan(r['CL']) or np.isnan(r['CD'])) else 1
        hist['xx'].append(xx.copy())
        for k in ('CL', 'CD', 'CM', 'maxt', 'mint'):
            hist[k].append(float(r[k]))
        hist['grads'].append(grads)
        print('[%s] aval %2d  cd=%.5f cl=%.4f maxt=%.4f alpha=%.3f '
              'Au1=%.4f (%.0f s)'
              % (tag, len(hist['CD']), r['CD'], r['CL'], r['maxt'],
                 np.degrees(xx[8]), xx[4], time.time() - t0), flush=True)
        salva(parcial=True)
        return len(hist['xx']) - 1

    def salva(parcial, res=None):
        k = int(np.nanargmin([cd if abs(cl - c.CL_REF) < 2e-3
                              and mt >= TREF - 1e-3 else np.inf
                              for cd, cl, mt in zip(hist['CD'], hist['CL'],
                                                    hist['maxt'])])) \
            if any(abs(cl - c.CL_REF) < 2e-3 and mt >= TREF - 1e-3
                   for cl, mt in zip(hist['CL'], hist['maxt'])) else -1
        xx = hist['xx'][k]
        d = {'au1_min': au1_min, 'parcial': parcial,
             'n_aval': len(hist['CD']), 'tempo_s': time.time() - t0,
             'melhor_viavel': {'k': k, 'Al': list(xx[:4]),
                               'Au': list(xx[4:8]),
                               'alpha_deg': float(np.degrees(xx[8])),
                               'CD': hist['CD'][k], 'CL': hist['CL'][k],
                               'CM': hist['CM'][k], 'maxt': hist['maxt'][k]},
             'hist': {'CD': hist['CD'], 'CL': hist['CL'], 'CM': hist['CM'],
                      'maxt': hist['maxt'], 'mint': hist['mint'],
                      'xx': [list(map(float, v)) for v in hist['xx']]}}
        if res is not None:
            d['scipy'] = {'success': bool(res.success),
                          'message': str(res.message), 'nit': int(res.nit)}
        with open(os.path.join(OUT, tag + '.json'), 'w',
                  encoding='utf-8') as f:
            json.dump(d, f, indent=1)

    def f(xx):
        return hist['CD'][avalia(xx)]

    def df(xx):
        return hist['grads'][avalia(xx)]['CD']

    def g(xx):
        k = avalia(xx)
        return np.array([hist['maxt'][k] - TREF, TLOWER - hist['mint'][k]])

    def dg(xx):
        k = avalia(xx)
        return np.vstack([hist['grads'][k]['maxt'], -hist['grads'][k]['mint']])

    def h(xx):
        return hist['CL'][avalia(xx)] - c.CL_REF

    def dh(xx):
        return hist['grads'][avalia(xx)]['CL']

    lb = [-1.0]*4 + [au1_min, 0.05, 0.05, 0.05] + [ALPHA_MIN]
    ub = [-0.05]*4 + [1.0]*4 + [ALPHA_MAX]
    res = minimize(f, xx0, jac=df, method='slsqp',
                   bounds=Bounds(lb, ub, keep_feasible=True),
                   constraints=[{'type': 'ineq', 'fun': g, 'jac': dg},
                                {'type': 'eq', 'fun': h, 'jac': dh}],
                   options={'maxiter': maxiter, 'ftol': 1e-5, 'disp': True})
    salva(parcial=False, res=res)
    print('[%s] fim: %s' % (tag, res.message), flush=True)


if __name__ == '__main__':
    main()
