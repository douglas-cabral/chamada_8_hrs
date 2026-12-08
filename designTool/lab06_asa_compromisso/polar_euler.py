'''
Polar transonica (Euler, M 0,85) em torno do ponto de projeto, para ver o
comportamento fora do cl_ref - a fragilidade de ponto unico discutida na
Atividade 7 do Lab 03. O cl de cruzeiro do aviao vai de ~0,55 (inicio,
W_ini) a ~0,39 (fim, W_fim); o cl_ref = 0,471 e o do meio do cruzeiro.

Para cada perfil: alpha do cl_ref (cache do avaliador) + [-1,5 .. +1,0] em
passos de 0,5 grau, cada analise partindo da anterior. Interpola cd em
cl = 0,39 | 0,471 | 0,55.

Uso: python polar_euler.py perfil1 perfil2 ...
Saida: resultados/polar_euler.json
'''

import json
import os
import sys
import tempfile
import time
from multiprocessing import Pool

import comum as c                                           # noqa: I001
import numpy as np

import avaliador as av
import estudo_asa as ea

DA = (-1.5, -1.0, -0.5, 0.0, 0.5, 1.0)
CLS = (0.39, c.CL_REF, 0.55)
SAIDA = os.path.join(c.RES, 'polar_euler.json')


def _job(args):
    nome, x, a_ref = args
    wd = tempfile.mkdtemp(prefix='pol_')
    t0 = time.time()
    pts = []
    for k, da in enumerate(DA):
        cl, cd, cm = c.euler_ponto(np.asarray(x), a_ref + da, 0 if k == 0
                                   else 1, wd)
        pts.append((a_ref + da, cl, cd, cm))
    ok = sorted((p for p in pts if np.isfinite(p[1])), key=lambda p: p[1])
    cl = np.array([p[1] for p in ok])
    cd = np.array([p[2] for p in ok])
    interp = {('%.3f' % v): (float(np.interp(v, cl, cd))
                             if cl.min() <= v <= cl.max() else None)
              for v in CLS}
    return nome, {'pts': pts, 'cd_em_cl': interp, 'tempo_s': time.time() - t0}


def main():
    nomes = sys.argv[1:]
    xs = {n: ea.x_de(n) for n in nomes}
    ref = av.avalia_euler(xs, verbose=False)
    jobs = [(n, list(map(float, xs[n])), ref[n]['alpha']) for n in nomes]
    out = json.load(open(SAIDA, encoding='utf-8')) \
        if os.path.exists(SAIDA) else {}
    with Pool(len(jobs)) as p:
        for n, r in p.imap_unordered(_job, jobs):
            out[n] = r
            json.dump(out, open(SAIDA, 'w', encoding='utf-8'), indent=1)
            print('%-16s %s (%.0f s)' % (n, '  '.join(
                'cl %s: %s' % (k, '%.5f' % v if v else '  -   ')
                for k, v in r['cd_em_cl'].items()), r['tempo_s']),
                flush=True)


if __name__ == '__main__':
    main()
