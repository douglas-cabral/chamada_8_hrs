'''
Avaliacao de perfis em paralelo, com cache em disco:

  - cruzeiro: cd do Euler em M 0,85 no cl_ref (comum.euler_cruzeiro);
  - baixa velocidade: cl_max do XFOIL (Windows) em M_V2 nos Re das cordas
    da asa (comum.CORDAS), procedimento completo do Lab 04.

Cache: resultados/cache_euler.json e resultados/cache_clmax.json, chave =
coeficientes CST arredondados a 1e-6 (+ Re no caso do XFOIL).

Uso como modulo:  avalia_euler({nome: x}), avalia_clmax({nome: x}, cordas)
Uso direto:       python avaliador.py   (avalia Lab 03 + perfis do Magrinho)
'''

import json
import os
import sys
import time
from multiprocessing import Pool

import comum as c                                           # noqa: I001 (antes do numpy: fixa 1 thread de BLAS)
import numpy as np


CACHE_EU = os.path.join(c.RES, 'cache_euler.json')
CACHE_XF = os.path.join(c.RES, 'cache_clmax.json')


def chave(x):
    return ','.join('%.6f' % v for v in x)


def _le(arq):
    if os.path.exists(arq):
        return json.load(open(arq, encoding='utf-8'))
    return {}


def _grava(arq, d):
    os.makedirs(os.path.dirname(arq), exist_ok=True)
    tmp = arq + '.tmp'
    with open(tmp, 'w', encoding='utf-8') as f:
        json.dump(d, f, indent=1)
    os.replace(tmp, arq)


def _job_euler(args):
    nome, x, a0 = args
    t0 = time.time()
    try:
        r = c.euler_cruzeiro(np.asarray(x), alpha0=a0)
    except Exception as e:                        # noqa: BLE001
        r = {'alpha': np.nan, 'cl': np.nan, 'cd': np.nan, 'cm': np.nan,
             'pts': [], 'erro': str(e)}
    r['tempo_s'] = time.time() - t0
    r['nome'] = nome
    return chave(x), r


def avalia_euler(perfis, processos=20, alpha0=None, verbose=True):
    '''perfis: {nome: x}. Devolve {nome: resultado}. Usa/atualiza o cache.'''
    cache = _le(CACHE_EU)
    falta = [(n, list(map(float, x))) for n, x in perfis.items()
             if chave(x) not in cache]
    if falta:
        if verbose:
            print('Euler: %d perfis a rodar (%d no cache)'
                  % (len(falta), len(perfis) - len(falta)), flush=True)
        jobs = []
        for n, x in falta:
            a0 = alpha0 if alpha0 is not None else 1.0
            jobs.append((n, x, a0))
        with Pool(min(processos, len(jobs))) as p:
            for k, r in p.imap_unordered(_job_euler, jobs):
                cache = _le(CACHE_EU)
                cache[k] = r
                _grava(CACHE_EU, cache)
                if verbose:
                    print('  %-28s a=%6.3f cl=%.4f cd=%.5f cm=%+.4f (%.0f s)'
                          % (r['nome'], r['alpha'], r['cl'], r['cd'], r['cm'],
                             r['tempo_s']), flush=True)
    cache = _le(CACHE_EU)
    return {n: cache[chave(x)] for n, x in perfis.items()}


def _job_xf(args):
    nome, x, Re = args
    try:
        s = c.clmax_xfoil(np.asarray(x), Re)
    except Exception as e:                        # noqa: BLE001
        s = {'clmax': np.nan, 'erro': str(e)}
    s['nome'] = nome
    return '%s|%.0f' % (chave(x), Re), s


def avalia_clmax(perfis, cordas=c.CORDAS, processos=20, verbose=True):
    '''{nome: [resumo por corda]} com cl_max do XFOIL em Re = RE_M*corda.'''
    cache = _le(CACHE_XF)
    jobs = []
    for n, x in perfis.items():
        for corda in cordas:
            Re = c.RE_M*corda
            if '%s|%.0f' % (chave(x), Re) not in cache:
                jobs.append((n, list(map(float, x)), Re))
    if jobs:
        if verbose:
            print('XFOIL: %d polares a rodar' % len(jobs), flush=True)
        with Pool(min(processos, len(jobs))) as p:
            for k, s in p.imap_unordered(_job_xf, jobs):
                cache[k] = s
        _grava(CACHE_XF, cache)
    cache = _le(CACHE_XF)
    out = {}
    for n, x in perfis.items():
        out[n] = [cache['%s|%.0f' % (chave(x), c.RE_M*corda)]
                  for corda in cordas]
    return out


if __name__ == '__main__':
    nomes = sys.argv[1:] or ['lab03', 'raiz2_cm06', 'ponta2_cm14',
                             'raiz2_cm10', 'ponta2_cm10']
    perfis = {n: c.PERFIS[n] for n in nomes}
    eu = avalia_euler(perfis)
    xf = avalia_clmax(perfis)
    cd0 = eu['lab03']['cd'] if 'lab03' in eu else np.nan
    print('\n%-12s %8s %8s %8s %8s | cl_max (corda 2 -> 10 m)'
          % ('perfil', 'alpha', 'cd_eu', 'dcd%', 'cm'))
    for n in nomes:
        e = eu[n]
        print('%-12s %8.3f %8.5f %+7.1f%% %8.4f | %s'
              % (n, e['alpha'], e['cd'], 100*(e['cd']/cd0 - 1), e['cm'],
                 ' '.join('%.3f' % s['clmax'] for s in xf[n])))
