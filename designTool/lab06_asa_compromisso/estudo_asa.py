'''
Varredura de asas (perfil da raiz + perfil externo + washout) no AVL, em
paralelo, com cache por caso em resultados/asa/<tag>_e<eps>.json.

Secoes da Wing (y = 0 | 2,98 | 21,01 | 21,65 | 28,66 | 31,84 m): as duas
primeiras recebem o perfil da raiz e as quatro externas o perfil da ponta,
como na configuracao do Magrinho (torcao aerodinamica, sem quebra na planta).

Nomes de perfil aceitos: os de comum.PERFIS ('lab03', 'raiz2_cm06', ...) e
os da familia ('<mag>_fXXX_tYYY', ver familia.py).

Uso:
  python estudo_asa.py <raiz> <ponta> [--washouts -5,-7,-9] [--proc 16]
  python estudo_asa.py --lista arquivo.txt   (uma linha "raiz ponta" por asa)
'''

import json
import os
import re
import sys
import time
from multiprocessing import Pool

import comum as c                                           # noqa: I001 (antes do numpy: fixa 1 thread de BLAS)
import numpy as np

import avaliador as av
import familia as fa

OUT = os.path.join(c.RES, 'asa')
WASHOUTS = [-5.0, -7.0, -9.0, -11.0]


def x_de(nome):
    if nome in c.PERFIS:
        return np.array(c.PERFIS[nome])
    m = re.match(r'(.+)_f(\d{3})_t(\d{3})$', nome)
    if m:
        return fa.perfil(m.group(1), int(m.group(2))/100, int(m.group(3))/100)
    reg = os.path.join(c.RES, 'perfis_extra.json')
    if os.path.exists(reg):
        d = json.load(open(reg, encoding='utf-8'))
        if nome in d:
            return np.array(d[nome])
    raise KeyError(nome)


def tag_de(raiz, ponta):
    return 'R_%s__P_%s' % (raiz, ponta)


def arq_caso(raiz, ponta, eps):
    return os.path.join(OUT, '%s_e%+05.1f.json' % (tag_de(raiz, ponta), eps))


def _job(args):
    raiz, ponta, eps = args
    import asa                                    # import no processo filho
    xs = {raiz: x_de(raiz), ponta: x_de(ponta)}
    t0 = time.time()
    tag = '%s_e%+05.1f' % (tag_de(raiz, ponta), eps)
    tag = re.sub(r'[^A-Za-z0-9_+\-.]', '_', tag)
    try:
        r = asa.roda(tag, [raiz]*2 + [ponta]*4, xs, eps)
        res = asa.resumo(r)
        res['dist_trim'] = r['trim']['dist']
        res['ok'] = True
    except Exception as e:                        # noqa: BLE001
        res = {'ok': False, 'erro': str(e), 'washout_deg': eps}
    res.update(raiz=raiz, ponta=ponta, tempo_s=time.time() - t0)
    with open(arq_caso(raiz, ponta, eps), 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)
    return res


def varre(asas, washouts=WASHOUTS, processos=16, verbose=True):
    '''asas: [(raiz, ponta)]. Devolve lista de resultados (cache em disco).'''
    os.makedirs(OUT, exist_ok=True)
    import asa
    # curvas cl_max(Re) e .dat de todos os perfis ANTES do pool (o pool do
    # XFOIL nao pode ser aberto de dentro de um processo filho)
    nomes = sorted({n for rp in asas for n in rp})
    av.avalia_clmax({n: x_de(n) for n in nomes}, verbose=verbose)
    for n in nomes:
        asa.grava_dat(n, x_de(n))
    jobs = [(r, p, e) for r, p in asas for e in washouts
            if not os.path.exists(arq_caso(r, p, e))]
    if jobs:
        if verbose:
            print('AVL: %d casos a rodar' % len(jobs), flush=True)
        with Pool(min(processos, len(jobs))) as pool:
            for res in pool.imap_unordered(_job, jobs):
                if verbose:
                    if res['ok']:
                        print('  %-44s eps=%5.1f CLmax=%.4f CD=%.5f e=%.3f '
                              'it=%+.2f iw=%.2f eta=%.2f (%.0f s)'
                              % (tag_de(res['raiz'], res['ponta']),
                                 res['washout_deg'], res['CLmax_trim'],
                                 res['CD_cr'], res['e_cr'], res['it_deg'],
                                 res['iw_deg'], res['eta_estol'],
                                 res['tempo_s']), flush=True)
                    else:
                        print('  %s eps=%.1f FALHOU: %s'
                              % (tag_de(res['raiz'], res['ponta']),
                                 res['washout_deg'], res['erro'][:200]),
                              flush=True)
    out = []
    for r, p in asas:
        for e in washouts:
            f = arq_caso(r, p, e)
            if os.path.exists(f):
                out.append(json.load(open(f, encoding='utf-8')))
    return out


def main():
    ws = WASHOUTS
    if '--washouts' in sys.argv:
        ws = [float(v) for v in
              sys.argv[sys.argv.index('--washouts') + 1].split(',')]
    proc = int(sys.argv[sys.argv.index('--proc') + 1]) \
        if '--proc' in sys.argv else 16
    if '--lista' in sys.argv:
        linhas = open(sys.argv[sys.argv.index('--lista') + 1],
                      encoding='utf-8').read().split('\n')
        asas = [tuple(ln.split()[:2]) for ln in linhas
                if ln.strip() and not ln.startswith('#')]
    else:
        pos = [a for i, a in enumerate(sys.argv[1:], 1)
               if not a.startswith('--')
               and sys.argv[i - 1] not in ('--washouts', '--proc')]
        asas = [(pos[0], pos[1])]
    res = varre(asas, ws, proc)
    print('\n%-44s %6s %7s %8s %6s' % ('asa', 'eps', 'CLmax', 'CD_cr', 'e'))
    for r in res:
        if r['ok']:
            print('%-44s %6.1f %7.4f %8.5f %6.3f'
                  % (tag_de(r['raiz'], r['ponta']), r['washout_deg'],
                     r['CLmax_trim'], r['CD_cr'], r['e_cr']))


if __name__ == '__main__':
    main()
