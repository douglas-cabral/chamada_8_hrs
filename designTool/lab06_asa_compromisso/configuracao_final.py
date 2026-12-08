'''
Configuracao final da asa de compromisso e geracao dos .avl.

Regra de escolha (sem argumentos): entre todas as asas varridas
(resultados/asa/*.json), a de MENOR arrasto de onda (cd do Euler ponderado
pela area, ver pareto.py) que atende:
  - C_Lmax trimado, CG dianteiro >= 1,01*ALVO, com ALVO = 1,304 (C_Lmax do
    designTool, o valor usado no V-n da Atividade 06 com a premissa de que a
    asa seria melhorada para chegar nele). A margem de 1% cobre a diferenca
    entre esta cadeia e a do Lab 04 (asa entregue: 1,080 aqui x 1,074 no
    Lab 04, +0,6%);
  - CD de cruzeiro no AVL <= 1,01*0,02084 (CD da asa do Lab 04): o arrasto
    induzido + trimagem nao pode piorar mais que 1%. Sem esse limite a regra
    escolheria washouts de -10 graus, com e ~ 0,71.
Empate de arrasto de onda (mesmos perfis): menor CD de cruzeiro no AVL.

Na asa escolhida roda os quatro casos do Lab 04 (CG dianteiro e traseiro,
livre e trimado; o traseiro com o ANGLE do dianteiro e o proprio i_t) e
grava em avl_final/ os fwd.avl, aft.avl e os .dat (rodar o AVL de dentro de
avl_final/). Confere tambem V_A contra V_C e V_D no inicio e no fim do
cruzeiro com o C_Lmax novo (mesmas formulas e pesos do
lab06_cargas/q1_envelope_voo.py).

Uso: python configuracao_final.py [raiz ponta washout]
Saidas: resultados/final.json, avl_final/
'''

import json
import os
import shutil
import sys

import comum as c                                           # noqa: I001
import numpy as np

import pareto as pa

FINAL = os.path.join(c.HERE, 'avl_final')
ALVO = 1.303953078473012
MARGEM_CL = 1.01
CD_LAB04 = 0.02084                 # lab04 q5: CD de cruzeiro, CG dianteiro
MARGEM_CD = 1.01
Q1 =os.path.join(c.DESIGNTOOL, 'lab06_cargas', 'resultados_q1',
                  'q1_envelope.json')
RHO0 = 1.225


def escolhe(linhas, alvo=ALVO):
    ok = [ln for ln in linhas if ln['CLmax_trim'] >= MARGEM_CL*alvo
          and ln['CD_cr_avl'] <= MARGEM_CD*CD_LAB04]
    if not ok:
        raise RuntimeError('nenhuma asa varrida atende as restricoes')
    return min(ok, key=lambda d: (round(d['dcd_onda_pct'], 2),
                                  d['CD_cr_avl']))


def va_vd(CLmax):
    '''V_A, V_C e V_D (EAS) no inicio e no fim do cruzeiro.'''
    q = json.load(open(Q1, encoding='utf-8'))
    out = {}
    for k, cnd in q['condicoes'].items():
        WS, n = cnd['WS'], cnd['n_max']
        v = cnd['velocidades_EAS']
        VA = np.sqrt(2*WS/(RHO0*CLmax))*np.sqrt(n)
        out[k] = {'VA': float(VA), 'VC': v['VC'], 'VD': v['VD'],
                  'VA_menor_VC': bool(VA <= v['VC']),
                  'VA_menor_VD': bool(VA <= v['VD']),
                  'CLmax_para_VA_VC': float(2*WS*n/(RHO0*v['VC']**2)),
                  'CLmax_para_VA_VD': float(2*WS*n/(RHO0*v['VD']**2))}
    return out


def main():
    import asa
    import estudo_asa as ea
    linhas = pa.tabela()
    if len(sys.argv) == 4:
        raiz, ponta, eps = sys.argv[1], sys.argv[2], float(sys.argv[3])
        esc = next((ln for ln in linhas if ln['raiz'] == raiz
                    and ln['ponta'] == ponta
                    and abs(ln['washout_deg'] - eps) < 1e-6), None)
    else:
        esc = escolhe(linhas)
        raiz, ponta, eps = esc['raiz'], esc['ponta'], esc['washout_deg']
    print('asa escolhida: raiz %s | externo %s | washout %.1f'
          % (raiz, ponta, eps), flush=True)

    xs = {raiz: ea.x_de(raiz), ponta: ea.x_de(ponta)}
    secoes = [raiz]*2 + [ponta]*4
    fwd = asa.roda('final', secoes, xs, eps)
    aft = asa.roda('final', secoes, xs, eps, cg='aft', iw=fwd['iw_deg'])
    print('  iw=%.3f | fwd it=%+.3f livre=%.4f trim=%.4f | aft it=%+.3f '
          'livre=%.4f trim=%.4f | CDcr fwd=%.5f e=%.3f'
          % (fwd['iw_deg'], fwd['it_deg'], fwd['livre']['CLmax'],
             fwd['trim']['CLmax'], aft['it_deg'], aft['livre']['CLmax'],
             aft['trim']['CLmax'], fwd['cruzeiro']['CD'],
             fwd['cruzeiro']['e']), flush=True)

    os.makedirs(FINAL, exist_ok=True)
    for cg in ('fwd', 'aft'):
        shutil.copy2(os.path.join(asa.MODELOS, 'final_%s.avl' % cg),
                     os.path.join(FINAL, cg + '.avl'))
    for dat in set(p + '.dat' for p in secoes) | {'fuseB737_nondim.dat'}:
        shutil.copy2(os.path.join(asa.MODELOS, dat), os.path.join(FINAL, dat))

    cache = pa.av._le(pa.av.CACHE_EU)
    perfis = {}
    for n in (raiz, ponta):
        x = xs[n]
        g = pa.ea.fa.geometria_ok(np.array(x))
        e = cache.get(pa.av.chave(x), {})
        xf = pa.av.avalia_clmax({n: x}, verbose=False)[n]
        perfis[n] = {'Al': list(map(float, x[:4])),
                     'Au': list(map(float, x[4:])),
                     'cd_euler': e.get('cd'), 'alpha_euler_deg': e.get('alpha'),
                     'cm_euler': e.get('cm'),
                     'clmax_xfoil': {'%.2f m' % cc: s['clmax']
                                     for cc, s in zip(c.CORDAS, xf)},
                     'cm0_xfoil_raiz': xf[-1].get('cm0'), **g}
    res = {'raiz': raiz, 'ponta': ponta, 'washout_deg': eps, 'alvo': ALVO,
           'escolha': esc, 'perfis': perfis,
           'fwd': {k: v for k, v in fwd.items()},
           'aft': {k: v for k, v in aft.items()},
           'vn': va_vd(fwd['trim']['CLmax'])}
    with open(os.path.join(c.RES, 'final.json'), 'w', encoding='utf-8') as f:
        json.dump(res, f, indent=1)
    for k, v in res['vn'].items():
        print('  V-n %-6s V_A=%.1f V_C=%.1f V_D=%.1f m/s (EAS) | V_A<=V_C: %s'
              % (k, v['VA'], v['VC'], v['VD'], v['VA_menor_VC']))
    print('gravado: resultados/final.json e avl_final/')


if __name__ == '__main__':
    main()
