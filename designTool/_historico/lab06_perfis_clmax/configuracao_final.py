'''
Escolha da configuracao final e geracao dos .avl correspondentes.

Regra de escolha: entre todos os pares (configuracao, washout) varridos pelo
estudo_asa.py que atingem C_Lmax(CG dianteiro, trimado) >= ALVO pelo criterio
CRITERIO (abaixo), escolhe-se o de menor C_D de cruzeiro no AVL (CG
dianteiro, trimado, fuselagem nivelada). Na 1a rodada (perfis v1) o
criterio foi o 'sonico'; aquela escolha esta em avl_final_v1/ e
resultados/final_v1.json. O estudo_asa.py, sozinho, escolhe o menor washout
que atinge o alvo - que da 0 graus para quase tudo, mas com o cruzeiro bem
pior (e ~ 0,5): o washout que interessa e o que equilibra os dois.

Na configuracao escolhida roda os quatro casos do Lab 04 (CG dianteiro e
traseiro, livre e trimado) e grava em avl_final/:
fwd.avl, aft.avl e os .dat dos perfis, prontos para o item 2 da Atividade 06
(basta rodar o AVL de dentro de avl_final/).

Uso: python configuracao_final.py [config washout]   (sem args: regra acima)
Saida: resultados/final.json, avl_final/
'''

import glob
import json
import os
import shutil
import sys

import asa_avl as aa
import curvas_clmax as cc
import estudo_asa as ea

HERE = os.path.dirname(os.path.abspath(__file__))
FINAL = os.path.join(HERE, 'avl_final')
# 2a rodada: criterio do XFOIL (o do Lab 04, pedido pela equipe) e so as
# configuracoes com perfis v2 (batentes do professor). Os perfis v1 foram
# descartados por terem forma de gota (ver README).
CRITERIO = 'xfoil'
PREFIXO = 'raiz2'


def candidatos(criterio=CRITERIO, prefixo=PREFIXO):
    out = []
    for arq in glob.glob(os.path.join(ea.OUT, '*.json')):
        d = json.load(open(arq, encoding='utf-8'))
        if d.get('criterio', 'xfoil') != criterio or \
                not d['config'].startswith(prefixo):
            continue
        for v in d['varredura']:
            out.append({'config': d['config'], 'washout_deg': v['washout_deg'],
                        'CLmax': v['CLmax'], 'CD_cr': v['CD_cr'],
                        'e_cr': v['e_cr'], 'ok': v['CLmax'] >= ea.ALVO})
    return sorted(out, key=lambda c: c['CD_cr'])


def escolhe():
    cands = candidatos()
    ok = [c for c in cands if c['ok']]
    if not ok:
        raise RuntimeError('nenhuma combinacao atinge o alvo no criterio '
                           '%s' % CRITERIO)
    return ok[0], cands


def main():
    if len(sys.argv) == 3:
        cfg, eps = sys.argv[1], float(sys.argv[2])
        cands = candidatos()
    else:
        esc, cands = escolhe()
        cfg, eps = esc['config'], esc['washout_deg']
    print('configuracao escolhida: %s, washout %.1f' % (cfg, eps))

    res = {'config': cfg, 'washout_deg': eps, 'perfis': ea.CONFIGS[cfg],
           'alvo': ea.ALVO, 'candidatos': cands}
    for crit in (CRITERIO,):
        ea.CRITERIO = crit
        curvas, afiles = ea.prepara(ea.CONFIGS[cfg])
        tag = 'final_' + crit
        fwd = ea.roda(tag, eps, curvas, afiles)
        aft = ea.roda(tag, eps, curvas, afiles, cg='aft', iw=fwd['iw_deg'])
        res[crit] = {'fwd': fwd, 'aft': aft}
        print('  [%s] iw=%.3f | fwd it=%+.3f livre=%.4f trim=%.4f | aft '
              'it=%+.3f livre=%.4f trim=%.4f | CDcr=%.5f e=%.3f'
              % (crit, fwd['iw_deg'], fwd['it_deg'], fwd['livre']['CLmax'],
                 fwd['trim']['CLmax'], aft['it_deg'], aft['livre']['CLmax'],
                 aft['trim']['CLmax'], fwd['cruzeiro']['CD'],
                 fwd['cruzeiro']['e']), flush=True)

    # .avl finais
    os.makedirs(FINAL, exist_ok=True)
    for cg in ('fwd', 'aft'):
        shutil.copy2(os.path.join(aa.MODELOS, 'final_%s_%s.avl'
                                  % (CRITERIO, cg)),
                     os.path.join(FINAL, cg + '.avl'))
    for dat in set(p + '.dat' for p in ea.CONFIGS[cfg]):
        shutil.copy2(os.path.join(aa.MODELOS, dat), os.path.join(FINAL, dat))
    shutil.copy2(os.path.join(aa.MODELOS, 'fuseB737_nondim.dat'),
                 os.path.join(FINAL, 'fuseB737_nondim.dat'))
    with open(os.path.join(ea.OUT, '..', 'final.json'), 'w',
              encoding='utf-8') as f:
        json.dump(res, f, indent=2)
    print('gravado: resultados/final.json e avl_final/')


if __name__ == '__main__':
    main()
