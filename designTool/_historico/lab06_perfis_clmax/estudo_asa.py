'''
Estudo da asa com perfis reotimizados + torcao aerodinamica + washout.

Para cada configuracao (um perfil por SECTION da Wing do fwd.avl):
  1. curvas cl_max(Re) de cada perfil no XFOIL (resultados/curvas/);
  2. varredura de washout linear (0 na raiz -> eps na ponta); em cada eps a
     cadeia do Lab 04 e refeita: incidencia da asa (ANGLE) para a fuselagem
     voar nivelada no cruzeiro, i_t para delta_e = 0 no cruzeiro, cruzeiro,
     secao critica com e sem trimagem, CG dianteiro. O ANGLE precisa ser
     refeito porque o perfil arqueado desloca o alpha de sustentacao nula: com
     o ANGLE 4,5 do Lab 04 a fuselagem cruzaria a -4 graus;
  3. washout que entrega C_Lmax(CG dianteiro, trimado) = ALVO, por
     interpolacao, confirmado com uma rodada do AVL nesse eps;
  4. nesse eps, os quatro casos do Lab 04 (CG dianteiro/traseiro, livre/
     trimado), cada CG com seu proprio i_t.

ALVO = C_Lmax de asa limpa do designTool (0,9 cl_max cos Lambda = 1,30395),
usado no envelope V-n da Atividade 06.

Criterio de cl_max de secao: 'xfoil' (o do Lab 04: pico da polar do XFOIL)
ou, com --sonico, o conservador min(cl_max, cl em que o pico de succao do
bordo de ataque fica sonico). O XFOIL nao modela o choque no bordo de
ataque, e em M = 0,253 todos os perfis (inclusive o do Lab 03) chegam ao
cl_max com o pico ja supersonico.

Uso: python estudo_asa.py [config ...] [--sonico] [--washouts 0,-3,-6]
     (sem config: todas)
Saidas: resultados/asa/<config>.json e resultados/asa/resumo.csv
'''

import csv
import json
import os
import sys

import numpy as np

import asa_avl as aa
import curvas_clmax as cc

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'resultados', 'asa')
PERFIS = os.path.join(HERE, 'resultados', 'perfis')
PERFIS_V2 = os.path.join(HERE, 'resultados', 'perfis_v2')
ALVO = 1.303953078473012
WASHOUTS = [0.0, -3.0, -6.0, -9.0]
CRITERIO = 'xfoil'                 # 'xfoil' (Lab 04) ou 'sonico' (--sonico)

# secoes da Wing: y = 0 | 2,98 | 21,01 | 21,65 | 28,66 | 31,84 m
CONFIGS = {
    'lab03':              ['lab03']*6,
    'unico_cm10':         ['unico_cm10']*6,
    'unico_cm08':         ['unico_cm08']*6,
    'lab03_ponta_cm14':   ['lab03']*2 + ['ponta_cm14']*4,
    'raiz_cm06_ponta_cm14': ['raiz_cm06']*2 + ['ponta_cm14']*4,
    'raiz_cm06_ponta_cm10': ['raiz_cm06']*2 + ['ponta_cm10']*4,
    'raiz_cm10_ponta_cm14': ['raiz_cm10']*2 + ['ponta_cm14']*4,
    'unico_cm10_ponta_cm14': ['unico_cm10']*2 + ['ponta_cm14']*4,
    # v2: batentes do professor + espessura do Lab 03 em 20/40/60% da corda
    'raiz2_cm06_ponta2_cm10': ['raiz2_cm06']*2 + ['ponta2_cm10']*4,
    'raiz2_cm06_ponta2_cm14': ['raiz2_cm06']*2 + ['ponta2_cm14']*4,
    'raiz2_cm10_ponta2_cm10': ['raiz2_cm10']*2 + ['ponta2_cm10']*4,
    'raiz2_cm10_ponta2_cm14': ['raiz2_cm10']*2 + ['ponta2_cm14']*4,
    'raiz2_cm10':             ['raiz2_cm10']*6,
    'lab03_ponta2_cm14':      ['lab03']*2 + ['ponta2_cm14']*4,
    # reta Lab 03 -> ponta2_cm14 (linha_tradeoff.py). f050 e o primeiro
    # passo com cl_max >= 2 na estacao externa.
    'f050':                   ['f050']*6,
    'f025_f050':              ['f025']*2 + ['f050']*4,
}


def arquivo_perfil(nome):
    if nome == 'lab03':
        return os.path.join(aa.AVL_OFICIAL, 'airfoil_lab03.dat')
    for pasta in (PERFIS_V2, PERFIS):
        arq = os.path.join(pasta, nome + '.dat')
        if os.path.exists(arq):
            return arq
    return None


def coords(nome):
    arq = arquivo_perfil(nome)
    return np.loadtxt(arq, skiprows=0 if nome == 'lab03' else 1)


def prepara(perfis):
    '''Grava os .dat em avl_modelos/ e levanta as curvas cl_max(Re).'''
    curvas, afiles = {}, []
    for nome in perfis:
        dat = nome + '.dat'
        if dat not in curvas:
            xy = coords(nome)
            aa.grava_perfil(xy, dat)
            curvas[dat] = cc.interpolador(cc.levanta(nome, xy), CRITERIO)
        afiles.append(dat)
    return curvas, afiles


def roda(cfg, eps, curvas, afiles, cg='fwd', casos=('livre', 'trim'),
         iw=None):
    '''Uma configuracao num washout. Se iw for None, a incidencia da asa e
    reajustada para a fuselagem voar nivelada no cruzeiro (com o CG
    dianteiro); o CG traseiro recebe o iw ja ajustado.'''
    origem = cg + '.avl'

    def escreve(ang):
        return aa.escreve_avl(origem, '%s_%s.avl' % (cfg, cg), afiles=afiles,
                              torcoes=aa.torcao_linear(eps, origem),
                              titulo='NJ-0502 %s | %s | washout %.2f | '
                                     'ANGLE %.3f' % (cg.upper(), cfg, eps,
                                                     ang),
                              angulo=ang)
    if iw is None:
        iw, arq = aa.nivela_fuselagem(escreve, aa.angulo_asa(origem),
                                      '%s_%s' % (cfg, cg))
    else:
        arq = escreve(iw)
    r = aa.analisa(arq, curvas, '%s_%s' % (cfg, cg), casos=casos)
    r['washout_deg'] = float(eps)
    r['iw_deg'] = float(iw)
    return r


def linha(r, caso):
    return {'washout_deg': r['washout_deg'], 'iw_deg': r['iw_deg'],
            'it_deg': r['it_deg'],
            'CLmax': r[caso]['CLmax'], 'alpha_max_deg': r[caso]['alpha_max_deg'],
            'delta_e_deg': r[caso]['delta_e_deg'],
            'eta_estol': r[caso]['eta_estol'],
            'eta_plat': (r[caso]['eta_plat_ini'], r[caso]['eta_plat_fim']),
            'CD_cr': r['cruzeiro']['CD'], 'e_cr': r['cruzeiro']['e'],
            'alpha_cr_deg': r['cruzeiro']['alpha_deg']}


def estuda(cfg):
    os.makedirs(OUT, exist_ok=True)
    curvas, afiles = prepara(CONFIGS[cfg])
    tag = cfg if CRITERIO == 'xfoil' else cfg + '_son'
    print('\n=== %s: %s' % (cfg, ' | '.join(CONFIGS[cfg])), flush=True)
    varre = []
    for eps in WASHOUTS:
        try:
            r = roda(tag, eps, curvas, afiles)
        except RuntimeError as e:          # p.ex. sem estol na faixa de alpha
            print('  eps=%5.1f  falhou: %s' % (eps, e), flush=True)
            continue
        varre.append(r)
        L = linha(r, 'trim')
        print('  eps=%5.1f  iw=%.2f it=%+.3f  CLmax trim=%.4f livre=%.4f  '
              'eta=%.2f CDcr=%.5f e=%.3f a_cr=%.2f'
              % (eps, L['iw_deg'], L['it_deg'], L['CLmax'],
                 r['livre']['CLmax'], L['eta_estol'], L['CD_cr'], L['e_cr'],
                 L['alpha_cr_deg']), flush=True)

    ws = np.array([r['washout_deg'] for r in varre])
    cl = np.array([r['trim']['CLmax'] for r in varre])
    escolha = None
    if cl.max() >= ALVO:
        # menor washout (em modulo) que atende; o C_Lmax nao e monotono em
        # eps quando o estol migra da ponta para a raiz, entao interpola so
        # entre o ultimo ponto que falha e o primeiro que atende, a partir
        # de eps = 0
        o = np.argsort(-ws)                       # 0, -3, -6, ...
        ws_o, cl_o = ws[o], cl[o]
        k = int(np.argmax(cl_o >= ALVO))
        if k == 0:
            eps_alvo = float(ws_o[0])
        else:
            eps_alvo = float(np.interp(ALVO, [cl_o[k-1], cl_o[k]],
                                       [ws_o[k-1], ws_o[k]]))
        # confirma e corrige uma vez por secante
        for _ in range(2):
            rf = roda(tag, eps_alvo, curvas, afiles)
            if rf['trim']['CLmax'] >= ALVO - 5e-4:
                break
            j = int(np.argmin(abs(ws - eps_alvo)))
            d = (rf['trim']['CLmax'] - cl[j])/(eps_alvo - ws[j])
            eps_alvo += (ALVO + 1e-3 - rf['trim']['CLmax'])/d
        aft = roda(tag, eps_alvo, curvas, afiles, cg='aft', iw=rf['iw_deg'])
        escolha = {'washout_deg': eps_alvo,
                   'fwd_livre': linha(rf, 'livre'), 'fwd_trim': linha(rf, 'trim'),
                   'aft_livre': linha(aft, 'livre'), 'aft_trim': linha(aft, 'trim'),
                   'fwd': rf, 'aft': aft}
        print('  -> washout %.2f: CLmax fwd trim=%.4f livre=%.4f | aft '
              'trim=%.4f livre=%.4f | CDcr=%.5f'
              % (eps_alvo, rf['trim']['CLmax'], rf['livre']['CLmax'],
                 aft['trim']['CLmax'], aft['livre']['CLmax'],
                 rf['cruzeiro']['CD']), flush=True)
    else:
        print('  -> nao atinge %.4f na faixa varrida (max %.4f)'
              % (ALVO, cl.max()), flush=True)

    dados = {'config': cfg, 'criterio': CRITERIO, 'perfis': CONFIGS[cfg],
             'alvo': ALVO,
             'varredura': [dict(linha(r, 'trim'),
                                CLmax_livre=r['livre']['CLmax'],
                                dist_trim=r['trim']['dist'])
                           for r in varre],
             'escolha': escolha}
    with open(os.path.join(OUT, tag + '.json'), 'w', encoding='utf-8') as f:
        json.dump(dados, f, indent=2)
    return dados


def resumo():
    linhas = []
    tags = [t for cfg in CONFIGS for t in (cfg, cfg + '_son')]
    for tag in tags:
        arq = os.path.join(OUT, tag + '.json')
        if not os.path.exists(arq):
            continue
        d = json.load(open(arq, encoding='utf-8'))
        cfg = d['config']
        e = d['escolha']
        base = {'config': cfg, 'criterio': d.get('criterio', 'xfoil'),
                'perfis': ' | '.join(d['perfis'])}
        if e is None:
            base.update({'atinge_alvo': False,
                         'CLmax_max_varredura': max(v['CLmax']
                                                    for v in d['varredura'])})
        else:
            base.update({'atinge_alvo': True,
                         'washout_deg': e['washout_deg'],
                         'iw_deg': e['fwd_trim']['iw_deg'],
                         'it_fwd_deg': e['fwd_trim']['it_deg'],
                         'it_aft_deg': e['aft_trim']['it_deg'],
                         'CLmax_fwd_trim': e['fwd_trim']['CLmax'],
                         'CLmax_fwd_livre': e['fwd_livre']['CLmax'],
                         'CLmax_aft_trim': e['aft_trim']['CLmax'],
                         'CLmax_aft_livre': e['aft_livre']['CLmax'],
                         'eta_estol': e['fwd_trim']['eta_estol'],
                         'CD_cr_fwd': e['fwd_trim']['CD_cr'],
                         'e_cr_fwd': e['fwd_trim']['e_cr'],
                         'alpha_cr_deg': e['fwd_trim']['alpha_cr_deg']})
        linhas.append(base)
    campos = []
    for ln in linhas:
        campos += [k for k in ln if k not in campos]
    with open(os.path.join(OUT, 'resumo.csv'), 'w', newline='',
              encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=campos)
        w.writeheader()
        w.writerows(linhas)
    return linhas


def main():
    global CRITERIO
    if '--sonico' in sys.argv:
        CRITERIO = 'sonico'
    global WASHOUTS
    if '--washouts' in sys.argv:
        WASHOUTS = [float(v) for v in
                    sys.argv[sys.argv.index('--washouts') + 1].split(',')]
    args = [a for a in sys.argv[1:] if not a.startswith('--')
            and not (sys.argv.index(a) > 0
                     and sys.argv[sys.argv.index(a) - 1] == '--washouts')]
    cfgs = args or list(CONFIGS)
    for cfg in cfgs:
        if any(arquivo_perfil(p) is None for p in CONFIGS[cfg]):
            print('pulando %s: perfil ainda nao otimizado' % cfg)
            continue
        estuda(cfg)
    resumo()


if __name__ == '__main__':
    main()
