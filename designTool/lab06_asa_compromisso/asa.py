'''
Estudo da asa (AVL) para os perfis de compromisso.

Reaproveita a cadeia do Magrinho (lab06_perfis_clmax/asa_avl.py), que e a do
Lab 04 com um perfil por secao:
  1. ANGLE da asa para a fuselagem voar nivelada no cruzeiro (M 0,85,
     C_L 0,4702, trimado);
  2. i_t que zera o profundor no cruzeiro;
  3. CD e e de cruzeiro no AVL;
  4. secao critica em V2 (M 0,253) com o cl_max de cada faixa interpolado em
     y entre os perfis vizinhos (CG dianteiro, livre e trimado).

Diferencas: os .avl e .dat ficam em avl_modelos/ DESTA pasta (a pasta do
Magrinho e o AVL_package oficial nao sao tocados) e as curvas cl_max(Re) vem
do xfoil.exe do Windows (avaliador.avalia_clmax), inclusive a do Lab 03.
'''

import os
import shutil

import numpy as np

import comum as c
import avaliador as av

import avl_tools as at                                       # noqa: E402

# importa o asa_avl sem deixar ele copiar o avl337.exe para a pasta do
# Magrinho (o laco de copia roda no import e compara o nome do executavel)
_exe = at.AVL_EXE
at.AVL_EXE = os.path.join(os.path.dirname(_exe), '__nao_copiar__')
import asa_avl as aa                                         # noqa: E402
at.AVL_EXE = _exe

MODELOS = os.path.join(c.HERE, 'avl_modelos')
AVL_OFICIAL = os.path.join(c.DESIGNTOOL, 'AVL_package')
os.makedirs(MODELOS, exist_ok=True)
for nome in os.listdir(AVL_OFICIAL):
    if nome.endswith(('.avl', '.dat')) or nome == os.path.basename(at.AVL_EXE):
        dst = os.path.join(MODELOS, nome)
        if not os.path.exists(dst):
            shutil.copy2(os.path.join(AVL_OFICIAL, nome), dst)
aa.MODELOS = MODELOS
at.AVLDIR = MODELOS

ALVO_DT = 1.303953078473012       # C_Lmax limpo do designTool (Atividade 06)


def curva(nome, x):
    '''fn(Re) -> cl_max, interpolacao linear em log(Re), patamar nas pontas
    (igual ao Lab 04 e ao curvas_clmax.interpolador).'''
    res = av.avalia_clmax({nome: x}, verbose=False)[nome]
    ok = sorted((s for s in res if np.isfinite(s['clmax'])),
                key=lambda s: s['Re'])
    lR = np.log10([s['Re'] for s in ok])
    cm = np.array([s['clmax'] for s in ok])

    def fn(Re):
        return np.interp(np.log10(np.atleast_1d(Re)), lR, cm)
    return fn


def prepara(perfis_secoes, xs):
    '''perfis_secoes: nome por SECTION da Wing (6); xs: {nome: x}.
    Grava os .dat e devolve (curvas por afile, afiles).'''
    curvas, afiles = {}, []
    for nome in perfis_secoes:
        dat = nome + '.dat'
        if dat not in curvas:
            grava_dat(nome, xs[nome])
            curvas[dat] = curva(nome, xs[nome])
        afiles.append(dat)
    return curvas, afiles


def grava_dat(nome, x):
    '''Grava avl_modelos/<nome>.dat so se nao existir ou tiver mudado: com
    varios processos, regravar um .dat que outro processo esta copiando da
    "Permission denied" no Windows.'''
    xy, _ = c.geometria(np.asarray(x))
    txt = nome + '\n' + ''.join('%13.9f %13.9f\n' % (a, b) for a, b in xy)
    arq = os.path.join(MODELOS, nome + '.dat')
    if os.path.exists(arq):
        with open(arq, encoding='utf-8') as f:
            if f.read() == txt:
                return arq
    tmp = arq + '.%d.tmp' % os.getpid()
    with open(tmp, 'w', encoding='utf-8', newline='\n') as f:
        f.write(txt)
    os.replace(tmp, arq)
    return arq


def roda(tag, perfis_secoes, xs, eps, cg='fwd', iw=None,
         casos=('livre', 'trim')):
    '''Uma asa (perfis por secao + washout linear eps na ponta).'''
    curvas, afiles = prepara(perfis_secoes, xs)
    origem = cg + '.avl'

    def escreve(ang):
        return aa.escreve_avl(origem, '%s_%s.avl' % (tag, cg), afiles=afiles,
                              torcoes=aa.torcao_linear(eps, origem),
                              titulo='NJ-0502 %s | %s | washout %.2f | '
                                     'ANGLE %.3f' % (cg.upper(), tag, eps,
                                                     ang),
                              angulo=ang)
    if iw is None:
        iw, arq = aa.nivela_fuselagem(escreve, aa.angulo_asa(origem),
                                      '%s_%s' % (tag, cg))
    else:
        arq = escreve(iw)
    r = aa.analisa(arq, curvas, '%s_%s' % (tag, cg), casos=casos)
    r['washout_deg'] = float(eps)
    r['iw_deg'] = float(iw)
    return r


def resumo(r):
    return {'washout_deg': r['washout_deg'], 'iw_deg': r['iw_deg'],
            'it_deg': r['it_deg'],
            'CLmax_trim': r['trim']['CLmax'],
            'CLmax_livre': r['livre']['CLmax'],
            'alpha_max_deg': r['trim']['alpha_max_deg'],
            'delta_e_estol_deg': r['trim']['delta_e_deg'],
            'eta_estol': r['trim']['eta_estol'],
            'CD_cr': r['cruzeiro']['CD'], 'e_cr': r['cruzeiro']['e'],
            'CDind_cr': r['cruzeiro']['CDind'],
            'alpha_cr_deg': r['cruzeiro']['alpha_deg']}
