'''
Metodo da secao critica (Lab 04, criterio oficial "roteiro") para uma asa com
perfis diferentes por secao (torcao aerodinamica) e torcao geometrica
arbitraria.

O que muda em relacao ao lab04_aero/q4_washout.py
-------------------------------------------------
  - cada SECTION da Wing pode ter seu proprio AFILE;
  - o limite cl_max de cada faixa do AVL e interpolado linearmente em y entre
    os cl_max(Re_local) dos perfis das duas secoes vizinhas - o mesmo esquema
    com que o AVL interpola a linha media entre secoes;
  - os modelos .avl e os .dat dos perfis ficam em avl_modelos/ (esta pasta);
    o AVL_package/ oficial nao e tocado.

O resto da cadeia e o do Lab 04: para cada configuracao, (1) o i_t e
reajustado para delta_e = 0 no ponto de projeto de cruzeiro (M 0,85,
C_L 0,4702); (2) o estol e procurado em baixa velocidade (V2, M 0,253) com o
criterio cl_norm(y) = cl_max_perfil(Re_local) e o alpha de estol e refinado
por Newton sobre o AVL real.
'''

import json
import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DESIGNTOOL_DIR = os.path.abspath(os.path.join(HERE, '..'))
LAB04 = os.path.join(DESIGNTOOL_DIR, 'lab04_aero')
AVL_OFICIAL = os.path.join(DESIGNTOOL_DIR, 'AVL_package')
MODELOS = os.path.join(HERE, 'avl_modelos')
for p in (LAB04, DESIGNTOOL_DIR):
    if p not in sys.path:
        sys.path.insert(0, p)

import avl_tools as at                                     # noqa: E402

# Pasta de trabalho do AVL desta analise: copia dos arquivos oficiais + perfis
# novos. O avl_tools copia dali o .avl, os .dat e o executavel.
os.makedirs(MODELOS, exist_ok=True)
for nome in os.listdir(AVL_OFICIAL):
    if nome.endswith(('.avl', '.dat')) or nome == os.path.basename(at.AVL_EXE):
        dst = os.path.join(MODELOS, nome)
        if not os.path.exists(dst):
            shutil.copy2(os.path.join(AVL_OFICIAL, nome), dst)
at.AVLDIR = MODELOS

PP = json.load(open(os.path.join(LAB04, 'resultados_comum',
                                 'ponto_projeto.json'), encoding='utf-8'))
M_CR = PP['ponto_projeto']['M']
CL_PROJ = PP['ponto_projeto']['CL']
B2 = 0.5*PP['ponto_projeto']['bref']
M_BV = PP['baixa_velocidade']['M']
RE_M = PP['baixa_velocidade']['Re_por_metro']

IT_SONDA = (-3.0, -1.0)
A_SONDA = (0.0, 12.0)
A_GRADE = np.arange(-2.0, 26.0, 0.02)
N_ITER = 5
TOL_RAZAO = 2e-4


# ---------------------------------------------------------------- geometria

def secoes_asa(arquivo='fwd.avl'):
    '''[(y, corda, torcao, afile)] das SECTIONs da Wing.'''
    linhas = open(os.path.join(MODELOS, arquivo),
                  encoding='utf-8').read().splitlines()
    out, surf = [], None
    for k, ln in enumerate(linhas):
        s = ln.strip().upper()
        if s == 'SURFACE':
            surf = linhas[k + 1].strip()
        elif s == 'SECTION' and surf == 'Wing':
            c = linhas[k + 1].split()
            af = None
            j = k + 2
            while j < len(linhas) and linhas[j].strip().upper() not in (
                    'SECTION', 'SURFACE'):
                if linhas[j].strip().upper() == 'AFILE':
                    af = linhas[j + 1].strip()
                j += 1
            out.append((float(c[1]), float(c[3]), float(c[4]), af))
    return out


def escreve_avl(origem, destino, afiles=None, torcoes=None, titulo=None,
                angulo=None):
    '''Copia origem -> destino trocando AFILE e/ou torcao das secoes da Wing.

    afiles, torcoes: listas com um valor por SECTION da Wing (None = mantem).
    angulo: novo cartao ANGLE da Wing (incidencia da asa); None = mantem.
    '''
    linhas = open(os.path.join(MODELOS, origem),
                  encoding='utf-8').read().splitlines()
    saida, surf, isec = [], None, -1
    k = 0
    while k < len(linhas):
        ln = linhas[k]
        s = ln.strip().upper()
        if k == 0 and titulo:
            saida.append(titulo)
            k += 1
            continue
        if s == 'SURFACE':
            surf = linhas[k + 1].strip()
        if s == 'ANGLE' and surf == 'Wing' and angulo is not None:
            saida += [ln, '%.4f' % angulo]
            k += 2
            continue
        if s == 'SECTION' and surf == 'Wing':
            isec += 1
            saida.append(ln)
            campos = linhas[k + 1].split()
            if torcoes is not None and torcoes[isec] is not None:
                campos[4] = '%.4f' % torcoes[isec]
            saida.append(' '.join(campos))
            k += 2
            continue
        if s == 'AFILE' and surf == 'Wing' and afiles is not None \
                and afiles[isec] is not None:
            saida += [ln, afiles[isec]]
            k += 2
            continue
        saida.append(ln)
        k += 1
    with open(os.path.join(MODELOS, destino), 'w', encoding='utf-8',
              newline='\n') as f:
        f.write('\n'.join(saida) + '\n')
    return destino


def torcao_linear(eps_ponta, arquivo='fwd.avl'):
    '''Torcao linear 0 na raiz -> eps_ponta na ponta, nas secoes do arquivo.'''
    return [eps_ponta*y/B2 for y, _, _, _ in secoes_asa(arquivo)]


def grava_perfil(xy, nome):
    '''Grava o .dat do perfil em avl_modelos/ (formato XFOIL, com titulo).'''
    caminho = os.path.join(MODELOS, nome)
    with open(caminho, 'w', encoding='utf-8', newline='\n') as f:
        f.write(os.path.splitext(nome)[0] + '\n')
        for x, y in xy:
            f.write('%13.9f %13.9f\n' % (x, y))
    return nome


# ------------------------------------------------------------- limite cl_max

def limite_faixas(w, secoes, curvas):
    '''cl_max de cada faixa do AVL.

    secoes: [(y, corda, torcao, afile)] ; curvas: {afile: fn(Re) -> cl_max}.
    Em cada faixa: cl_max dos dois perfis vizinhos no Re local, interpolado
    linearmente em y entre as secoes.
    '''
    ys = np.array([s[0] for s in secoes])
    y = w['Yle']
    Re = RE_M*w['Chord']
    lim = np.empty_like(y)
    for i, (yy, R) in enumerate(zip(y, Re)):
        j = int(np.clip(np.searchsorted(ys, yy) - 1, 0, len(ys) - 2))
        t = float(np.clip((yy - ys[j])/(ys[j + 1] - ys[j]), 0.0, 1.0))
        c0 = float(np.atleast_1d(curvas[secoes[j][3]](R))[0])
        c1 = float(np.atleast_1d(curvas[secoes[j + 1][3]](R))[0])
        lim[i] = (1 - t)*c0 + t*c1
    return lim


def angulo_asa(arquivo):
    '''Cartao ANGLE da Wing.'''
    linhas = open(os.path.join(MODELOS, arquivo),
                  encoding='utf-8').read().splitlines()
    surf = None
    for k, ln in enumerate(linhas):
        s = ln.strip().upper()
        if s == 'SURFACE':
            surf = linhas[k + 1].strip()
        elif s == 'ANGLE' and surf == 'Wing':
            return float(linhas[k + 1].split()[0])
    return 0.0


# --------------------------------------------------------------- nucleo AVL


def nivela_fuselagem(escreve, iw0, tag, tol=0.05, n_max=3):
    '''Incidencia da asa (ANGLE) que poe a fuselagem a alpha = 0 no ponto de
    projeto de cruzeiro, trimado - o criterio do item 3 do Lab 04 ("a
    fuselagem voa nivelada"). escreve(iw) grava o .avl e devolve o nome.

    O alpha de fuselagem cai praticamente 1:1 com o ANGLE; o i_t usado na
    sondagem nao importa porque o profundor trima.'''
    iw = iw0
    for _ in range(n_max):
        arq = escreve(iw)
        r = at.run_cases(arq, M_CR, [{'CL': CL_PROJ, 'trim': True}], it=-2.0,
                         tag=tag + '_iw')[0]
        if abs(r['Alpha']) < tol:
            break
        iw += r['Alpha']
    return iw, arq


def resolve_it(arq, tag):
    '''i_t que anula o profundor no ponto de projeto (item 3 do Lab 04).'''
    des = []
    for n, it in enumerate(IT_SONDA):
        r = at.run_cases(arq, M_CR, [{'CL': CL_PROJ, 'trim': True}], it=it,
                         tag='%s_it%d' % (tag, n))[0]
        des.append(r['elevator'])
    i0, i1 = IT_SONDA
    return i0 + (0.0 - des[0])*(i1 - i0)/(des[1] - des[0])


def _modelo_linear(p0, p1, lim):
    w0, w1 = at.wing_strips(p0['fs']), at.wing_strips(p1['fs'])
    a0, a1 = A_SONDA
    A = w0['cl_norm']/lim
    B = (w1['cl_norm'] - w0['cl_norm'])/lim/(a1 - a0)
    raz = (A[:, None] + B[:, None]*(A_GRADE - a0)[None, :]).max(axis=0)
    CL = p0['CLtot'] + (p1['CLtot'] - p0['CLtot'])*(A_GRADE - a0)/(a1 - a0)
    return raz, CL


def _alpha_estol(raz):
    if raz[0] >= 1.0:
        raise RuntimeError('ja estolado em alpha=%.2f' % A_GRADE[0])
    if raz[-1] <= 1.0:
        raise RuntimeError('sem estol ate alpha=%.2f' % A_GRADE[-1])
    k = int(np.argmax(raz >= 1.0))
    return float(np.interp(1.0, raz[k-1:k+1], A_GRADE[k-1:k+1]))


def analisa(arq, curvas, tag, it=None, casos=('livre', 'trim'),
            cruzeiro=True):
    '''Cadeia completa: i_t (se None), cruzeiro e estol pela secao critica.

    Devolve dict com it, cruzeiro e, por caso ('livre'/'trim'), alpha_max,
    CLmax, delta_e, eta do estol e as distribuicoes.
    '''
    secoes = secoes_asa(arq)
    if it is None:
        it = resolve_it(arq, tag)
    saida = {'arquivo': arq, 'it_deg': float(it),
             'secoes': [list(s) for s in secoes]}
    if cruzeiro:
        cr = at.run_cases(arq, M_CR, [{'CL': CL_PROJ, 'trim': True}], it=it,
                          tag=tag + '_cr')[0]
        saida['cruzeiro'] = {'CD': float(cr['CDtot']), 'e': float(cr['e']),
                             'CDind': float(cr['CDind']),
                             'alpha_deg': float(cr['Alpha']),
                             'delta_e_deg': float(cr['elevator']),
                             'Cm': float(cr['Cmtot'])}

    trims = {'livre': False, 'trim': True}
    sonda = at.run_cases(
        arq, M_BV, [{'alpha': a, 'trim': trims[c]}
                    for c in casos for a in A_SONDA], it=it, tag=tag + '_sd')
    lim = limite_faixas(at.wing_strips(sonda[0]['fs']), secoes, curvas)

    alpha, incl, prev = {}, {}, {}
    for n, c in enumerate(casos):
        raz, CL = _modelo_linear(sonda[2*n], sonda[2*n + 1], lim)
        a = _alpha_estol(raz)
        alpha[c] = a
        prev[c] = float(np.interp(a, A_GRADE, CL))
        incl[c] = float(np.interp(a + 0.25, A_GRADE, raz)
                        - np.interp(a - 0.25, A_GRADE, raz))/0.5

    for k in range(N_ITER):
        conf = at.run_cases(arq, M_BV, [{'alpha': alpha[c], 'trim': trims[c]}
                                        for c in casos],
                            it=it, tag='%s_cf%d' % (tag, k))
        razr = {c: float(np.nanmax(at.wing_strips(r['fs'])['cl_norm']/lim))
                for c, r in zip(casos, conf)}
        if max(abs(v - 1.0) for v in razr.values()) < TOL_RAZAO:
            break
        for c, v in razr.items():
            alpha[c] += (1.0 - v)/incl[c]

    for c, r in zip(casos, conf):
        w = at.wing_strips(r['fs'])
        raz = w['cl_norm']/lim
        i = int(np.argmax(raz))
        plat = (w['Yle']/B2)[raz > 0.97]
        saida[c] = {'alpha_max_deg': float(alpha[c]),
                    'CLmax': float(r['CLtot']),
                    'CLmax_previsto': prev[c],
                    'delta_e_deg': float(r['elevator']),
                    'Cm': float(r['Cmtot']),
                    'eta_estol': float(w['Yle'][i]/B2),
                    'razao_final': float(raz[i]),
                    'eta_plat_ini': float(plat.min()),
                    'eta_plat_fim': float(plat.max()),
                    'dist': {'eta': (w['Yle']/B2).tolist(),
                             'chord': w['Chord'].tolist(),
                             'cl': w['cl'].tolist(),
                             'cl_norm': w['cl_norm'].tolist(),
                             'clmax_lim': lim.tolist(),
                             'razao': raz.tolist()}}
    return saida
