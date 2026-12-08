'''
Base comum do estudo da asa de compromisso (cruzeiro x C_Lmax).

Caminhos, perfis de referencia em CST e as duas avaliacoes de perfil:

  - cruzeiro: Euler do Lab 03 (eulerblock.exe, so Windows), M 0,85,
    cl = cl_ref = 0,4710, mesma malha e solver do find_alpha.py/single_run.py
    do Lab 03 (Nchord 31, NJ 49, s0 5e-3, 2a ordem, CFL 0,2, res_tol 1e-6);
  - baixa velocidade: cl_max do XFOIL (xfoil.exe do Lab 03) em M_V2 = 0,253,
    pelo procedimento do Lab 04 (via lab06_perfis_clmax/xfoil_tools.py).

O eulerblock.exe escreve grid.xyz/settings.txt/wall.dat na pasta corrente:
cada processo trabalha na sua propria pasta temporaria.
'''

import os
import sys
import tempfile

# um thread de BLAS por processo: com o pool de 16-20 processos, o OpenBLAS
# reservava buffers para todos os nucleos em cada um (~1 GB por processo) e
# o Windows ficou sem memoria virtual (WinError 1455)
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np                                          # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DESIGNTOOL = os.path.abspath(os.path.join(HERE, '..'))
LAB03 = os.path.join(DESIGNTOOL, 'lab03_perfil')
LAB04 = os.path.join(DESIGNTOOL, 'lab04_aero')
MAGRINHO = os.path.join(DESIGNTOOL, 'lab06_perfis_clmax')
EB_PATH = os.path.join(LAB03, 'eulerblock', 'package')
AM_PATH = os.path.join(LAB03, 'airfoil_mod', 'airfoil_mod')
RES = os.path.join(HERE, 'resultados')

for p in (AM_PATH, EB_PATH, MAGRINHO, LAB04, DESIGNTOOL):
    if p not in sys.path:
        sys.path.insert(0, p)
# esta pasta na frente: a do Magrinho tambem tem um estudo_asa.py
while HERE in sys.path:
    sys.path.remove(HERE)
sys.path.insert(0, HERE)

import airfoil_mod as am                                    # noqa: E402

# ------------------------------------------------------------ condicoes
MACH_CR = 0.85
CL_REF = 0.470976947932197          # lab03 resultados_airfoil_mod
M_V2 = 0.25274924699440315          # lab04 resultados_comum/ponto_projeto.json
RE_M = 5813912.058924929            # Re por metro na V2

# ------------------------------------------------------------ perfis (CST)
# x = [Al1..Al4, Au1..Au4], N1 = 0,5, N2 = 1 (igual ao Lab 03)
PERFIS = {
    # Lab 03 (otimizado no Euler com Au1 >= 0,125) = AVL_package/airfoil_lab03
    'lab03': [-0.23215128, -0.0790825, -0.29435541, -0.04999951,
              0.12500009, 0.06519291, 0.25440676, 0.14671492],
    # Magrinho, rodada 2 (lab06_perfis_clmax/resultados/perfis_v2)
    'raiz2_cm06': [-0.247998, -0.084259, -0.122699, -0.055119,
                   0.244391, 0.054362, 0.435123, 0.101954],
    'ponta2_cm14': [-0.227898, -0.064263, -0.062523, -0.055419,
                    0.246688, 0.050224, 0.456893, 0.381534],
}
X_CST = (1 - np.cos(np.linspace(0, 1, 81)*np.pi))/2


def carrega_perfis_magrinho():
    '''Coeficientes CST completos (sem arredondamento) dos perfis v2.'''
    import json
    for nome in ('raiz2_cm06', 'ponta2_cm14', 'raiz2_cm10', 'ponta2_cm10'):
        arq = os.path.join(MAGRINHO, 'resultados', 'perfis_v2', nome + '.json')
        if os.path.exists(arq):
            d = json.load(open(arq, encoding='utf-8'))
            PERFIS[nome] = list(d['Al']) + list(d['Au'])


carrega_perfis_magrinho()


def geometria(x):
    '''(xy no formato XFOIL extradorso->BA->intradorso, dict do cstfoil).'''
    Al, Au = list(x[:4]), list(x[4:8])
    af = am.cstfoil(Au, Al, X_CST)
    xy = np.column_stack([af['x_coord'], af['y_coord']])[::-1]
    return xy, af


def espessura(xy, xs=(0.2, 0.4, 0.6)):
    i = int(np.argmin(xy[:, 0]))
    a, b = xy[:i + 1][::-1], xy[i:]
    a = a[np.argsort(a[:, 0])]
    b = b[np.argsort(b[:, 0])]
    return [float(abs(np.interp(x, a[:, 0], a[:, 1])
                      - np.interp(x, b[:, 0], b[:, 1]))) for x in xs]


# ------------------------------------------------------------ Euler
EULER = dict(order=2, iter=20000, dt=1e-3, CFL=0.2, use_local_dt=1,
             res_NK=1e-4, res_tol=1e-6, Nchord=31, NJ=49, s0=0.5e-2)


def _eb():
    import warnings
    warnings.filterwarnings('ignore', category=SyntaxWarning)
    from eulerblock import euler_mod as eb
    return eb


def euler_ponto(x, alpha_deg, reinit=0, workdir=None, silencioso=True):
    '''(CL, CD, CM) do Euler para o perfil x em alpha (graus).'''
    eb = _eb()
    wd = workdir or tempfile.mkdtemp(prefix='eb_')
    os.makedirs(wd, exist_ok=True)
    cwd = os.getcwd()
    os.chdir(wd)
    if silencioso:                     # o .exe e o gridgen imprimem muito
        sys.stdout.flush()
        fd_out = os.dup(1)
        nul = os.open(os.devnull, os.O_WRONLY)
        os.dup2(nul, 1)
    try:
        r = eb.run_cst(list(x[:4]), list(x[4:8]), EULER['Nchord'],
                       np.radians(alpha_deg), MACH_CR, 1.4, EULER['order'],
                       EULER['iter'], EULER['dt'], EULER['CFL'],
                       EULER['use_local_dt'], EULER['res_NK'],
                       EULER['res_tol'], reinit, adj_funcs=[], plot=False,
                       NJ=EULER['NJ'], s0=EULER['s0'])
    finally:
        if silencioso:
            sys.stdout.flush()
            os.dup2(fd_out, 1)
            os.close(fd_out)
            os.close(nul)
        os.chdir(cwd)
    return float(r['CL']), float(r['CD']), float(r['CM'])


def euler_cruzeiro(x, alpha0=1.5, workdir=None, tol=5e-4, verbose=False):
    '''cd no cl_ref: duas sondas + secante (como o find_alpha.py do Lab 03).

    Devolve dict com alpha, cl, cd, cm e o historico. A primeira rodada
    reinicializa a solucao; as seguintes partem da anterior (reinit=1 no
    eulerblock significa "le a solucao anterior").'''
    wd = workdir or tempfile.mkdtemp(prefix='ebc_')
    pts = []

    def run(a, reinit):
        cl, cd, cm = euler_ponto(x, a, reinit, wd)
        pts.append((a, cl, cd, cm))
        if verbose:
            print('    a=%.3f cl=%.4f cd=%.5f' % (a, cl, cd), flush=True)
        return cl

    run(alpha0, 0)
    run(alpha0 + 0.5, 1)
    for _ in range(5):
        ok = [p for p in pts if np.isfinite(p[1])]
        if len(ok) < 2:
            break
        ok = sorted(ok, key=lambda p: abs(p[1] - CL_REF))[:2]
        (a0, c0), (a1, c1) = (ok[0][0], ok[0][1]), (ok[1][0], ok[1][1])
        if abs(c0 - CL_REF) < tol:
            break
        if abs(c1 - c0) < 1e-6:
            break
        a = a0 - (c0 - CL_REF)*(a0 - a1)/(c0 - c1)
        a = float(np.clip(a, a0 - 3.0, a0 + 3.0))
        run(a, 1)
    return fecha_cl_ref({'pts': pts}, tol)


def fecha_cl_ref(r, tol=5e-4):
    '''Escolhe o ponto mais proximo do cl_ref; se o erro passar de tol
    (perfis muito arqueados tem cl(alpha) instavel no Euler e a secante nao
    fecha), interpola alpha/cd/cm linearmente entre o par de pontos que
    cerca o cl_ref mais de perto.'''
    pts = [p for p in r['pts'] if np.isfinite(p[1])]
    if not pts:
        r.update(alpha=np.nan, cl=np.nan, cd=np.nan, cm=np.nan,
                 interpolado=False)
        return r
    best = min(pts, key=lambda p: abs(p[1] - CL_REF))
    r.update(alpha=best[0], cl=best[1], cd=best[2], cm=best[3],
             interpolado=False)
    if abs(best[1] - CL_REF) > tol:
        abaixo = [p for p in pts if p[1] < CL_REF]
        acima = [p for p in pts if p[1] > CL_REF]
        if abaixo and acima:
            p0 = max(abaixo, key=lambda p: p[1])
            p1 = min(acima, key=lambda p: p[1])
            t = (CL_REF - p0[1])/(p1[1] - p0[1])
            r.update(alpha=p0[0] + t*(p1[0] - p0[0]), cl=CL_REF,
                     cd=p0[2] + t*(p1[2] - p0[2]),
                     cm=p0[3] + t*(p1[3] - p0[3]), interpolado=True)
    return r


# ------------------------------------------------------------ XFOIL
CORDAS = np.array([2.0044, 3.0, 4.0, 5.0, 6.9041, 10.0221])   # ponta -> raiz


def clmax_xfoil(x, Re):
    '''cl_max completo (procedimento do Lab 04) no xfoil.exe do Windows.'''
    import xfoil_tools as xt
    xy, _ = geometria(x)
    s, data = xt.clmax(xy, Re, M_V2)
    return s


def clmax_rapido(x, Re):
    import xfoil_tools as xt
    xy, _ = geometria(x)
    return xt.clmax_rapido(xy, Re, M_V2)
