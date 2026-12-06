'''Lab 04: gera .avl, i_w (fuselagem nivelada), i_t, washout, SM AVL.'''

import os
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
LAB04 = os.path.join(ROOT, 'lab04_aero')
OPTDIR = os.path.join(ROOT, 'lab02_opt', 'otimizacao_NJ0502')
AVLDIR = os.path.join(ROOT, 'AVL_package')
TRAP = os.path.join(AVLDIR, 'estudo_quebra_asa', 'scripts')
for p in (ROOT, LAB04, OPTDIR, HERE):
    if p not in sys.path:
        sys.path.insert(0, p)

import avl_tools as at
import opt_common as oc
import ponto_projeto as pj
import q4_washout as wo
from pipeline import estado, requisitos


def _trap():
    '''Import tardio: _write_avl_trap -> avl_check nao pode patchear opt_common.'''
    if TRAP not in sys.path:
        sys.path.insert(0, TRAP)
    import _write_avl_trap as trap
    return trap


def _cdp(ap):
    return _trap().cruise_cd0(ap)


# Asa vigente, planta trapezoidal: otim_au1_175 nas estacoes y = 0 e
# 2,98 m, otim_au1_225 de y = 21,01 m ate a ponta. O AVL interpola os
# dois perfis entre 2,98 m e 21,01 m. A troca em y = 10 m cai nesse
# intervalo.
def perfil_vigente(y):
    return 'otim_au1_175.dat' if float(y) < 10.0 else 'otim_au1_225.dat'


def grava_par(ap, iw_deg, twist_deg=0.0):
    CDp = _cdp(ap)
    xf = ap['balance']['xcg_fwd']
    xa = ap['balance']['xcg_aft']
    trap = _trap()
    for tag, xref, nome in (('FWD', xf, 'fwd.avl'), ('AFT', xa, 'aft.avl')):
        path = os.path.join(AVLDIR, nome)
        header = ('NJ-0502 %s | asa vigente | otim_au1_175 + otim_au1_225 '
                  '| iw=%.3f twist=%+.1f' % (tag, iw_deg, twist_deg))
        trap.write_avl(path, header, ap, xref, CDp,
                       wing_angle=iw_deg, twist_tip=twist_deg,
                       airfoil=perfil_vigente)
    return CDp


def _set_angle(path, iw_deg):
    linhas = open(path, encoding='utf-8').read().splitlines()
    for i, ln in enumerate(linhas):
        if ln.strip().upper() == 'ANGLE':
            linhas[i + 1] = '%.4f' % iw_deg
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(linhas) + '\n')


def resolve_it(arquivo, mach, CL, tag='it'):
    return wo.resolve_it(arquivo, mach, CL, tag)


def alpha_cruzeiro(arquivo, mach, CL, it):
    r = at.run_cases(arquivo, mach, [{'CL': CL, 'trim': False}],
                     it=it, tag='a_cr')[0]
    return float(r['Alpha'])


def ajusta_iw(ap, mach, CL, iw0=4.5, twist_deg=0.0, nmax=8):
    '''ANGLE da asa ate |alpha_fuselagem| < ALPHA_FUSE_MAX_DEG.'''
    iw = float(iw0)
    hist = []
    for k in range(nmax):
        grava_par(ap, iw, twist_deg)
        it = resolve_it('aft.avl', mach, CL, 'iw%d' % k)
        a = alpha_cruzeiro('aft.avl', mach, CL, it)
        hist.append({'iw_deg': iw, 'it_aft_deg': it, 'alpha_deg': a})
        print('  i_w = %+.3f deg  ->  alpha_fuse = %+.3f deg  (it_aft=%+.3f)'
              % (iw, a, it))
        if abs(a) <= requisitos.ALPHA_FUSE_MAX_DEG:
            _set_angle(os.path.join(AVLDIR, 'fwd.avl'), iw)
            return iw, it, hist
        iw = iw - a
    raise RuntimeError('i_w nao convergiu (|alpha|=%.3f deg)' % a)


def sm_aft_avl(mach, CL, it, xcg_aft, cref):
    '''Xnp e SM no CG traseiro via st, sem trimagem.'''
    wd = os.path.join(LAB04, '_avl_tmp', '%d_sm' % os.getpid())
    os.makedirs(wd, exist_ok=True)
    for name in os.listdir(AVLDIR):
        if name.endswith(('.avl', '.dat', '.exe')):
            src, dst = os.path.join(AVLDIR, name), os.path.join(wd, name)
            if (not os.path.exists(dst)
                    or os.path.getmtime(src) > os.path.getmtime(dst)):
                shutil.copy2(src, dst)
    script = '\n'.join([
        'load aft.avl', 'oper', 'm', 'mn %.6f' % mach, '',
        'a c %.6f' % CL, 'd4 d4 0.0', 'de', '1 %.6f' % it, '',
        'x', 'st', 'sm_st.txt', '', 'quit', '',
    ])
    subprocess.run([os.path.join(wd, 'avl337.exe')], input=script,
                   capture_output=True, text=True, cwd=wd, timeout=180)
    st = os.path.join(wd, 'sm_st.txt')
    if not os.path.isfile(st):
        shutil.rmtree(wd, ignore_errors=True)
        raise RuntimeError('AVL nao gravou st da SM')
    d = at.read_derivs(st)
    shutil.rmtree(wd, ignore_errors=True)
    xnp = float(d.get('Xnp', d.get('Xnp,ref', float('nan'))))
    sm = (xnp - xcg_aft) / cref
    return xnp, sm


def varre_washout():
    print('Varredura de washout (q4_washout.calcula)...')
    dados = wo.calcula()
    wo.escreve_saidas(dados)
    return dados


def aplica_twist(ap, iw_deg, twist_deg):
    CDp = grava_par(ap, iw_deg, twist_deg)
    return CDp


def aplica_estado(st, avl_info):
    st = st or estado.load() or estado.default_from_dt()
    st.setdefault('avl', {})
    st['avl'].update(avl_info)
    estado.save(st)
    return st
