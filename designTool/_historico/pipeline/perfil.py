'''Lab 03: ponto de projeto, Euler/CST no cruzeiro, XFOIL clmax na decolagem.'''

import os
import pickle
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
LAB04 = os.path.join(ROOT, 'lab04_aero')
OPTDIR = os.path.join(ROOT, 'lab02_opt', 'otimizacao_NJ0502')
AIRFOIL_PKG = os.path.join(ROOT, 'lab03_perfil', 'airfoil_mod', 'airfoil_mod')
EULER_OPT = os.path.join(ROOT, 'lab03_perfil', 'eulerblock', 'package',
                         'run_cases', '03_optimize')
AVLDIR = os.path.join(ROOT, 'AVL_package')
DAT = os.path.join(AVLDIR, 'airfoil_lab03.dat')
for p in (ROOT, LAB04, OPTDIR, AIRFOIL_PKG, HERE):
    if p not in sys.path:
        sys.path.insert(0, p)

import opt_common as oc
import ponto_projeto as pj
import xfoil_perfil as xp
import airfoil_mod as am
from pipeline import estado, requisitos


def ponto_projeto(ap=None):
    ap = oc.run_designTool(oc.get_baseline()) if ap is None else ap
    return ap, pj.ponto_projeto(ap)


def exporta_cst(Al, Au, destino=DAT, n=161):
    x = am.cos_bunching(0.0, 1.0, n)
    foil = am.cstfoil(list(Au), list(Al), x, N1=0.5, N2=1.0, tte=0.0,
                      plot=False)
    xy = np.column_stack([foil['x_coord'], foil['y_coord']])
    # AVL: sem linha de titulo (como airfoil_lab03.dat vigente)
    with open(destino, 'w', encoding='utf-8', newline='\n') as f:
        for x, y in xy:
            f.write('%16.13f %16.13f\n' % (x, y))
    return destino, float(foil['max_thickness'])


def roda_euler(clref):
    '''Otimizacao CST do Lab 03 no diretorio 03_optimize. Devolve Al, Au, CL, CD.'''
    env = os.environ.copy()
    env['NJ0502_CLREF'] = '%.10f' % clref
    print('Euler/CST: CLref = %.4f  (pode levar dezenas de minutos)' % clref)
    proc = subprocess.run([sys.executable, 'optimize.py'],
                          cwd=EULER_OPT, env=env)
    if proc.returncode != 0:
        raise RuntimeError('optimize.py falhou (codigo %d)' % proc.returncode)
    pkl = os.path.join(EULER_OPT, 'opt_results.pickle')
    with open(pkl, 'rb') as f:
        hist = pickle.load(f)
    Al = np.array(hist['Al'], dtype=float)
    Au = np.array(hist['Au'], dtype=float)
    CL = float(hist['CLhist'][-1])
    CD = float(hist['CDhist'][-1])
    dat, t = exporta_cst(Al, Au)
    print('  perfil gravado: %s  t/c_max=%.4f  CL=%.4f  CD=%.5f'
          % (dat, t, CL, CD))
    return {'Al': Al.tolist(), 'Au': Au.tolist(), 'CL': CL, 'CD': CD,
            'maxt': t, 'dat': dat, 'CLref': float(clref)}


def clmax_decolagem(ap):
    '''XFOIL no V2 / MAC, plano da corrente livre.'''
    bv = pj.condicao_baixa_velocidade(ap)
    G = ap['geometry']
    Re = float(bv['Re_por_metro'] * G['cm_w'])
    mach = float(bv['M'])
    print('XFOIL clmax decolagem: M=%.4f  Re_MAC=%.3e' % (mach, Re))
    data = xp.run_clmax(Re, mach, workdir=os.path.join(HERE, '_xfoil_tmp'))
    s = xp.summarize(data)
    clmax = float(s['clmax'])
    print('  clmax = %.3f  (alvo %.2f, faixa %.2f-%.2f)  estol=%s'
          % (clmax, requisitos.CLMAX_ALVO, requisitos.CLMAX_MIN,
             requisitos.CLMAX_MAX, s['stall_captured']))
    return {
        'clmax_w': clmax,
        'Re_MAC': Re,
        'M': mach,
        'alpha_clmax': s['alpha_clmax'],
        'stall_captured': bool(s['stall_captured']),
        'ok': requisitos.CLMAX_MIN <= clmax <= requisitos.CLMAX_MAX,
    }


def aplica_estado(st, euler=None, xfoil=None, CLref=None):
    st = st or estado.load() or estado.default_from_dt()
    st.setdefault('perfil', {})
    if CLref is not None:
        st['perfil']['CLref'] = float(CLref)
    if euler:
        st['perfil'].update(euler)
    if xfoil:
        st['perfil']['clmax_w'] = xfoil['clmax_w']
        st['perfil']['xfoil'] = xfoil
        st['inputs']['clmax_w'] = xfoil['clmax_w']
    estado.save(st)
    return st
