'''
Driver do XFOIL para qualquer perfil (coordenadas), no mesmo procedimento do
Lab 04 (lab04_aero/xfoil_perfil.py): PPAR com 200 paineis e concentracao 0,45
no bordo de fuga, ITER 200, varredura de alpha ate o estol com retomada em
passo menor quando o XFOIL perde a convergencia antes do pico.

Binario: no macOS/Linux usa bin/xfoil (XFOIL 6.99 compilado com gfortran a
partir do fonte do MIT); no Windows, o xfoil.exe do Lab 03.
Atencao: o binario do Mac da cl_max 1,4-2,1% MENOR que o .exe do Windows para
o mesmo perfil (verificado no airfoil_lab03: 1,5054 x 1,5262 em Re 1,165e7).
Por isso todas as comparacoes desta pasta usam o mesmo binario, inclusive a
linha de base.
'''

import os
import shutil
import subprocess
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DESIGNTOOL_DIR = os.path.abspath(os.path.join(HERE, '..'))
if os.name == 'nt':
    XFOIL_EXE = os.path.join(DESIGNTOOL_DIR, 'lab03_perfil', 'analise_xfoil',
                             'xfoil.exe')
else:
    XFOIL_EXE = os.path.join(HERE, 'bin', 'xfoil')


def escreve_dat(xy, path, titulo='AF'):
    '''xy: (n, 2) no formato do XFOIL (BF -> extradorso -> BA -> intradorso -> BF).'''
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(titulo + '\n')
        for x, y in xy:
            f.write('%13.9f %13.9f\n' % (x, y))
    return path


def le_polar(path):
    rows, started = [], False
    with open(path, encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.strip().startswith('------'):
                started = True
                continue
            if started and line.strip():
                try:
                    rows.append([float(v) for v in line.split()[:7]])
                except ValueError:
                    pass
    # colunas: alpha CL CD CDp CM Top_Xtr Bot_Xtr
    return np.array(rows).reshape(-1, 7)


def polar(xy, Re, mach, a0, a1, da, iters=200, npanel=200, te_bunch=0.45,
          workdir=None, timeout=240):
    own = workdir is None
    wd = workdir or tempfile.mkdtemp(prefix='xf_')
    os.makedirs(wd, exist_ok=True)
    escreve_dat(xy, os.path.join(wd, 'af.dat'))
    pol = os.path.join(wd, 'polar.txt')
    if os.path.exists(pol):
        os.remove(pol)
    cmds = ['PLOP', 'G', '',
            'LOAD af.dat',
            'PPAR', 'T', '%g' % te_bunch, 'N', '%d' % npanel, '', '',
            'OPER', 'ITER', '%d' % iters,
            'VISC', '%g' % Re, 'MACH', '%g' % mach,
            'PACC', 'polar.txt', '',
            'ASEQ', '%g' % a0, '%g' % a1, '%g' % da,
            'PACC', '', 'QUIT', '']
    try:
        proc = subprocess.run([XFOIL_EXE], input='\n'.join(cmds), text=True,
                              cwd=wd, capture_output=True, timeout=timeout)
        out = proc.stdout
    except subprocess.TimeoutExpired as e:
        out = str(e.stdout) + '\n*** TIMEOUT ***'
    data = le_polar(pol) if os.path.exists(pol) else np.zeros((0, 7))
    if own:
        shutil.rmtree(wd, ignore_errors=True)
    return data, out


def _junta(a, b):
    if len(a) == 0:
        return b
    if len(b) == 0:
        return a
    d = {round(r[0], 4): r for r in b}
    d.update({round(r[0], 4): r for r in a})
    return np.array([d[k] for k in sorted(d)])


def resumo(data, fit_range=(0.0, 4.0)):
    '''cl_max, alpha do cl_max, cl_alpha, alpha_zl e cm em alpha = 0.'''
    nan = float('nan')
    if len(data) == 0:
        return {'clmax': nan, 'alpha_clmax': nan, 'cla_per_rad': nan,
                'alpha_zl': nan, 'cm0': nan, 'stall_captured': False, 'n': 0}
    alpha, cl, cm = data[:, 0], data[:, 1], data[:, 4]
    i = int(np.argmax(cl))
    after = cl[i+1:]
    stall = bool(len(after) >= 2 and np.min(after) < cl[i] - 0.02)
    m = (alpha >= fit_range[0]) & (alpha <= fit_range[1])
    if m.sum() >= 3:
        p = np.polyfit(alpha[m], cl[m], 1)
        cla, a0l = p[0], -p[1]/p[0]
    else:
        cla, a0l = nan, nan
    # cm em alpha = 0 (ou no primeiro ponto convergido ate 2 graus)
    cm0 = float(np.interp(0.0, alpha, cm)) if alpha.min() <= 2.0 else nan
    return {'clmax': float(cl[i]), 'alpha_clmax': float(alpha[i]),
            'cla_per_rad': float(cla*180/np.pi), 'alpha_zl': float(a0l),
            'cm0': cm0, 'stall_captured': stall, 'n': int(len(alpha))}


def clmax(xy, Re, mach, a0=-2.0, a1=24.0, da=0.25, retries=3, workdir=None,
          rapido=False):
    '''cl_max do perfil. rapido=True usa passo 0,5 grau (para otimizacao).'''
    if rapido:
        da = 0.5
    own = workdir is None
    base = workdir or tempfile.mkdtemp(prefix='xfc_')
    os.makedirs(base, exist_ok=True)
    data, out = polar(xy, Re, mach, a0, a1, da,
                      workdir=os.path.join(base, 'sweep0'))
    for k in range(retries):
        s = resumo(data)
        if s['n'] == 0 or s['stall_captured'] or '*** TIMEOUT ***' in out:
            break
        a_last = float(data[:, 0].max())
        if a_last >= a1 - 1e-9:
            break
        start = max(a0, a_last - 1.0 - k*0.5)
        new, out = polar(xy, Re, mach, start, min(a1, a_last + 3.0), da/2,
                         workdir=os.path.join(base, 'retry%d' % (k+1)))
        if len(new) == 0 or new[:, 0].max() <= a_last + 1e-9:
            break
        data = _junta(data, new)
    # ultimo recurso: o XFOIL as vezes perde a convergencia num alpha antes do
    # estol e as retomadas nao passam dali; refaz o trecho final com outra
    # paginacao (240 paineis), passo 0,2 e mais iteracoes
    s = resumo(data)
    if s['n'] and not s['stall_captured'] and '*** TIMEOUT ***' not in out:
        a_last = float(data[:, 0].max())
        new, out = polar(xy, Re, mach, max(a0, a_last - 6.0), a1, 0.2,
                         iters=300, npanel=240,
                         workdir=os.path.join(base, 'fallback'))
        if len(new) and resumo(new)['clmax'] > s['clmax']:
            data = _junta(new, data)
    if own:
        shutil.rmtree(base, ignore_errors=True)
    s = resumo(data)
    s['Re'] = float(Re)
    s['mach'] = float(mach)
    return s, data


def naca_xy(codigo, npanel=160):
    '''Coordenadas de um NACA 4/5 digitos gerado pelo proprio XFOIL.'''
    wd = tempfile.mkdtemp(prefix='xfn_')
    cmds = ['PLOP', 'G', '', 'NACA %s' % codigo, 'PPAR', 'N', '%d' % npanel,
            '', '', 'SAVE af.dat', 'QUIT', '']
    subprocess.run([XFOIL_EXE], input='\n'.join(cmds), text=True, cwd=wd,
                   capture_output=True, timeout=60)
    xy = np.loadtxt(os.path.join(wd, 'af.dat'), skiprows=1)
    shutil.rmtree(wd, ignore_errors=True)
    return xy


def clmax_rapido(xy, Re, mach, workdir=None, timeout=40, iters=80):
    '''cl_max em uma sessao so, para a otimizacao: alpha de 0 a 8 em passos
    de 1 (aquece a camada limite e da o cm0) e de 9 a 24 em passos de 0,5.
    O valor final de cada perfil e sempre refeito com clmax() completo.'''
    own = workdir is None
    wd = workdir or tempfile.mkdtemp(prefix='xfr_')
    os.makedirs(wd, exist_ok=True)
    escreve_dat(xy, os.path.join(wd, 'af.dat'))
    pol = os.path.join(wd, 'polar.txt')
    if os.path.exists(pol):
        os.remove(pol)
    cmds = ['PLOP', 'G', '', 'LOAD af.dat',
            'PPAR', 'T', '0.45', 'N', '200', '', '',
            'OPER', 'ITER', '%d' % iters, 'VISC', '%g' % Re,
            'MACH', '%g' % mach, 'PACC', 'polar.txt', '',
            'ASEQ', '0', '8', '1', 'ASEQ', '9', '24', '0.5',
            'PACC', '', 'QUIT', '']
    try:
        subprocess.run([XFOIL_EXE], input='\n'.join(cmds), text=True, cwd=wd,
                       capture_output=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        pass
    data = le_polar(pol) if os.path.exists(pol) else np.zeros((0, 7))
    if own:
        shutil.rmtree(wd, ignore_errors=True)
    s = resumo(data, fit_range=(0.0, 4.0))
    s['Re'] = float(Re)
    return s


def cp_sonico(mach, g=1.4):
    '''Cp critico (escoamento local sonico), isentropico.'''
    return 2/(g*mach**2)*(((2 + (g - 1)*mach**2)/(g + 1))**(g/(g - 1)) - 1)


def cpmin_alphas(xy, Re, mach, alphas, timeout=300):
    '''[(alpha, cl, Cp_min)] com o Cp do comando CPWR (com a correcao de
    compressibilidade de Karman-Tsien do proprio XFOIL).'''
    wd = tempfile.mkdtemp(prefix='cp_')
    escreve_dat(xy, os.path.join(wd, 'af.dat'))
    c = ['PLOP', 'G', '', 'LOAD af.dat', 'PPAR', 'T', '0.45', 'N', '200', '',
         '', 'OPER', 'ITER', '200', 'VISC %g' % Re, 'MACH %g' % mach,
         'PACC', 'pol.txt', '']
    for k, a in enumerate(alphas):
        c += ['ALFA %g' % a, 'CPWR cp%03d.txt' % k]
    c += ['PACC', '', 'QUIT', '']
    subprocess.run([XFOIL_EXE], input='\n'.join(c), text=True, cwd=wd,
                   capture_output=True, timeout=timeout)
    pol = le_polar(os.path.join(wd, 'pol.txt')) \
        if os.path.exists(os.path.join(wd, 'pol.txt')) else np.zeros((0, 7))
    out = []
    for k, a in enumerate(alphas):
        f = os.path.join(wd, 'cp%03d.txt' % k)
        m = np.where(np.isclose(pol[:, 0], a, atol=1e-3))[0] if len(pol) else []
        if os.path.exists(f) and len(m):
            cp = np.genfromtxt(f, skip_header=3)[:, -1]
            out.append((float(a), float(pol[m[0], 1]), float(np.nanmin(cp))))
    shutil.rmtree(wd, ignore_errors=True)
    return out


def cl_sonico(xy, Re, mach, data):
    '''cl em que o pico de succao fica sonico (Cp_min = Cp*), ate o cl_max
    da polar `data`. nan se nao chega a sonico antes do cl_max.'''
    al, cl = data[:, 0], data[:, 1]
    a_max = float(al[int(np.argmax(cl))])
    sel = sorted(set([float(a) for a in al[(al >= 0) & (al <= a_max)][::2]]
                     + [a_max]))
    pts = cpmin_alphas(xy, Re, mach, sel)
    cps = cp_sonico(mach)
    for (a0, c0, p0), (a1, c1, p1) in zip(pts[:-1], pts[1:]):
        if p0 >= cps > p1:
            return float(c0 + (cps - p0)*(c1 - c0)/(p1 - p0))
    if pts and pts[0][2] < cps:
        return float(pts[0][1])
    return float('nan')
