'''
PRJ-23 Atividade 06 - Item 3: diagramas de esforcos da asa em V_A e n_max.

Parte do item 2: mesmo caso AVL (fwd.avl, trimado, q prescrito, C_L = C_Lmax
do designTool) e mesmos pesos. Por semi-asa:

  - sustentacao L'(y) = q c cl das faixas do AVL                [N/m]
  - inercia da asa e do combustivel, proporcionais a corda, x n_z  [N/m]
  - inercia do motor e de um MLG, concentradas, x n_z           [N]
    (MLG recolhido: carga no munhao, a XMLG_C da corda)
  - momento torcor em torno do eixo a EIXO_C da corda local     [N m/m]

e integra da ponta para a raiz ao longo de y: cortante, fletor e torcor.

Convencao: z para cima; cortante = forca da parte externa sobre a secao;
fletor positivo levanta a ponta; torcor positivo cabra (eixo +y do AVL).

Uso (em designTool/lab06_cargas):
    python q3_esforcos_asa.py         # AVL + figuras + CSV + JSON + arquivo do relatorio
    python q3_esforcos_asa.py --tex   # so refaz tex_q3/item3_resultados.tex

As 14 figuras do relatorio (uma por grandeza e condicao) vao para
tex_q3/resultados_esforcos/, com os nomes que o main.tex do Overleaf usa.
'''

import csv
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                            # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DESIGNTOOL_DIR = os.path.abspath(os.path.join(HERE, '..'))
LAB04 = os.path.join(DESIGNTOOL_DIR, 'lab04_aero')
RESDIR = os.path.join(HERE, 'resultados_q3')
TEXDIR = os.path.join(HERE, 'tex_q3')
JSON_Q2 = os.path.join(HERE, 'resultados_q2', 'q2_va_manobra.json')
JSON_Q3 = os.path.join(RESDIR, 'q3_esforcos_asa.json')
TEX_Q3 = os.path.join(TEXDIR, 'item3_resultados.tex')
FIG_DIST = os.path.join(RESDIR, 'cargas_%s.png')
FIG_ESF = os.path.join(RESDIR, 'esforcos_asa.png')
FIGDIR_REL = os.path.join(TEXDIR, 'resultados_esforcos')
for p in (HERE, DESIGNTOOL_DIR, LAB04,
          os.path.join(DESIGNTOOL_DIR, 'lab02_opt', 'otimizacao_NJ0502')):
    if p not in sys.path:
        sys.path.insert(0, p)

import avl_tools as at                                     # noqa: E402
import opt_common as oc                                    # noqa: E402
from q2_va_manobra import _milhar                          # noqa: E402

EIXO_C = 0.40       # eixo do torcor: meio da caixa do tanque (20-60% da corda)
XCG_ASA_C = 0.40    # CG da asa estrutural, como no weight.py do DT
XMLG_C = 0.60       # trem recolhido em cruzeiro: carga no munhao (longarina traseira)
N_CELULAS = 6400    # malha de integracao na semi-asa (~5 mm)
PASSO_CSV = 10      # grava 1 a cada PASSO_CSV nos dos esforcos (~5 cm)
ROTULO = {'inicio': 'início do cruzeiro', 'fim': 'fim do cruzeiro'}
ESTILO = {'inicio': ('#1f4e79', '-'), 'fim': ('#c53030', '--')}


# ---------------------------------------------------------------- geometria

def _secoes(avl_path, nome='Wing'):
    '''Xle, Yle, Zle e corda das SECTION da superficie nome, ordenadas em y.'''
    linhas = []
    for l in open(avl_path, encoding='utf-8', errors='replace'):
        l = l.strip()
        if l and l[0] not in '#!%':
            linhas.append(l)
    sec, atual = [], None
    for i, l in enumerate(linhas):
        chave = l.split()[0].upper()
        if chave.startswith('SURF'):
            atual = linhas[i + 1].strip()
        elif chave.startswith('BODY'):
            atual = None
        elif chave.startswith('SECT') and atual == nome:
            v = [float(x) for x in linhas[i + 1].split()[:4]]
            sec.append(v)
    sec = np.array(sorted(sec, key=lambda s: s[1]))
    return {'Xle': sec[:, 0], 'Yle': sec[:, 1], 'Zle': sec[:, 2],
            'Chord': sec[:, 3]}


def _geometria(ap_in, base_q2):
    sec = _secoes(os.path.join(at.AVLDIR, base_q2['avl']))
    semi = float(sec['Yle'][-1])

    def corda(y):
        return np.interp(y, sec['Yle'], sec['Chord'])

    def x_le(y):
        return np.interp(y, sec['Yle'], sec['Xle'])

    def x_eixo(y):
        return x_le(y) + EIXO_C*corda(y)

    # a Area das faixas do AVL e medida no painel (com diedro); em y a largura
    # projetada e Area/Chord*cos(diedro)
    dzdy = np.diff(sec['Zle'])/np.diff(sec['Yle'])

    def cos_diedro(y):
        i = np.clip(np.searchsorted(sec['Yle'], y) - 1, 0, len(dzdy) - 1)
        return 1.0/np.sqrt(1.0 + dzdy[i]**2)

    return {
        'sec': sec, 'semi': semi, 'corda': corda, 'x_eixo': x_eixo,
        'cos_diedro': cos_diedro,
        'diedro_deg': np.degrees(np.arctan(dzdy)).tolist(),
        'y_juncao': 0.5*float(ap_in['D_f']),
        'y_motor': float(ap_in['y_n']),
        'x_cg_motor': float(ap_in['x_n'] + 0.5*ap_in['L_n']),
        'y_mlg': float(ap_in['y_mlg']),
        # o x_mlg do DT e o da roda baixada (cai no bordo de fuga); em
        # cruzeiro o trem esta recolhido e a carga entra pelo munhao
        'x_cg_mlg': float(x_le(ap_in['y_mlg'])
                          + XMLG_C*corda(ap_in['y_mlg'])),
        'x_mlg_dt': float(ap_in['x_mlg']),
        'tanque_y': (float(ap_in['b_tank_b_w_start'])*semi,
                     float(ap_in['b_tank_b_w_end'])*semi),
        'xcg_comb_c': float(ap_in['x_tank_c_w'] + 0.5*ap_in['c_tank_c_w']),
    }


# ---------------------------------------------------------------- integracao

def _integra(y_nos, yc, dy, f_cel, pontuais=()):
    '''Soma da ponta ate cada no: S(y) = int_y f, e int_y (eta - y) f.

    f_cel e constante por celula; pontuais = [(y_p, P)].
    '''
    F = f_cel*dy
    S0 = np.append(np.cumsum(F[::-1])[::-1], 0.0)
    S1 = np.append(np.cumsum((F*yc)[::-1])[::-1], 0.0)
    V = S0.copy()
    M = S1 - y_nos*S0
    for yp, P in pontuais:
        fora = y_nos < yp
        V[fora] += P
        M[fora] += P*(yp - y_nos[fora])
    return V, M


def _torque_peso(f, frac_cg, c):
    '''Torcor por metro de uma forca vertical f aplicada em frac_cg da corda.'''
    return -(frac_cg - EIXO_C)*c*f


def _caso(nome, c2, geo, n_z):
    p, a = c2['pesos'], c2['avl']
    qdyn = float(a['qdyn_Pa'])
    r = at.run_cases(a['avl'], a['Mach'], [{
        'CL': a['CL_alvo'], 'trim': True, 'qc2V': a['qc2V'],
    }], it=a['it_deg'], tag='q3_%s' % nome)[0]
    w = at.wing_strips(r['fs'], 'Wing')
    ys, cs = w['Yle'], w['Chord']
    dys = w['Area']/w['Chord']*geo['cos_diedro'](ys)
    lo, hi = ys - 0.5*dys, ys + 0.5*dys

    semi = geo['semi']
    y_nos = np.linspace(0.0, semi, N_CELULAS + 1)
    dy = semi/N_CELULAS
    yc = 0.5*(y_nos[1:] + y_nos[:-1])
    k = np.clip(np.searchsorted(hi, yc), 0, len(ys) - 1)
    c_cel = geo['corda'](yc)

    # sustentacao e torcor aerodinamico por faixa do AVL, por metro de y
    L_faixa = qdyn*w['cl']*w['Area']/dys
    t_aero_faixa = (qdyn*cs*(w['cm_c4'] + (EIXO_C - 0.25)*w['cl'])
                    *w['Area']/dys)
    L_cel = L_faixa[k]
    t_aero_cel = t_aero_faixa[k]

    # pesos distribuidos proporcionalmente a corda (por semi-asa)
    w_asa = 0.5*p['W_asa_N']*c_cel/np.sum(c_cel*dy)
    y0, y1 = geo['tanque_y']
    c_tq = np.where((yc >= y0) & (yc <= y1), c_cel, 0.0)
    w_comb = 0.5*p['W_fuel_N']*c_tq/np.sum(c_tq*dy)
    f_asa = -n_z*w_asa
    f_comb = -n_z*w_comb
    t_asa = _torque_peso(f_asa, XCG_ASA_C, c_cel)
    t_comb = _torque_peso(f_comb, geo['xcg_comb_c'], c_cel)

    # cargas concentradas: forca e torque em torno do eixo
    P_mot = -n_z*p['W_motor_cada_N']
    P_mlg = -n_z*p['W_mlg_cada_N']
    braco_mot = geo['x_cg_motor'] - float(geo['x_eixo'](geo['y_motor']))
    braco_mlg = geo['x_cg_mlg'] - float(geo['x_eixo'](geo['y_mlg']))
    T_mot = -braco_mot*P_mot
    T_mlg = -braco_mlg*P_mlg

    comp = {}
    for chave, f, t, pont in (
            ('aero', L_cel, t_aero_cel, None),
            ('asa', f_asa, t_asa, None),
            ('comb', f_comb, t_comb, None),
            ('motor', 0*yc, 0*yc, (geo['y_motor'], P_mot, T_mot)),
            ('mlg', 0*yc, 0*yc, (geo['y_mlg'], P_mlg, T_mlg))):
        pf = [(pont[0], pont[1])] if pont else []
        pt = [(pont[0], pont[2])] if pont else []
        V, M = _integra(y_nos, yc, dy, f, pf)
        T, _ = _integra(y_nos, yc, dy, t, pt)
        comp[chave] = {'V': V, 'M': M, 'T': T}
    V = sum(c['V'] for c in comp.values())
    M = sum(c['M'] for c in comp.values())
    T = sum(c['T'] for c in comp.values())

    # verificacoes
    q2_csv = os.path.join(HERE, 'resultados_q2', 'strips_%s.csv' % nome)
    ref = np.genfromtxt(q2_csv, delimiter=',', names=True)
    L_semi = float(np.sum(L_cel*dy))
    V_balanco = (L_semi - n_z*(0.5*p['W_asa_N'] + 0.5*p['W_fuel_N']
                               + p['W_motor_cada_N'] + p['W_mlg_cada_N']))
    verif = {
        'dCL_vs_q2': abs(r['CLtot'] - a['CLtot']),
        'dalpha_vs_q2_deg': abs(r['Alpha'] - a['Alpha_deg']),
        'dcl_max_vs_q2': float(np.max(np.abs(w['cl'] - ref['cl']))),
        'dcm_max_vs_q2': float(np.max(np.abs(w['cm_c4'] - ref['cm_c4']))),
        'faixas_folga_max_m': float(max(abs(lo[0]), abs(hi[-1] - semi),
                                        np.max(np.abs(lo[1:] - hi[:-1])))),
        'L_semi_N': L_semi,
        'L_semi_q2_N': 0.5*a['L_asa_N'],
        'erro_L_rel': L_semi/(0.5*a['L_asa_N']) - 1.0,
        'W_asa_semi_int_N': float(np.sum(w_asa*dy)),
        'W_comb_semi_int_N': float(np.sum(w_comb*dy)),
        'V_raiz_balanco_N': float(V_balanco),
        'V_raiz_N': float(V[0]),
        'ponta_VMT': [float(V[-1]), float(M[-1]), float(T[-1])],
    }

    def em(y, arr):
        return float(np.interp(y, y_nos, arr))

    estacoes = {}
    for est, y in (('raiz', 0.0), ('juncao', geo['y_juncao'])):
        estacoes[est] = {
            'y_m': y,
            'V_N': em(y, V), 'M_Nm': em(y, M), 'T_Nm': em(y, T),
            'por_componente': {
                ch: {'V_N': em(y, c['V']), 'M_Nm': em(y, c['M']),
                     'T_Nm': em(y, c['T'])} for ch, c in comp.items()},
        }

    return {
        'nome': nome, 'n_z': n_z, 'qdyn_Pa': qdyn,
        'Alpha_deg': r['Alpha'], 'CLtot': r['CLtot'],
        'P_motor_N': P_mot, 'T_motor_Nm': T_mot, 'braco_motor_m': braco_mot,
        'P_mlg_N': P_mlg, 'T_mlg_Nm': T_mlg, 'braco_mlg_m': braco_mlg,
        'estacoes': estacoes, 'verificacoes': verif,
        'extremos': {
            'V_max_N': float(V[np.argmax(np.abs(V))]),
            'M_max_Nm': float(M[np.argmax(np.abs(M))]),
            'T_min_Nm': float(np.min(T)), 'y_T_min_m': float(y_nos[np.argmin(T)]),
            'T_max_Nm': float(np.max(T)), 'y_T_max_m': float(y_nos[np.argmax(T)]),
        },
        # arrays (nao vao para o JSON)
        '_faixas': {'y': ys, 'c': cs, 'dy': dys, 'L': L_faixa,
                    't_aero': t_aero_faixa},
        '_malha': {'yc': yc, 'f_asa': f_asa, 'f_comb': f_comb,
                   't_dist': t_aero_cel + t_asa + t_comb},
        '_nos': {'y': y_nos, 'V': V, 'M': M, 'T': T},
    }


# ---------------------------------------------------------------- saidas

def _csv(caso, geo):
    fx, ml, nos = caso['_faixas'], caso['_malha'], caso['_nos']
    path = os.path.join(RESDIR, 'cargas_%s.csv' % caso['nome'])
    with open(path, 'w', newline='', encoding='utf-8') as f:
        wr = csv.writer(f)
        wr.writerow(['y_m', 'eta', 'c_m', 'dy_m', 'L_N_m',
                     'inercia_asa_N_m', 'inercia_comb_N_m', 't_aero_Nm_m'])
        for y, c, d, L, t in zip(fx['y'], fx['c'], fx['dy'], fx['L'],
                                 fx['t_aero']):
            fa = float(np.interp(y, ml['yc'], ml['f_asa']))
            fc = float(np.interp(y, ml['yc'], ml['f_comb']))
            wr.writerow(['%.6f' % v for v in
                         (y, y/geo['semi'], c, d, L, fa, fc, t)])
    path = os.path.join(RESDIR, 'esforcos_%s.csv' % caso['nome'])
    with open(path, 'w', newline='', encoding='utf-8') as f:
        wr = csv.writer(f)
        wr.writerow(['y_m', 'eta', 'V_N', 'M_Nm', 'T_Nm'])
        idx = list(range(0, len(nos['y']), PASSO_CSV))
        if idx[-1] != len(nos['y']) - 1:
            idx.append(len(nos['y']) - 1)
        for i in idx:
            wr.writerow(['%.4f' % (nos['y'][i]), '%.6f' % (nos['y'][i]/geo['semi']),
                         '%.2f' % nos['V'][i], '%.2f' % nos['M'][i],
                         '%.2f' % nos['T'][i]])


def _seta(ax, y, valor_txt, comprimento, cor, acima, esquerda=False,
          altura=0.92):
    '''Carga concentrada desenhada como seta a partir do eixo zero.'''
    y_ini, y_fim = (0.0, comprimento) if acima else (0.0, -comprimento)
    ax.annotate('', xy=(y, y_fim), xytext=(y, y_ini),
                arrowprops=dict(arrowstyle='-|>', color=cor, lw=1.8))
    ax.text(y - 0.4 if esquerda else y + 0.4, altura*y_fim, valor_txt,
            color=cor, fontsize=8.5, va='center',
            ha='right' if esquerda else 'left')


def _linha_juncao(ax, geo, rotulo=False):
    ax.axvline(geo['y_juncao'], color='0.55', ls=':', lw=1.0)
    if rotulo:
        ax.text(geo['y_juncao'] + 0.25, 0.03, 'junção', fontsize=8,
                color='0.4', transform=ax.get_xaxis_transform(), va='bottom')


def _marca_estacoes(ax, geo, rotulos=False):
    '''Linhas verticais na junção asa-fuselagem, no MLG e no motor.'''
    for y, txt in ((geo['y_juncao'], 'junção'), (geo['y_mlg'], 'MLG'),
                   (geo['y_motor'], 'motor')):
        ax.axvline(y, color='0.55', ls=':', lw=1.0)
        if rotulos:
            ax.text(y + 0.25, 0.97, txt, fontsize=8, color='0.4',
                    transform=ax.get_xaxis_transform(), va='top')


def _acabamento(ax, geo, xlabel=True):
    ax.axhline(0.0, color='k', lw=0.6)
    ax.grid(True, alpha=0.3)
    ax.ticklabel_format(axis='y', style='sci', scilimits=(-3, 4),
                        useMathText=True)
    ax.set_xlim(0.0, geo['semi'])
    if xlabel:
        ax.set_xlabel('$y$ [m]')


def _ax_sustentacao(ax, caso, geo):
    fx = caso['_faixas']
    ax.plot(fx['y'], fx['L'], color=ESTILO[caso['nome']][0], lw=1.8)
    ax.set_ylabel("Sustentação $L'$ [N/m]")


def _ax_inercia_massas(ax, caso, geo):
    ml = caso['_malha']
    ax.plot(ml['yc'], ml['f_asa'], color='#4a5568', lw=1.8,
            label='peso estrutural da asa (distribuído)')
    escala = 1.6*abs(np.min(ml['f_asa']))
    _seta(ax, geo['y_mlg'], 'MLG\n%s N' % _num(caso['P_mlg_N']),
          0.75*escala, '#2f855a', acima=False, esquerda=True)
    _seta(ax, geo['y_motor'], 'motor\n%s N' % _num(caso['P_motor_N']),
          escala, '#b7791f', acima=False)
    ax.set_ylim(-1.25*escala, 0.25*escala)
    ax.set_ylabel('Inércia: asa, motor\ne MLG [N/m]')
    ax.legend(loc='lower right', fontsize=8.5, framealpha=0.92)


def _ax_combustivel(ax, caso, geo):
    ml = caso['_malha']
    ax.plot(ml['yc'], ml['f_comb'], color='#805ad5', lw=1.8)
    ax.set_ylabel('Inércia do\ncombustível [N/m]')
    lim = np.min(ml['f_comb'])
    ax.set_ylim(1.15*lim if lim < 0 else -1, 0.15*abs(lim) + 1)


def _ax_torcor_dist(ax, caso, geo):
    fx = caso['_faixas']
    ax.plot(fx['y'], fx['t_aero'], color=ESTILO[caso['nome']][0], lw=1.8,
            label='aerodinâmico (distribuído)')
    escala = 1.4*np.max(np.abs(fx['t_aero']))
    _seta(ax, geo['y_mlg'], 'MLG\n%s N·m' % _num(caso['T_mlg_Nm']),
          0.7*escala, '#2f855a', acima=caso['T_mlg_Nm'] > 0,
          esquerda=True, altura=0.45)
    _seta(ax, geo['y_motor'], 'motor\n%s N·m' % _num(caso['T_motor_Nm']),
          0.7*escala, '#b7791f', acima=caso['T_motor_Nm'] > 0)
    ax.set_ylim(-1.05*escala, 1.05*escala)
    ax.set_ylabel('Momento torçor\n[N·m/m]')
    ax.legend(loc='lower right', fontsize=8.5, framealpha=0.92)


def _ax_esforco(ax, casos, chave, rotulo):
    for c in casos:
        cor, ls = ESTILO[c['nome']]
        ax.plot(c['_nos']['y'], c['_nos'][chave], ls, color=cor, lw=1.8,
                label=ROTULO[c['nome']])
    ax.set_ylabel(rotulo)


FIGS_DIST = (('sustentacao', _ax_sustentacao),
             ('inercia_massas', _ax_inercia_massas),
             ('inercia_combustivel', _ax_combustivel),
             ('momento_torcor_dist', _ax_torcor_dist))
FIGS_ESF = (('cortante', 'V', 'Força cortante [N]'),
            ('fletor', 'M', 'Momento fletor [N·m]'),
            ('torcor', 'T', 'Momento torçor [N·m]'))


def _plot_cargas(caso, geo, path):
    '''Figura de conferencia: as quatro distribuicoes de uma condicao.'''
    plt.rcParams['font.family'] = 'DejaVu Sans'
    fig, ax = plt.subplots(4, 1, figsize=(7.4, 10.0), sharex=True)
    for a, (_, desenha) in zip(ax, FIGS_DIST):
        desenha(a, caso, geo)
        _linha_juncao(a, geo, rotulo=a is ax[0])
        _acabamento(a, geo, xlabel=a is ax[-1])
    ax[0].set_title('Cargas na semi-asa em $V_A$, $n_z = 2{,}5$ (%s)'
                    % ROTULO[caso['nome']])
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _plot_esforcos(casos, geo, path):
    '''Figura de conferencia: V, M e T das duas condicoes sobrepostas.'''
    plt.rcParams['font.family'] = 'DejaVu Sans'
    fig, ax = plt.subplots(3, 1, figsize=(7.4, 8.4), sharex=True)
    for a, (_, chave, rot) in zip(ax, FIGS_ESF):
        _ax_esforco(a, casos, chave, rot)
        _marca_estacoes(a, geo, rotulos=a is ax[0])
        _acabamento(a, geo, xlabel=a is ax[-1])
    ax[0].set_title('Esforços na semi-asa em $V_A$, $n_z = 2{,}5$')
    ax[0].legend(loc='center right', framealpha=0.92)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _plots_relatorio(casos, geo, pasta=FIGDIR_REL):
    '''Uma figura por grandeza e condicao, com os nomes usados no Overleaf.'''
    os.makedirs(pasta, exist_ok=True)
    plt.rcParams['font.family'] = 'DejaVu Sans'

    def salva(fig, nome):
        fig.tight_layout()
        fig.savefig(os.path.join(pasta, nome), dpi=170)
        plt.close(fig)

    for c in casos:
        for nome, desenha in FIGS_DIST:
            fig, ax = plt.subplots(figsize=(7.0, 3.4))
            desenha(ax, c, geo)
            _linha_juncao(ax, geo, rotulo=True)
            _acabamento(ax, geo)
            salva(fig, '%s_%s.png' % (nome, c['nome']))
        for nome, chave, rot in FIGS_ESF:
            fig, ax = plt.subplots(figsize=(7.0, 3.4))
            _ax_esforco(ax, [c], chave, rot)
            _marca_estacoes(ax, geo, rotulos=True)
            _acabamento(ax, geo)
            salva(fig, '%s_%s.png' % (nome, c['nome']))


def _num(x, nd=0):
    '''Numero com espaco de milhar para figura (sinal de menos tipografico).'''
    s = '{:,.{}f}'.format(abs(x), nd).replace(',', ' ').replace('.', ',')
    return ('−' if x < 0 else '') + s


def _sem_arrays(caso):
    return {k: v for k, v in caso.items() if not k.startswith('_')}


# ---------------------------------------------------------------- relatorio

def _tex_num(x, nd=0, un=''):
    s = ('$-$' if x < 0 else '') + _milhar(abs(x), nd)
    return s + ('~' + un if un else '')


def _escreve_relatorio(saida, path=TEX_Q3):
    '''Secao 3 no formato do main.tex da equipe no Overleaf.

    So condicoes de voo, valores de referencia e figuras (as figuras ficam em
    resultados_esforcos/ ao lado do .tex, com os nomes e labels do esqueleto).
    '''
    b = saida['base']
    q2 = json.load(open(JSON_Q2, encoding='utf-8'))['condicoes']
    ci, cf = saida['condicoes']['inicio'], saida['condicoes']['fim']
    os.makedirs(os.path.dirname(path), exist_ok=True)

    def par(rot, vi, vf):
        return '%s & %s & %s \\\\' % (rot, vi, vf)

    def ref(simb, valor, desc):
        return '%s & %s & %s \\\\' % (simb, valor, desc)

    a = {k: q2[k]['avl'] for k in ('inicio', 'fim')}
    p = {k: q2[k]['pesos'] for k in ('inicio', 'fim')}
    pct = r'\,\%'
    eixo = r'%s%s' % (_milhar(100*b['eixo_c']), pct)
    mlg = r'%s%s' % (_milhar(100*b['xmlg_c']), pct)
    br_mot = _milhar(-ci['braco_motor_m'], 2)
    br_mlg = _milhar(ci['braco_mlg_m'], 2)
    y_jun = _milhar(b['y_juncao_m'], 2)
    linhas = [
        r'% NJ-0502 --- Atividade 06, secao 3 do relatorio (gerado por',
        r'% q3_esforcos_asa.py). Figuras em resultados_esforcos/.',
        r'',
        r'\section{Diagramas de Esforços da Asa}',
        r'\label{sec:esforcos}',
        r'',
        r'Assume-se que o peso estrutural da asa e o peso de combustível são',
        r'distribuídos ao longo da envergadura de forma proporcional à corda',
        r'local.',
        r'',
        r'\subsection{Condições de voo e valores de referência}',
        r'\label{sec:esforcos-dados}',
        r'',
        r'\begin{table}[H]',
        r'\centering',
        r'\caption{Condições de voo dos diagramas de esforços ($V_A$, '
        r'$n_z = 2{,}5$, aeronave trimada). Pesos dos componentes na '
        r'Tabela~\ref{tab:avl-pesos}.}',
        r'\label{tab:esforcos-condicoes}',
        r'\begin{tabular}{lrr}',
        r'\toprule',
        r'& Início do cruzeiro & Fim do cruzeiro \\',
        r'\midrule',
        par('Peso da aeronave', _tex_num(p['inicio']['W_N'], un='N'),
            _tex_num(p['fim']['W_N'], un='N')),
        par('Peso de combustível', _tex_num(p['inicio']['W_fuel_N'], un='N'),
            _tex_num(p['fim']['W_fuel_N'], un='N')),
        par('Altitude', _tex_num(b['h_ft'], un='ft'), _tex_num(b['h_ft'], un='ft')),
        par('Número de Mach', _tex_num(a['inicio']['Mach'], 3),
            _tex_num(a['fim']['Mach'], 3)),
        par(r'Velocidade equivalente ($V_{EAS}$)',
            _tex_num(a['inicio']['V_EAS'], 1, 'm/s'),
            _tex_num(a['fim']['V_EAS'], 1, 'm/s')),
        par(r'Velocidade verdadeira ($V_{TAS}$)',
            _tex_num(a['inicio']['V_TAS'], 1, 'm/s'),
            _tex_num(a['fim']['V_TAS'], 1, 'm/s')),
        par(r'Pressão dinâmica ($q_\infty$)', _tex_num(ci['qdyn_Pa'], un='Pa'),
            _tex_num(cf['qdyn_Pa'], un='Pa')),
        par(r'Fator de carga ($n_z$)', _tex_num(ci['n_z'], 1),
            _tex_num(cf['n_z'], 1)),
        par(r'$C_L$ total da aeronave', _tex_num(ci['CLtot'], 3),
            _tex_num(cf['CLtot'], 3)),
        par(r'Ângulo de ataque ($\alpha$)',
            _tex_num(ci['Alpha_deg'], 2) + r'$^\circ$',
            _tex_num(cf['Alpha_deg'], 2) + r'$^\circ$'),
        r'\bottomrule',
        r'\end{tabular}',
        r'\end{table}',
        r'',
        r'\begin{table}[H]',
        r'\centering',
        r'\caption{Valores de referência da semi-asa usados nos diagramas.}',
        r'\label{tab:esforcos-referencias}',
        r'\begin{tabular}{llp{0.52\textwidth}}',
        r'\toprule',
        r'Parâmetro & Valor & Descrição \\',
        r'\midrule',
        ref(r'$b/2$', _tex_num(b['semi_envergadura_m'], 2, 'm'),
            r'Semi-envergadura ($y = 0$ no plano de simetria)'),
        ref(r'$c_{\mathrm{raiz}}$', _tex_num(b['c_raiz_m'], 3, 'm'),
            r'Corda em $y = 0$'),
        ref(r'$c_{\mathrm{ponta}}$', _tex_num(b['c_ponta_m'], 3, 'm'),
            r'Corda na ponta'),
        ref(r'$c_{\mathrm{ref}}$', _tex_num(b['cref_m'], 3, 'm'),
            r'Corda de referência (corda média aerodinâmica)'),
        ref(r'$S_{\mathrm{ref}}$', _tex_num(b['Sref_m2'], 2, r'm$^2$'),
            r'Área de referência'),
        ref(r'$\Gamma$', _tex_num(b['diedro_deg'], 1) + r'$^\circ$',
            r'Diedro da asa'),
        ref(r'$y_{\mathrm{jun}}$', _tex_num(b['y_juncao_m'], 2, 'm'),
            r'Junção asa-fuselagem'),
        ref(r'$x_e/c$', _tex_num(b['eixo_c'], 2),
            r'Eixo de referência do momento torçor: meio da caixa '
            r'estrutural (20--60%s da corda)' % pct),
        ref(r'$x_{CG}/c$', _tex_num(b['xcg_asa_c'], 2),
            r'CG do peso estrutural da asa e do combustível (sobre o eixo)'),
        ref(r'Tanque', r'$0 \le y \le %s$~m' % _milhar(b['tanque_y_m'][1], 2),
            r'Extensão do combustível ($%s\,b/2$)' % _milhar(b['tanque_fim_b2'], 2)),
        ref(r'$y_{\mathrm{motor}}$', _tex_num(b['y_motor_m'], 2, 'm'),
            r'Motor; CG a $%s$~m à frente do eixo' % br_mot),
        ref(r'$y_{\mathrm{MLG}}$', _tex_num(b['y_mlg_m'], 2, 'm'),
            r'Trem principal recolhido: carga aplicada no munhão, na '
            r'longarina traseira (%s da corda), $%s$~m atrás do eixo'
            % (mlg, br_mlg)),
        r'\bottomrule',
        r'\end{tabular}',
        r'\end{table}',
        r'',
    ]

    def figura(arq, legenda, label):
        return [
            r'\begin{figure}[H]',
            r'\centering',
            r'\includegraphics[width=0.8\textwidth]{resultados_esforcos/%s}' % arq,
            r'\caption{%s}' % legenda,
            r'\label{%s}' % label,
            r'\end{figure}',
            r'',
        ]

    juncao = (r'Linha pontilhada: junção asa-fuselagem ($y = %s$~m).' % y_jun)
    inercia = r'Inércia $= n_z \times$ peso, para baixo ($n_z = 2{,}5$).'
    for nome, cond in (('inicio', 'no início do cruzeiro'),
                       ('fim', 'no fim do cruzeiro')):
        c = saida['condicoes'][nome]
        sec = 'início' if nome == 'inicio' else 'fim'
        linhas += [
            r'\subsection{Distribuições de carga no %s do cruzeiro}' % sec,
            r'\label{sec:esforcos-dist-%s}' % nome,
            r'',
        ]
        linhas += figura(
            'sustentacao_%s.png' % nome,
            r'Distribuição de força de sustentação [N/m] ao longo da '
            r'envergadura %s. Semi-asa direita, $y = 0$ no plano de '
            r'simetria. %s' % (cond, juncao),
            'fig:susten-%s' % nome)
        linhas += figura(
            'inercia_massas_%s.png' % nome,
            r'Distribuição das forças de inércia [N/m] do motor, do trem de '
            r'pouso e do peso estrutural da asa %s. %s Peso da asa '
            r'proporcional à corda; motor ($y = %s$~m, $%s$~N) e trem '
            r'principal ($y = %s$~m, recolhido, carga no munhão, $%s$~N) '
            r'como cargas concentradas.'
            % (cond, inercia, _milhar(b['y_motor_m'], 2),
               _tex_num(c['P_motor_N']).replace('$', ''),
               _milhar(b['y_mlg_m'], 2),
               _tex_num(c['P_mlg_N']).replace('$', '')),
            'fig:inercia-massas-%s' % nome)
        linhas += figura(
            'inercia_combustivel_%s.png' % nome,
            r'Distribuição da força de inércia do combustível [N/m] ao longo '
            r'da envergadura %s. %s Combustível proporcional à corda no '
            r'tanque, $0 \le y \le %s\,b/2$.'
            % (cond, inercia, _milhar(b['tanque_fim_b2'], 2)),
            'fig:inercia-combustivel-%s' % nome)
        linhas += figura(
            'momento_torcor_dist_%s.png' % nome,
            r'Distribuição do momento torçor [N$\cdot$m/m] ao longo da '
            r'envergadura %s, em torno do eixo a %s da corda local, '
            r'positivo cabrando. Setas: torques concentrados do motor (CG '
            r'$%s$~m à frente do eixo) e do trem principal (munhão a %s da '
            r'corda, $%s$~m atrás do eixo), em N$\cdot$m. Asa e combustível '
            r'têm CG sobre o eixo e não geram torção.'
            % (cond, eixo, br_mot, mlg, br_mlg),
            'fig:torcor-dist-%s' % nome)

    estacoes = (r'Linhas pontilhadas: junção asa-fuselagem, trem principal e '
                r'motor.')
    for nome, cond in (('inicio', 'no início do cruzeiro'),
                       ('fim', 'no fim do cruzeiro')):
        sec = 'início' if nome == 'inicio' else 'fim'
        linhas += [
            r'\subsection{Diagramas integrados no %s do cruzeiro}' % sec,
            r'\label{sec:esforcos-integrados-%s}' % nome,
            r'',
        ]
        linhas += figura(
            'cortante_%s.png' % nome,
            r'Força cortante ao longo da envergadura %s, integrada da ponta '
            r'para a raiz; positiva para cima. %s' % (cond, estacoes),
            'fig:cortante-%s' % nome)
        linhas += figura(
            'fletor_%s.png' % nome,
            r'Momento fletor ao longo da envergadura %s; positivo levantando '
            r'a ponta. %s' % (cond, estacoes),
            'fig:fletor-%s' % nome)
        linhas += figura(
            'torcor_%s.png' % nome,
            r'Momento torçor ao longo da envergadura %s, em torno do eixo a '
            r'%s da corda local; positivo cabrando. %s'
            % (cond, eixo, estacoes),
            'fig:torcor-%s' % nome)

    with open(path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(linhas) + '\n')


def _imprime(caso):
    v, e = caso['verificacoes'], caso['estacoes']
    print('\n=== %s do cruzeiro ===' % caso['nome'])
    print('  AVL repete o item 2: dCL %.1e  dalpha %.1e deg  dcl %.1e  dcm %.1e'
          % (v['dCL_vs_q2'], v['dalpha_vs_q2_deg'], v['dcl_max_vs_q2'],
             v['dcm_max_vs_q2']))
    print('  faixas contiguas: folga max %.1e m' % v['faixas_folga_max_m'])
    print('  L semi-asa %.0f N  (item 2: %.0f N, erro %.1e)'
          % (v['L_semi_N'], v['L_semi_q2_N'], v['erro_L_rel']))
    print('  V raiz %.0f N  (balanco: %.0f N)' % (v['V_raiz_N'], v['V_raiz_balanco_N']))
    print('  ponta V/M/T  %.1e / %.1e / %.1e' % tuple(v['ponta_VMT']))
    print('  motor  P %.0f N  braco %+.3f m  T %+.0f N m'
          % (caso['P_motor_N'], caso['braco_motor_m'], caso['T_motor_Nm']))
    print('  MLG    P %.0f N  braco %+.3f m  T %+.0f N m'
          % (caso['P_mlg_N'], caso['braco_mlg_m'], caso['T_mlg_Nm']))
    for est in ('raiz', 'juncao'):
        d = e[est]
        print('  %-6s (y=%.2f m)  V %10.0f N   M %12.0f N m   T %+12.0f N m'
              % (est, d['y_m'], d['V_N'], d['M_Nm'], d['T_Nm']))


def main():
    if '--tex' in sys.argv:
        saida = json.load(open(JSON_Q3, encoding='utf-8'))
        _escreve_relatorio(saida)
        print('gravado', TEX_Q3)
        return 0

    q2j = json.load(open(JSON_Q2, encoding='utf-8'))
    ap_in = oc.get_baseline()
    geo = _geometria(ap_in, q2j['base'])
    n_z = float(q2j['base']['n_max'])
    os.makedirs(RESDIR, exist_ok=True)

    saida = {'base': {
        'CLmax': q2j['base']['CLmax'], 'CLmax_fonte': q2j['base']['CLmax_fonte'],
        'avl': q2j['base']['avl'], 'n_z': n_z,
        'h_ft': q2j['base']['h_ft'],
        'Sref_m2': q2j['base']['Sref'], 'cref_m': q2j['base']['cref'],
        'semi_envergadura_m': geo['semi'],
        'c_raiz_m': float(geo['corda'](0.0)),
        'c_ponta_m': float(geo['corda'](geo['semi'])),
        'diedro_deg': float(np.mean(geo['diedro_deg'])),
        'eixo_c': EIXO_C, 'xcg_asa_c': XCG_ASA_C,
        'xcg_comb_c': geo['xcg_comb_c'],
        'tanque_y_m': list(geo['tanque_y']),
        'tanque_fim_b2': geo['tanque_y'][1]/geo['semi'],
        'y_juncao_m': geo['y_juncao'],
        'y_motor_m': geo['y_motor'], 'x_cg_motor_m': geo['x_cg_motor'],
        'x_eixo_motor_m': float(geo['x_eixo'](geo['y_motor'])),
        'y_mlg_m': geo['y_mlg'], 'x_cg_mlg_m': geo['x_cg_mlg'],
        'xmlg_c': XMLG_C, 'x_mlg_dt_m': geo['x_mlg_dt'],
        'x_eixo_mlg_m': float(geo['x_eixo'](geo['y_mlg'])),
        'n_celulas': N_CELULAS,
    }, 'condicoes': {}}

    casos = []
    for nome in ('inicio', 'fim'):
        caso = _caso(nome, q2j['condicoes'][nome], geo, n_z)
        _imprime(caso)
        _csv(caso, geo)
        _plot_cargas(caso, geo, FIG_DIST % nome)
        casos.append(caso)
        saida['condicoes'][nome] = _sem_arrays(caso)

    _plot_esforcos(casos, geo, FIG_ESF)
    _plots_relatorio(casos, geo)
    with open(JSON_Q3, 'w', encoding='utf-8') as f:
        json.dump(saida, f, indent=2)
    _escreve_relatorio(saida)
    print('\ngravado em', RESDIR)
    print('relatorio em', TEX_Q3)
    return 0


if __name__ == '__main__':
    sys.exit(main())
