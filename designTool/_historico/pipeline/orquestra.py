'''
Cadeia NJ-0502: planta (Lab 02) -> perfil (Lab 03) -> AVL (Lab 04).

Uso (cwd = pasta designTool/ que contem pipeline/):
    python -m pipeline.orquestra              # cadeia 2-3-4 completa
    python -m pipeline.orquestra --skip-euler # planta+AVL, perfil CST atual
    python -m pipeline.orquestra --passos avl --skip-washout
    python -m pipeline.orquestra --so-checar

Flags:
    --skip-planta   nao roda o SLSQP (usa inputs do estado)
    --skip-euler    nao reotimiza o CST (mantem airfoil_lab03.dat)
    --skip-xfoil    nao relê clmax (mantem clmax_w do estado/DT)
    --skip-avl      para depois do perfil
    --skip-washout  gera .avl e i_w/i_t, sem varredura de torcao
    --so-checar     so imprime a ultima checagem gravada

Cada save do estado ativo reescreve o bloco my_airplane em
designTool/standard_airplane.py (scripts dos labs leem daqui).
i_w / i_t / washout continuam so no estado.json.

Labs futuros: edite pipeline/requisitos.py (RESTRICOES_EXTRA, CHECAGENS_EXTRA)
e rode de novo. O Lab 1 (DOE) nao entra nesta cadeia.
'''

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
OPTDIR = os.path.join(ROOT, 'lab02_opt', 'otimizacao_NJ0502')
LAB04 = os.path.join(ROOT, 'lab04_aero')
for p in (ROOT, OPTDIR, LAB04):
    if p not in sys.path:
        sys.path.insert(0, p)

import opt_common as oc
from pipeline import avl, checagem, estado, perfil, planta


def _ap():
    return oc.run_designTool(oc.get_baseline())


def passo_planta(st):
    print('\n--- 1/4  PLANTA (SLSQP Lab 02) ---')
    base = st['inputs'] if st and st.get('inputs') else None
    ap, _, meta = planta.otimiza(baseline_inputs=base)
    st = planta.aplica_estado(ap, meta)
    return st, ap, meta


def passo_perfil(st, ap, skip_euler, skip_xfoil):
    print('\n--- 2/4  PERFIL (Lab 03) ---')
    ap, pp = perfil.ponto_projeto(ap)
    CLref = float(pp['clref'])
    print('ponto de projeto: CL=%.4f  M=%.2f  h=%.0f m'
          % (CLref, pp['M'], ap['inputs']['altitude_cruise']))
    euler = None
    if not skip_euler:
        euler = perfil.roda_euler(CLref)
    else:
        print('  Euler pulado (--skip-euler)')
    xf = None
    if not skip_xfoil:
        xf = perfil.clmax_decolagem(ap)
        ap['inputs']['clmax_w'] = xf['clmax_w']
        ap = oc.run_designTool(ap['inputs'])
    else:
        print('  XFOIL pulado (--skip-xfoil)')
    st = perfil.aplica_estado(st, euler=euler, xfoil=xf, CLref=CLref)
    return st, ap, pp


# Asa adotada (secao critica, CG dianteiro, trimado: CLmax = 1,3195).
# otim_au1_175 na raiz e otim_au1_225 por fora, washout -9. A varredura
# de washout do Lab 04 usa o perfil unico do Lab 03 e nao se aplica.
IW_VIGENTE = 6.67786
TWIST_VIGENTE = -9.0


def passo_avl(st, ap, pp, skip_washout, invalidar_clmax=False):
    print('\n--- 3/4  AVL (asa vigente) ---')
    mach = float(pp.get('M', ap['inputs']['Mach_cruise']))
    CL = float(pp.get('CL', pp.get('clref')))
    twist = TWIST_VIGENTE
    print('  otim_au1_175 + otim_au1_225, washout %+.1f deg, i_w de partida %.3f'
          % (twist, IW_VIGENTE))
    print('  a busca de washout do Lab 04 fica na geometria congelada '
          '(asa_lab04_*.avl)')

    print('i_w (asa vigente, fuselagem nivelada):')
    iw, it_aft, hist_iw2 = avl.ajusta_iw(
        ap, mach, CL, iw0=IW_VIGENTE, twist_deg=twist)
    it_fwd = avl.resolve_it('fwd.avl', mach, CL, 'it_fwd1')
    alpha = hist_iw2[-1]['alpha_deg']
    cref = float(ap['geometry']['cm_w'])
    xcg_aft = float(ap['balance']['xcg_aft'])
    xnp, sm = avl.sm_aft_avl(mach, CL, it_aft, xcg_aft, cref)
    print('  SM_aft AVL = %.2f %%  (Xnp=%.3f m, Xcg=%.3f m)'
          % (100 * sm, xnp, xcg_aft))

    info = {
        'iw_deg': iw,
        'it_fwd_deg': it_fwd,
        'it_aft_deg': it_aft,
        'twist_deg': twist,
        'alpha_deg': alpha,
        'Xnp_m': xnp,
        'SM_aft': sm,
        'CLmax_crit': 1.3195,
        'CLmax_nec': None,
        'perfis': ['otim_au1_175', 'otim_au1_225'],
        'hist_iw': hist_iw2,
    }
    st = avl.aplica_estado(st, info)
    return st


def main(argv=None):
    p = argparse.ArgumentParser(description='Cadeia Labs 2-4 da NJ-0502')
    p.add_argument('--skip-planta', action='store_true')
    p.add_argument('--skip-euler', action='store_true')
    p.add_argument('--skip-xfoil', action='store_true')
    p.add_argument('--skip-avl', action='store_true')
    p.add_argument('--skip-washout', action='store_true')
    p.add_argument('--so-checar', action='store_true')
    p.add_argument('--passos', default='planta,perfil,avl',
                   help='subconjunto: planta,perfil,avl')
    args = p.parse_args(argv)

    if args.so_checar:
        from pipeline.estado import CHECAGEM_PATH
        import json
        if not os.path.isfile(CHECAGEM_PATH):
            print('ainda nao ha checagem.json')
            return 1
        with open(CHECAGEM_PATH, encoding='utf-8') as f:
            checagem.imprime(json.load(f))
        return 0

    passos = [s.strip() for s in args.passos.split(',') if s.strip()]
    st = estado.load() or estado.default_from_dt()
    st['ativo'] = True
    estado.save(st)
    planta_meta = (st.get('planta') or {})
    ap = None
    pp = None

    if 'planta' in passos and not args.skip_planta:
        st, ap, planta_meta = passo_planta(st)
    else:
        print('\n--- planta pulada ---')
        ap = _ap()

    if 'perfil' in passos:
        st, ap, pp = passo_perfil(st, ap, args.skip_euler, args.skip_xfoil)
    else:
        print('\n--- perfil pulado ---')
        if pp is None:
            _, pp = perfil.ponto_projeto(ap)

    if 'avl' in passos and not args.skip_avl:
        st = passo_avl(st, ap, pp, args.skip_washout,
                       invalidar_clmax=not args.skip_euler)
    else:
        print('\n--- AVL pulado ---')

    rel = checagem.monta(st, planta_meta)
    checagem.imprime(rel)
    estado.save_checagem(rel)
    estado.save(st)
    print('estado:   %s' % estado.ESTADO_PATH)
    print('checagem: %s' % estado.CHECAGEM_PATH)
    return 0 if rel['ok'] else 1


if __name__ == '__main__':
    sys.exit(main())
