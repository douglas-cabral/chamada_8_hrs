'''Passa/falha dos requisitos acumulados (DT + perfil + AVL).'''

from pipeline import requisitos


def _item(nome, ok, valor, limiar, msg):
    return {'nome': nome, 'ok': bool(ok), 'valor': valor,
            'limiar': limiar, 'msg': msg}


def monta(st, planta_meta=None):
    itens = []
    if planta_meta:
        itens.append(_item(
            'restricoes_DT', planta_meta.get('restricoes_ok', False),
            planta_meta.get('min_g'), 'min g >= 0',
            'SLSQP / designTool (Lab 02 + extras)'))

    perfil = (st or {}).get('perfil') or {}
    xf = perfil.get('xfoil') or {}
    if 'clmax_w' in perfil:
        cl = perfil['clmax_w']
        itens.append(_item(
            'clmax_perfil', xf.get('ok', requisitos.CLMAX_MIN <= cl
                                   <= requisitos.CLMAX_MAX),
            cl, '[%.2f, %.2f]' % (requisitos.CLMAX_MIN, requisitos.CLMAX_MAX),
            'XFOIL decolagem (MAC)'))

    avl = (st or {}).get('avl') or {}
    if avl.get('alpha_deg') is not None:
        a = abs(avl['alpha_deg'])
        itens.append(_item(
            'alpha_fuselagem', a <= requisitos.ALPHA_FUSE_MAX_DEG,
            avl['alpha_deg'], '|alpha| <= %.1f deg' % requisitos.ALPHA_FUSE_MAX_DEG,
            'cruzeiro, asa vigente'))
    if avl.get('SM_aft') is not None:
        sm = avl['SM_aft']
        ok = (requisitos.SM_AVL_MIN < sm < requisitos.SM_AVL_MAX)
        itens.append(_item(
            'SM_aft_AVL', ok, sm,
            '0 < SM < 0.10',
            'CG traseiro, AVL (FBW; nao e a SM do DT)'))
    if avl.get('CLmax_crit') is not None and avl.get('CLmax_nec') is not None:
        itens.append(_item(
            'CLmax_asa_limpa', avl['CLmax_crit'] >= avl['CLmax_nec'],
            avl['CLmax_crit'], '>= %.3f' % avl['CLmax_nec'],
            'secao critica, washout vigente'))

    for fn in requisitos.CHECAGENS_EXTRA:
        itens.append(fn(st))

    todos = all(i['ok'] for i in itens) if itens else False
    return {'ok': todos, 'itens': itens}


def imprime(rel):
    print('\n======== CHECAGEM (requisitos ate o Lab 04) ========')
    for i in rel['itens']:
        marca = 'OK ' if i['ok'] else 'FALHOU'
        print('  [%s] %-18s  valor=%s  (%s)'
              % (marca, i['nome'], i['valor'], i['msg']))
    print('resultado: %s' % ('PASSOU' if rel['ok'] else 'FALHOU'))
    print('====================================================\n')
