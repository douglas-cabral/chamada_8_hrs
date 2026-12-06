'''Estado vigente da aeronave (inputs DT + perfil + incidencias + washout).'''

import copy
import json
import os
import re
from datetime import datetime, timezone

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
ESTADO_PATH = os.path.join(HERE, 'estado.json')
CHECAGEM_PATH = os.path.join(HERE, 'checagem.json')
STANDARD_AIRPLANE_PATH = os.path.join(ROOT, 'designTool', 'standard_airplane.py')

_ASSIGN = re.compile(r"^(\s*)'([^']+)'(\s*:\s*)(.*)$")
_SIMPLE_NUM = re.compile(r'^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$')
_HEADER_ATIVO = (
    "        # NJ-0502. Valores ativos sincronizados pelo pipeline "
    "(pipeline/estado.json)."
)


def json_safe(obj):
    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, (np.floating, np.integer)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (float, int, str, bool)) or obj is None:
        return obj
    return str(obj)


def load():
    if not os.path.isfile(ESTADO_PATH):
        return None
    with open(ESTADO_PATH, encoding='utf-8') as f:
        return json.load(f)


def inputs_vigentes():
    '''None se nao houver estado ativo (cai no my_airplane do DT).'''
    st = load()
    if not st or not st.get('ativo', False):
        return None
    return copy.deepcopy(st['inputs'])


def save(estado, sync_dt=True):
    estado = json_safe(estado)
    estado['atualizado'] = datetime.now(timezone.utc).isoformat()
    os.makedirs(HERE, exist_ok=True)
    with open(ESTADO_PATH, 'w', encoding='utf-8') as f:
        json.dump(estado, f, indent=2)
    if sync_dt and estado.get('ativo') and estado.get('inputs'):
        n = sync_standard_airplane(estado['inputs'])
        if n:
            print('  standard_airplane.py: %d valor(es) do my_airplane atualizado(s)'
                  % n)
    return ESTADO_PATH


def save_checagem(relatorio):
    relatorio = json_safe(relatorio)
    with open(CHECAGEM_PATH, 'w', encoding='utf-8') as f:
        json.dump(relatorio, f, indent=2)
    return CHECAGEM_PATH


def default_from_dt():
    import sys
    if ROOT not in sys.path:
        sys.path.insert(0, ROOT)
    from designTool.standard_airplane import standard_airplane
    ap = standard_airplane('my_airplane')
    return {
        'ativo': True,
        'fonte': 'standard_airplane.my_airplane',
        'inputs': json_safe(ap['inputs']),
        'perfil': {
            'dat': os.path.join(ROOT, 'AVL_package', 'airfoil_lab03.dat'),
            'clmax_w': float(ap['inputs']['clmax_w']),
            'CLref': None,
        },
        'avl': {
            'iw_deg': 4.5,
            'it_fwd_deg': None,
            'it_aft_deg': None,
            'twist_deg': -7.0,
            'SM_aft': None,
            'Xnp_m': None,
        },
    }


def _is_number(v):
    if isinstance(v, bool) or v is None:
        return False
    return isinstance(v, (int, float, np.integer, np.floating))


def _fmt_num(x):
    if isinstance(x, (int, np.integer)) and not isinstance(x, bool):
        return str(int(x))
    return format(float(x), '.16g')


def _lookup_input(inputs, key):
    if key in inputs and not isinstance(inputs[key], dict):
        return True, inputs[key]
    eng = inputs.get('engine')
    if isinstance(eng, dict) and key in eng:
        return True, eng[key]
    return False, None


def _eval_rhs(expr, ns):
    return eval(expr, {'__builtins__': {}}, ns)  # noqa: S307  (expr do proprio arquivo)


def _rewrite_rhs(expr, new_val, ns):
    expr = expr.strip()
    suffixes = (
        ('*np.pi/180', lambda v: v * 180.0 / np.pi),
        ('*gravity', lambda v: v / ns['gravity']),
        ('*ft2m', lambda v: v / ns['ft2m']),
        ('*nm2m', lambda v: v / ns['nm2m']),
        ('*lb2N', lambda v: v / ns['lb2N']),
    )
    for suf, conv in suffixes:
        if expr.endswith(suf):
            prefix = expr[:-len(suf)].strip()
            if _SIMPLE_NUM.match(prefix):
                return _fmt_num(conv(new_val)) + suf
    return _fmt_num(new_val)


def _close(a, b):
    a, b = float(a), float(b)
    return abs(a - b) <= 1e-10 + 1e-12 * max(abs(a), abs(b), 1.0)


def _eol(raw):
    if raw.endswith('\r\n'):
        return '\r\n'
    if raw.endswith('\n'):
        return '\n'
    return ''


def _ns_dt():
    if ROOT not in __import__('sys').path:
        __import__('sys').path.insert(0, ROOT)
    from designTool.constants import ft2m, gravity, lb2N, nm2m
    return {
        'np': np,
        'pi': np.pi,
        'ft2m': ft2m,
        'gravity': gravity,
        'nm2m': nm2m,
        'lb2N': lb2N,
    }


def sync_standard_airplane(inputs, path=None):
    '''Atualiza so o bloco my_airplane, preservando comentarios e expressoes.'''
    path = path or STANDARD_AIRPLANE_PATH
    with open(path, encoding='utf-8') as f:
        original = f.read()
    lines = original.splitlines(keepends=True)
    start = None
    end = None
    for i, line in enumerate(lines):
        if "elif name == 'my_airplane'" in line:
            start = i
            continue
        if start is not None and re.match(r'\s*airplane\s*=', line):
            end = i
            break
    if start is None or end is None:
        raise RuntimeError('bloco my_airplane nao encontrado em %s' % path)

    ns = _ns_dt()
    n_changed = 0
    new_lines = lines[:]
    for i in range(start, end):
        raw = new_lines[i]
        if raw.lstrip().startswith('#'):
            if 'Valores ativos' in raw:
                cand = _HEADER_ATIVO + _eol(raw)
                if raw != cand:
                    new_lines[i] = cand
                    n_changed += 1
            continue
        m = _ASSIGN.match(raw.rstrip('\r\n'))
        if not m:
            continue
        indent, key, colon, rest = m.groups()
        if "'" in rest.split('#', 1)[0]:
            continue
        code, hashsep, comment = rest.partition('#')
        has_comma = code.rstrip().endswith(',')
        expr = code.rstrip().rstrip(',').strip()
        if not expr:
            continue
        found, val = _lookup_input(inputs, key)
        if not found or not _is_number(val):
            continue
        try:
            old = _eval_rhs(expr, ns)
        except Exception:
            continue
        if not _is_number(old) or _close(old, val):
            continue
        new_expr = _rewrite_rhs(expr, val, ns)
        comma = ',' if has_comma else ''
        trail = (' #' + comment.rstrip('\r')) if hashsep else ''
        if '(DT atual)' in trail:
            trail = trail.replace('(DT atual)', '(pipeline)')
        elif hashsep and '(pipeline)' not in trail:
            trail += ' (pipeline)'
        new_lines[i] = '%s\'%s\'%s%s%s%s%s' % (
            indent, key, colon, new_expr, comma, trail, _eol(raw))
        n_changed += 1

    text = ''.join(new_lines)
    if text == original:
        return 0
    compile(text, path, 'exec')
    with open(path, 'w', encoding='utf-8') as f:
        f.write(text)
    return n_changed
