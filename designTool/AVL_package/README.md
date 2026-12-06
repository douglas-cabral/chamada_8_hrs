# AVL_package — NJ-0502

Modelos AVL da aeronave final (asa do Hype) e o pacote AVL da disciplina.

## Aeronave final

| Arquivo | O que é |
|---|---|
| **`fwd.avl`** | Aeronave completa com CG dianteiro (`Xref` = 28,751 m) |
| **`aft.avl`** | Aeronave completa com CG traseiro (`Xref` = 29,910 m) |
| **`otim_au1_175.dat`** | Perfil interno da asa (y = 0 e y = 2,98 m) |
| **`otim_au1_225.dat`** | Perfil externo da asa (y = 21,01 m até a ponta, 31,84 m) |
| `fuseB737_nondim.dat` | Forma da fuselagem (737 escalada), lida pelo `BODY` |
| `asa_vigente.json` | Números da asa: i_w, i_t, washout, CL_max de seção crítica, CD do AVL |
| `gerador/` | `_write_avl_trap.py` + `avl_check.py`: geram `fwd.avl`/`aft.avl` a partir do `my_airplane` |

Os dois `.avl` têm a mesma geometria. Só o `Xref` muda.

- Planta trapezoidal do designTool vigente: S_ref = 382,934 m², c_ref = 6,904 m, b_ref = 63,682 m.
- Mach 0,85. `CDp` = 0,013280, que é o CD0 de cruzeiro do designTool.
- Asa: `ANGLE` 6,6779° (i_w, fuselagem nivelada no cruzeiro) e washout linear até −9° na ponta. O AVL interpola os dois perfis entre 2,98 m e 21,01 m.
- EH (`Stab`) com `DESIGN it`. O i_t entra em tempo de execução (variável de projeto 1 no menu `de`): −0,167° no `fwd.avl` e +1,306° no `aft.avl`.
- EV (`Fin`), fuselagem (`BODY`) e naceles em y = ±9,92 m.
- Controles: `flap`, `slat`, `aileron`, `elevator`, `rudder`.

Os números da asa estão em `asa_vigente.json` e, com os coeficientes CST e as
curvas de cl_max dos perfis, em `../asa_padrao/parametros.json`.

## Como rodar

Execute a partir desta pasta, porque os modelos leem os `.dat` por caminho relativo:

```
avl337.exe
LOAD fwd.avl
OPER
A A 2        (alpha = 2 graus)
X            (executa)
ST           (derivadas de estabilidade; mostra o ponto neutro Xnp)
```

Os scripts do Lab 04 e do Lab 06 rodam o AVL em lote por
`lab04_aero/avl_tools.py`, numa cópia desta pasta (`lab04_aero/_avl_tmp/`).

## Como regenerar `fwd.avl` e `aft.avl`

Só é preciso se a aeronave (`my_airplane`) mudar. Em `gerador/`:

```python
import json, _write_avl_trap as trap, opt_common as oc
ap = oc.run_designTool(oc.get_baseline())
p = json.load(open('../../asa_padrao/parametros.json', encoding='utf-8'))
perfil = lambda y: 'otim_au1_175.dat' if y < 10.0 else 'otim_au1_225.dat'
CDp = trap.cruise_cd0(ap)
for nome, xref in (('fwd', ap['balance']['xcg_fwd']), ('aft', ap['balance']['xcg_aft'])):
    trap.write_avl('../%s.avl' % nome, 'NJ-0502 %s | asa do Hype' % nome.upper(), ap, xref, CDp,
                   wing_angle=round(p['iw_deg'], 4), twist_tip=p['washout_deg'], airfoil=perfil)
```

Em 05/12 essa rotina reproduziu os dois arquivos atuais sem nenhuma diferença
numérica. Só mudam o título e uma linha de comentário.

## Outros arquivos

| Arquivo | O que é |
|---|---|
| `avl337.exe`, `docs/` | AVL 3.37 (Windows), tutorial e manual (professor) |
| `b737simple.avl`, `b737mod.avl`, `a1.dat`, `sd7037.dat` | Modelos de exemplo do professor (737, em pés) |
| `airfoil_lab03.dat` | Perfil único do Lab 03. Não é perfil da asa final. Fica aqui porque `lab04_aero/xfoil_perfil.py` o usa no critério secundário "normal" do item 4 |

Arquivos que os scripts do Lab 04 recriam a cada execução e que não vão para
o GitHub (ver `.gitignore`): `fwd_reta.avl`, `aft_reta.avl`, `*_washout.avl`,
`wash_*.avl`.

As asas que não entram no relatório final (asa do Lab 04, `f050`,
`raiz2_cm06` + `ponta2_cm14`) estão em `../_historico/AVL_asas_antigas/`. O
estudo da quebra Yehudi está em `../_historico/estudo_quebra_asa/`.
