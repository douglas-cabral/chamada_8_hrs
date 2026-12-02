'''Refaz, nas curvas em cache, os pontos em que o XFOIL nao capturou o estol
(stall_captured = False), com o clmax() corrigido.
Uso: python refaz_curvas.py'''
import glob
import json

import numpy as np

import curvas_clmax as cc
import estudo_asa as ea


def main():
    for arq in sorted(glob.glob(cc.os.path.join(cc.CACHE, '*.json'))):
        d = json.load(open(arq, encoding='utf-8'))
        nome = d['nome']
        xy = ea.coords('lab03' if nome == 'airfoil_lab03' else nome)
        mudou = False
        for i, c in enumerate(d['casos']):
            if c.get('stall_captured', True):
                continue
            novo = cc._job((xy.tolist(), c['Re']))
            print('%-12s Re=%.2e: clmax %.4f -> %.4f (estol %s), cl_son %s'
                  % (nome, c['Re'], c['clmax'], novo['clmax'],
                     novo['stall_captured'], novo['cl_sonico']), flush=True)
            d['casos'][i] = novo
            mudou = True
        if mudou:
            json.dump(d, open(arq, 'w', encoding='utf-8'), indent=2)


if __name__ == '__main__':
    main()
