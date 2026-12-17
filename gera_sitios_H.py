import argparse
import csv
import os
import re
import shutil
import sys

import numpy as np
from ase import Atoms
from ase.data import covalent_radii, atomic_numbers
from ase.io import read, write

CN_SUPERFICIE = 11
R_H = covalent_radii[1]
ALTURA_MIN = 0.5
ACRESCIMO = {"atop": 0.0, "bridge": 0.1, "fcc": 0.2, "hcp": 0.2, "hollow4": 0.3}
ARQUIVOS_BASE = ["INCAR", "KPOINTS", "job_c.sh", "job_t.sh", "vdw_kernel.bindat"]
SUFIXOS_POT = ["", "_sv", "_pv", "_s", "_h", "_d"]


def unit(v):
    return v / np.linalg.norm(v)


def vizinhanca(pos, fator):
    d = np.linalg.norm(pos[:, None] - pos[None], axis=2)
    np.fill_diagonal(d, np.inf)
    corte = np.median(d.min(axis=1)) * fator
    return d < corte, corte


def normal_sitio(p, centro):
    c = p.mean(axis=0)
    rad = unit(c - centro)
    if len(p) == 1:
        return rad
    if len(p) == 2:
        b = unit(p[1] - p[0])
        return unit(rad - rad.dot(b) * b)
    n = np.linalg.svd(p - c)[2][2]
    return n if n.dot(rad) > 0 else -n


def candidatos(adj, sup):
    s = set(sup)
    for i in sup:
        yield "atop", (i,)
    for i in sup:
        for j in sup:
            if j > i and adj[i, j]:
                yield "bridge", (i, j)
    for i in sup:
        for j in sup:
            if j <= i or not adj[i, j]:
                continue
            for k in sup:
                if k > j and adj[i, k] and adj[j, k]:
                    yield "hollow3", (i, j, k)
    vistos = set()
    for i in sup:
        viz_i = [j for j in np.where(adj[i])[0] if j in s]
        for j in viz_i:
            for k in viz_i:
                if k <= j or adj[j, k]:
                    continue
                for l in np.where(adj[j] & adj[k])[0]:
                    if l in s and l != i and not adj[i, l]:
                        q = tuple(sorted((i, j, k, l)))
                        if q not in vistos:
                            vistos.add(q)
                            yield "hollow4", q


def tipo_hollow3(idx, adj, pos, n):
    comum = adj[idx[0]] & adj[idx[1]] & adj[idx[2]]
    c = pos[list(idx)].mean(axis=0)
    for m in np.where(comum)[0]:
        if (pos[m] - c).dot(n) < 0:
            return "hcp"
    return "fcc"


def posiciona_H(p, simbolos, n, extra):
    c = p.mean(axis=0)
    alvo = R_H + np.mean([covalent_radii[atomic_numbers[s]] for s in simbolos]) + extra
    r = np.linalg.norm(p - c, axis=1).mean()
    h = np.sqrt(max(alvo**2 - r**2, ALTURA_MIN**2))
    return c + h * n, alvo, h


def acha_potcar(pp, el):
    for suf in SUFIXOS_POT:
        f = os.path.join(pp, el + suf, "POTCAR")
        if os.path.isfile(f):
            return f
    sys.exit(f"nao achei POTCAR do {el} em {pp}")


def blocos(simbolos):
    out = []
    for s in simbolos:
        if not out or out[-1] != s:
            out.append(s)
    return out


def escreve_potcar(dest, pristina, simbolos, pp):
    pot_prist = os.path.join(pristina, "POTCAR")
    with open(dest, "w", newline="\n") as fo:
        if os.path.isfile(pot_prist):
            with open(pot_prist) as fi:
                txt = fi.read()
            if txt.count("TITEL") != len(blocos(simbolos)):
                print(f"  aviso: POTCAR da pristina tem {txt.count('TITEL')} elementos e o POSCAR {len(blocos(simbolos))}")
            fo.write(txt)
        else:
            for el in blocos(simbolos):
                with open(acha_potcar(pp, el)) as fi:
                    fo.write(fi.read())
        with open(acha_potcar(pp, "H")) as fi:
            fo.write(fi.read())


def escreve_incar(orig, dest, n_total):
    with open(orig) as f:
        txt = f.read()
    novo, k = re.subn(r"(MAGMOM\s*=\s*)\d+(\*\S+)", rf"\g<1>{n_total}\2", txt)
    if k == 0 and "MAGMOM" in txt:
        print("  aviso: MAGMOM do INCAR nao esta no formato N*valor, confere na mao")
    with open(dest, "w", newline="\n") as f:
        f.write(novo)


def processa(pristina, args):
    pasta_np = os.path.dirname(pristina)
    nome = os.path.relpath(pasta_np, args.raiz)
    contcar = os.path.join(pristina, "CONTCAR")
    poscar = os.path.join(pristina, "POSCAR")
    if not os.path.isfile(contcar) or os.path.getsize(contcar) == 0:
        if not os.path.isfile(poscar):
            print(f"{nome}: sem CONTCAR e sem POSCAR, pulando")
            return
        if not args.poscar:
            print(f"{nome}: sem CONTCAR, pulando (use --poscar pra adsorver no POSCAR)")
            return
        contcar = poscar
    ads = os.path.join(pasta_np, "ads")
    if os.path.isdir(ads) and not args.forcar and any(re.match(r"\d{3}_", p) for p in os.listdir(ads)):
        print(f"{nome}: ja tem sitios na pasta ads, pulando (use --forcar)")
        return

    relax = read(contcar, format="vasp")
    topo = read(poscar, format="vasp") if os.path.isfile(poscar) and not args.so_contcar else relax
    if len(topo) != len(relax) or list(topo.symbols) != list(relax.symbols):
        print(f"{nome}: POSCAR e CONTCAR nao batem, usando so o CONTCAR")
        topo = relax

    adj, corte = vizinhanca(topo.positions, args.fator)
    cn = adj.sum(axis=1)
    sup = [i for i in range(len(topo)) if cn[i] < CN_SUPERFICIE]
    pos = relax.positions
    centro = pos.mean(axis=0)
    simb = np.array(relax.get_chemical_symbols())
    print(f"{nome}: {len(sup)} atomos na superficie (corte {corte:.2f} A)")

    sitios = {}
    for tipo, idx in candidatos(adj, sup):
        p = pos[list(idx)]
        n = normal_sitio(p, centro)
        if tipo == "hollow3":
            tipo = tipo_hollow3(idx, adj, pos, n)
        chave = (tipo,) + tuple(sorted(f"{simb[i]}{cn[i]}" for i in idx))
        if chave in sitios:
            continue
        h, alvo, altura = posiciona_H(p, simb[list(idx)], n, ACRESCIMO[tipo] + args.extra)
        outros = np.delete(np.linalg.norm(pos - h, axis=1), idx)
        if outros.min() < alvo:
            continue
        sitios[chave] = (h, alvo, altura, outros.min())

    os.makedirs(ads, exist_ok=True)
    linhas = []
    for k, chave in enumerate(sorted(sitios, key=lambda c: (["atop", "bridge", "fcc", "hcp", "hollow4"].index(c[0]), c)), 1):
        h, alvo, altura, dmin = sitios[chave]
        rotulo = f"{k:03d}_{chave[0]}_{''.join(chave[1:])}"
        d = os.path.join(ads, rotulo)
        os.makedirs(d, exist_ok=True)
        write(os.path.join(d, "POSCAR"), relax + Atoms("H", [h]), format="vasp", direct=True)
        escreve_potcar(os.path.join(d, "POTCAR"), pristina, list(simb), args.pp)
        for arq in ARQUIVOS_BASE:
            orig = os.path.join(args.base, arq)
            if not os.path.isfile(orig):
                continue
            if arq == "INCAR":
                escreve_incar(orig, os.path.join(d, arq), len(relax) + 1)
            else:
                shutil.copy2(orig, d)
        linhas.append([rotulo, f"{alvo:.3f}", f"{altura:.3f}", f"{dmin:.3f}"])

    with open(os.path.join(ads, "sitios.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pasta", "dist_H_metal_A", "altura_A", "dist_min_outros_A"])
        w.writerows(linhas)
    print(f"  {len(linhas)} sitios gerados em {ads}")


def main():
    ap = argparse.ArgumentParser(description="gera as pastas de adsorcao de H (atop, bridge, fcc, hcp, hollow4) pras NPs")
    ap.add_argument("raiz", help="pasta onde procurar as NPs (cada uma com uma subpasta pristina)")
    ap.add_argument("--base", default=".", help="pasta com INCAR, KPOINTS, jobs e vdw_kernel.bindat")
    ap.add_argument("--pp", default=os.environ.get("VASP_POTPAW"), help="pasta potpaw_PBE (padrao: variavel VASP_POTPAW)")
    ap.add_argument("--extra", type=float, default=0.0, help="soma na distancia H-metal (A)")
    ap.add_argument("--fator", type=float, default=1.25, help="fator do corte de vizinhos")
    ap.add_argument("--so-contcar", action="store_true", help="usa o CONTCAR tambem pra achar a superficie")
    ap.add_argument("--poscar", action="store_true", help="se a NP nao tiver CONTCAR, adsorve no POSCAR (estrutura nao relaxada)")
    ap.add_argument("--forcar", action="store_true", help="escreve mesmo se ja existir a pasta ads")
    args = ap.parse_args()
    if not args.pp or not os.path.isdir(args.pp):
        sys.exit("defina a pasta dos POTCAR com --pp ou com a variavel VASP_POTPAW")

    for root, dirs, _ in os.walk(args.raiz):
        dirs.sort()
        if os.path.basename(root) == "pristina":
            dirs[:] = []
            processa(root, args)


if __name__ == "__main__":
    main()
