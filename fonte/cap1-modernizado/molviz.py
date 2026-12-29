"""
molviz.py — padrão único de visualização molecular da apostila
================================================================

Um só módulo para TODAS as figuras moleculares do livro, para que todo
capítulo tenha a mesma linguagem visual:

    from molviz import estrutura2d, serie2d, ligante3d, complexo, proteina, propriedades

Convenções visuais (valem para o livro inteiro)
-----------------------------------------------
* Proteína ........ cartoon cinza-claro (#cfd6df); cadeias extras ocultas
* Ligante ......... bastões grossos, carbonos LARANJA
* Resíduos do sítio bastões finos, carbonos AZUL-PETRÓLEO + rótulo (ex.: Trp86)
* Interações ...... tracejados: amarelo = ligação de H, azul = interação iônica,
                    verde = cátion–π, magenta = empilhamento π–π
* 2D (RDKit) ...... mesmo traço, fonte e paleta de destaque em todos os desenhos:
                    azul = centro catiônico, vermelho = aceptor de H,
                    laranja = grupo lábil/reativo, cinza = região hidrofóbica
Dependências: rdkit, py3Dmol, numpy  (pip install rdkit py3Dmol numpy)
"""
from __future__ import annotations

import html
import re
import itertools
import uuid

import numpy as np
import py3Dmol
from IPython.display import HTML, display
from rdkit import Chem
from rdkit import Geometry
from rdkit.Chem import AllChem, Crippen, Descriptors, rdCoordGen, rdDepictor, rdFMCS, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Geometry import Point2D

# ------------------------------------------------------------------ paleta
COR = {
    "proteina": "#cfd6df",
    "ligante": "orangeCarbon",
    "residuo": "cyanCarbon",
    "hbond": "#e6b800",
    "cation_pi": "#2ca02c",
    "pi_pi": "#c2185b",
}
# cores de destaque 2D (RGB 0–1) — papéis farmacofóricos
DESTAQUE = {
    "cation": (0.55, 0.70, 1.00),
    "aceptor": (1.00, 0.62, 0.62),
    "labil": (1.00, 0.75, 0.40),
    "hidrofobico": (0.80, 0.80, 0.80),
    "novo": (0.70, 0.90, 0.60),
}
LARGURA = 640
ALTURA = 420

_AROM = {
    "PHE": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TYR": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TRP": ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"],  # anel benzênico do indol
    "HIS": ["CG", "ND1", "CD2", "CE1", "NE2"],
}
_TRES = {"ALA": "Ala", "ARG": "Arg", "ASN": "Asn", "ASP": "Asp", "CYS": "Cys", "GLN": "Gln",
         "GLU": "Glu", "GLY": "Gly", "HIS": "His", "ILE": "Ile", "LEU": "Leu", "LYS": "Lys",
         "MET": "Met", "PHE": "Phe", "PRO": "Pro", "SER": "Ser", "THR": "Thr", "TRP": "Trp",
         "TYR": "Tyr", "VAL": "Val"}


# ================================================================== 2D
def _opcoes(d):
    o = d.drawOptions()
    o.bondLineWidth = 2
    o.addStereoAnnotation = True
    o.legendFontSize = 16
    o.annotationFontScale = 0.8
    o.highlightRadius = 0.35
    o.setBackgroundColour((1, 1, 1, 0))
    o.clearBackground = False
    return o


def _papeis(mol, papeis):
    """papeis = {'cation': SMARTS ou lista de SMARTS, ...} -> (atoms, cores)"""
    atoms, cores = [], {}
    for papel, smarts in (papeis or {}).items():
        for sm in ([smarts] if isinstance(smarts, str) else smarts):
            patt = Chem.MolFromSmarts(sm)
            if patt is None:
                raise ValueError(f"SMARTS inválido em '{papel}': {sm}")
            for match in mol.GetSubstructMatches(patt):
                for a in match:
                    atoms.append(a)
                    cores[a] = DESTAQUE[papel]
    return list(dict.fromkeys(atoms)), cores


def _svg(mol, legenda="", papeis=None, atoms=None, cores=None, w=300, h=230):
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    _opcoes(d)
    if papeis:
        atoms, cores = _papeis(mol, papeis)
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol, highlightAtoms=atoms or [],
                                       highlightAtomColors=cores or {}, highlightBonds=[])
    d.FinishDrawing()
    svg = d.GetDrawingText().replace("<?xml version='1.0' encoding='iso-8859-1'?>", "")
    # o nome vai em HTML, não dentro do SVG: a fonte do RDKit não traz todos os acentos
    return svg + (f'<div class="mv-nome">{html.escape(legenda)}</div>' if legenda else "")


def _separacao(mol):
    """Menor distância entre dois átomos no desenho — mede sobreposição."""
    c = mol.GetConformer()
    p = np.array([[c.GetAtomPosition(i).x, c.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())])
    if len(p) < 2:
        return 1.0
    d = np.linalg.norm(p[:, None] - p[None], axis=-1) + np.eye(len(p)) * 99
    return float(d.min())


def _espelhar(mol, padrao="c1ccc(O)cc1"):
    """Deixa o anel aromático fenólico à esquerda, como nas figuras do livro.

    Os geradores automáticos escolhem a orientação pelo grafo, e com frequência saem
    com a imagem espelhada da pose em que a classe é sempre desenhada. Espelhar em x é
    seguro para a estereoquímica porque os traços em cunha são recalculados a partir do
    grafo na hora de desenhar, e não guardados nas coordenadas.
    """
    alvo = Chem.MolFromSmarts(padrao)
    match = mol.GetSubstructMatch(alvo) if alvo is not None else ()
    if not match:
        return
    conf = mol.GetConformer()
    xs = [conf.GetAtomPosition(i).x for i in range(mol.GetNumAtoms())]
    centro = sum(xs) / len(xs)
    anel = sum(conf.GetAtomPosition(i).x for i in match) / len(match)
    if anel <= centro:
        return
    for i in range(mol.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, Geometry.Point3D(2 * centro - p.x, p.y, 0.0))
    Chem.AssignStereochemistryFrom3D if False else None
    for b in mol.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
    Chem.AssignChiralTypesFromBondDirs(mol) if False else None


def _cruzamentos(mol):
    """Quantos pares de ligações se cruzam no desenho, sem compartilhar átomo."""
    conf = mol.GetConformer()
    seg = []
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        pi, pj = conf.GetAtomPosition(i), conf.GetAtomPosition(j)
        seg.append((i, j, (pi.x, pi.y), (pj.x, pj.y)))

    def lado(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    n = 0
    for x in range(len(seg)):
        i1, j1, a, b = seg[x]
        for y in range(x + 1, len(seg)):
            i2, j2, c, d = seg[y]
            if {i1, j1} & {i2, j2}:
                continue
            if ((lado(a, b, c) > 0) != (lado(a, b, d) > 0)) and \
               ((lado(c, d, a) > 0) != (lado(c, d, b) > 0)):
                n += 1
    return n


# ---------------------------------------------------------------------------
# Gabaritos fixos: a pose canônica da morfina, desenhada uma vez e congelada.
#
# Nenhum gerador automático (CoordGen, o clássico do RDKit) acerta de forma
# confiável a orientação em que a família morfinânica é sempre impressa: anel A
# fenólico no alto à esquerda, ponte éter 4,5 à esquerda, anel C embaixo com o
# 6-OH à esquerda, ponte etanamina com o nitrogênio à direita. Os três blocos
# abaixo guardam essa pose em coordenadas 2D fixas:
#   _TPL_EPOXI     4,5-epoxi-morfinano — morfina, codeína, oxicodona, naloxona,
#                  buprenorfina, etorfina, naltrindol…
#   _TPL_MORFINANO morfinano sem a ponte éter — levorfanol, dextrometorfano,
#                  levalorfano, butorfanol.
#   _TPL_BENZO     benzomorfano — metazocina, pentazocina, fenazocina.
# São testados nessa ordem (do mais específico ao mais geral); o desenho sai de
# GenerateDepictionMatching2DStructure, que mantém a orientação do gabarito e
# acomoda os substituintes em volta. Espelhar ou girar é seguro para a
# estereoquímica: os traços em cunha são recalculados a partir do grafo na hora
# de desenhar, e não ficam guardados nas coordenadas.
# ---------------------------------------------------------------------------
_TPL_EPOXI = """
     RDKit          2D

 18 22  0  0  0  0  0  0  0  0999 V2000
    1.6524   -1.2746    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    0.6880   -1.8586    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.2762   -1.2741    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1768   -0.1382    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1790    0.8598    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6859    1.3742    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6885    2.3751    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1776    2.8734    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0566    2.3737    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0554    1.3611    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.7157    0.3597    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0544   -0.6512    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0567   -1.6521    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1779   -2.1497    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6892   -1.6514    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6880   -0.6403    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5660   -0.1387    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5677    0.8614    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
  3  4  1  0
  4  5  1  0
  5  6  2  0
  6  7  1  0
  7  8  2  0
  8  9  1  0
  9 10  2  0
 10 11  1  0
 11 12  1  0
 12 13  1  0
 13 14  1  0
 14 15  2  0
 15 16  1  0
 16 17  1  0
 17 18  1  0
 17  1  1  0
 12  4  1  0
 16  4  1  0
 10  5  1  0
 18  6  1  0
M  END"""

_TPL_MORFINANO = """
     RDKit          2D

 17 20  0  0  0  0  0  0  0  0999 V2000
    1.6524   -1.2746    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    0.6880   -1.8586    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.2762   -1.2741    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1768   -0.1382    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1790    0.8598    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6859    1.3742    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6885    2.3751    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1776    2.8734    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0566    2.3737    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0554    1.3611    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0544   -0.6512    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0567   -1.6521    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1779   -2.1497    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6892   -1.6514    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6880   -0.6403    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5660   -0.1387    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5677    0.8614    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
  3  4  1  0
  4  5  1  0
  5  6  1  0
  6  7  2  0
  7  8  1  0
  8  9  2  0
  9 10  1  0
 11 12  1  0
 12 13  1  0
 13 14  2  0
 14 15  1  0
 15 16  1  0
 16 17  1  0
 16  1  1  0
 11  4  1  0
 15  4  1  0
 10  5  2  0
 17  6  1  0
M  END"""

_TPL_BENZO = """
     RDKit          2D

 13 15  0  0  0  0  0  0  0  0999 V2000
    1.6524   -1.2746    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    0.6880   -1.8586    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.2762   -1.2741    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1768   -0.1382    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1790    0.8598    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6859    1.3742    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6885    2.3751    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.1776    2.8734    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0566    2.3737    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0554    1.3611    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6880   -0.6403    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5660   -0.1387    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5677    0.8614    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
  3  4  1  0
  4  5  1  0
  5  6  1  0
  6  7  2  0
  7  8  1  0
  8  9  2  0
  9 10  1  0
 11 12  1  0
 12 13  1  0
 12  1  1  0
 11  4  1  0
 10  5  2  0
 13  6  1  0
M  END"""

_tpl_cache = {}


def _gabaritos():
    """Os três gabaritos já preparados como consulta (ordem: do mais específico)."""
    if "lista" not in _tpl_cache:
        ps = Chem.AdjustQueryParameters.NoAdjustments()
        ps.makeBondsGeneric = True   # o anel C pode estar insaturado, saturado ou cetônico
        lista = []
        for bloco in (_TPL_EPOXI, _TPL_MORFINANO, _TPL_BENZO):
            ref = Chem.MolFromMolBlock(bloco)
            if ref is None:
                continue
            lista.append((ref, Chem.AdjustQueryProperties(ref, ps)))
        _tpl_cache["lista"] = lista
    return _tpl_cache["lista"]


def _alinhar(mol, ref, consulta):
    """Gira/espelha o desenho do mol até o núcleo ficar sobre o do gabarito.

    Para os que têm pontes extras (orvinóis 6,14; o indol do naltrindol), copiar as
    coordenadas do gabarito espreme o substituinte contra o núcleo. Aqui o desenho é
    o do CoordGen, que acomoda a ponte, e só a orientação vem do gabarito: uma
    transformação rígida (rotação, com reflexão quando ela aproxima mais) ajustada
    pelos átomos do núcleo. Reflexão não mexe na estereoquímica, que é recalculada
    do grafo na hora de desenhar.
    """
    ma, mb = mol.GetSubstructMatch(consulta), ref.GetSubstructMatch(consulta)
    if not ma or len(ma) != len(mb):
        return False
    ca, cb = mol.GetConformer(), ref.GetConformer()
    A = np.array([[ca.GetAtomPosition(i).x, ca.GetAtomPosition(i).y] for i in ma])
    B = np.array([[cb.GetAtomPosition(i).x, cb.GetAtomPosition(i).y] for i in mb])
    a0, b0 = A.mean(0), B.mean(0)
    U, _, Vt = np.linalg.svd((A - a0).T @ (B - b0))
    R = (U @ Vt).T            # reflexão permitida: não forçamos det = +1
    for i in range(mol.GetNumAtoms()):
        p = ca.GetAtomPosition(i)
        x, y = (np.array([p.x, p.y]) - a0) @ R.T + b0
        ca.SetAtomPosition(i, Geometry.Point3D(float(x), float(y), 0.0))
    return True


def _anel_extra(mol, match):
    """Há anel fundido ou em ponte sobre o núcleo que o gabarito não prevê?

    É o caso dos orvinóis (ponte 6,14-etano ou eteno da buprenorfina, da etorfina e
    da diprenorfina) e do indol fundido do naltrindol. Copiar as coordenadas do
    gabarito nesses casos espreme o anel novo contra o núcleo; eles recebem o
    desenho do CoordGen, apenas girado até a pose do gabarito.
    """
    nucleo = set(match)
    for anel in mol.GetRingInfo().AtomRings():
        dentro = sum(1 for i in anel if i in nucleo)
        if dentro >= 2 and dentro < len(anel):
            return True
    return False



def _cruzamentos(mol):
    """Número de pares de ligações que se cruzam no desenho."""
    c = mol.GetConformer()
    p = [(c.GetAtomPosition(i).x, c.GetAtomPosition(i).y) for i in range(mol.GetNumAtoms())]
    bs = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    ccw = lambda a, b, q: (q[1] - a[1]) * (b[0] - a[0]) - (b[1] - a[1]) * (q[0] - a[0])
    n = 0
    for i in range(len(bs)):
        for j in range(i + 1, len(bs)):
            a, b = bs[i]; e, f = bs[j]
            if len({a, b, e, f}) < 4:
                continue
            A, B, E, F = p[a], p[b], p[e], p[f]
            if ccw(A, B, E) * ccw(A, B, F) < 0 and ccw(E, F, A) * ccw(E, F, B) < 0:
                n += 1
    return n


def _lineares(mol):
    """Átomos de anel com duas ligações alinhadas a 180° (o RDKit escreve "C" neles)."""
    c = mol.GetConformer()
    n = 0
    for a in mol.GetAtoms():
        nb = [x.GetIdx() for x in a.GetNeighbors()]
        if len(nb) == 2 and a.IsInRing():
            o = np.array([c.GetAtomPosition(a.GetIdx()).x, c.GetAtomPosition(a.GetIdx()).y])
            v1 = np.array([c.GetAtomPosition(nb[0]).x, c.GetAtomPosition(nb[0]).y]) - o
            v2 = np.array([c.GetAtomPosition(nb[1]).x, c.GetAtomPosition(nb[1]).y]) - o
            if v1 @ v2 / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9) < -0.97:
                n += 1
    return n


_TROPINA = None


def _tropina():
    """Tropina na pose de livro (ponte N por cima do anel de seis), usada como gabarito."""
    global _TROPINA
    if _TROPINA is None:
        _TROPINA = Chem.MolFromSmiles("CN1C2CCC1CC(C2)O")
        rdDepictor.Compute2DCoords(_TROPINA, useRingTemplates=True)
    return _TROPINA

_EPOX = Chem.MolFromSmarts("[#6;R]1[#8;R][#6;R]1")


def _epoxido_livre(mol):
    """Recoloca o O de cada epóxido no ponto, em volta da ligação C–C, que zera os
    cruzamentos e mais afasta os átomos. Devolve True se o desenho ficou sem cruzar."""
    c = mol.GetConformer()
    for a, o, b in mol.GetSubstructMatches(_EPOX):
        pa = np.array([c.GetAtomPosition(a).x, c.GetAtomPosition(a).y])
        pb = np.array([c.GetAtomPosition(b).x, c.GetAtomPosition(b).y])
        meio, L, melhor = (pa + pb) / 2, np.linalg.norm(pa - pb), None
        for ang in np.linspace(0, 2 * np.pi, 72, endpoint=False):
            for r in (0.6, 0.8, 1.0):
                q = meio + r * L * np.array([np.cos(ang), np.sin(ang)])
                c.SetAtomPosition(o, Geometry.Point3D(float(q[0]), float(q[1]), 0.0))
                nota = (_cruzamentos(mol), -_separacao(mol), abs(r - 0.8))
                if melhor is None or nota < melhor[0]:
                    melhor = (nota, q)
        c.SetAtomPosition(o, Geometry.Point3D(float(melhor[1][0]), float(melhor[1][1]), 0.0))
    return _cruzamentos(mol) == 0


_TROPANO = Chem.MolFromSmarts("[#6]1[#6][#6]2[#6][#6][#6]([#6]1)[#7]2")


def _coords2d(mol):
    """Coordenadas 2D na pose canônica de livro.

    Para a família morfinânica a orientação vem sempre dos gabaritos fixos. O
    caminho normal é copiar as coordenadas do gabarito; quando isso aperta os
    átomos (pontes extras), o desenho sai do CoordGen e só é girado até casar com
    o gabarito. Quem não é morfinano fica com o CoordGen (o mesmo motor do
    Maestro); o gerador clássico do RDKit só entra se o CoordGen sobrepuser átomos.
    """
    for ref, consulta in _gabaritos():
        match = mol.GetSubstructMatch(consulta)
        if not match:
            continue
        if _anel_extra(mol, match):
            solto = Chem.Mol(mol)
            try:
                rdCoordGen.AddCoords(solto)
            except Exception:
                solto = None
            if solto is not None and _alinhar(solto, ref, consulta):
                mol.RemoveAllConformers()
                mol.AddConformer(solto.GetConformer(), assignId=True)
                return
        try:
            AllChem.GenerateDepictionMatching2DStructure(
                mol, ref, refPatt=consulta, acceptFailure=False)
            return
        except Exception:
            continue
    if mol.HasSubstructMatch(_TROPANO):
        # tropanos (atropina, escopolamina, tiotrópio...): o molde de anéis em ponte
        # do RDKit dá a pose de livro, com a ponte N–CH₃ por cima do anel de seis.
        # O CoordGen achata o biciclo e esconde o nitrogênio.
        # 1º: copiar o biciclo da tropina (serve a tróspio, ipratrópio, atropina);
        # com epóxido na ponte o gabarito cruza ligações, e aí vale o molde de anéis.
        gab = Chem.Mol(mol)
        try:
            AllChem.GenerateDepictionMatching2DStructure(
                gab, _tropina(), refPatt=_TROPANO, acceptFailure=False)
            if _cruzamentos(gab) == 0 and _lineares(gab) == 0 and _separacao(gab) > 0.30:
                mol.RemoveAllConformers()
                mol.AddConformer(gab.GetConformer(), assignId=True)
                return
        except Exception:
            pass
        molde = Chem.Mol(mol)
        try:
            rdDepictor.Compute2DCoords(molde, useRingTemplates=True)
            if _separacao(molde) > 0.30 and _cruzamentos(molde) == 0:
                mol.RemoveAllConformers()
                mol.AddConformer(molde.GetConformer(), assignId=True)
                return
        except Exception:
            pass
        # 3º (N quaternário + epóxido: butilescopolamina, tiotrópio): gabarito da
        # tropina, com o oxigênio do epóxido recolocado onde não cruza nada.
        try:
            if gab.GetNumConformers() and _epoxido_livre(gab) and _separacao(gab) > 0.30:
                mol.RemoveAllConformers()
                mol.AddConformer(gab.GetConformer(), assignId=True)
                return
        except Exception:
            pass
    alvo = Chem.Mol(mol)
    try:
        rdCoordGen.AddCoords(alvo)
        bom = _separacao(alvo) > 0.35
    except Exception:
        bom = False
    if bom and rdMolDescriptors.CalcNumBridgeheadAtoms(mol) > 0:
        # biciclos em ponte (quinuclidina, citisina): o CoordGen às vezes cruza ligações
        molde = Chem.Mol(mol)
        try:
            rdDepictor.Compute2DCoords(molde, useRingTemplates=True)
            nota = lambda m: (_cruzamentos(m) + _lineares(m), -_separacao(m))
            if _separacao(molde) > 0.35 and nota(molde) < nota(alvo):
                alvo = molde
        except Exception:
            pass
    if not bom:
        alternativa = Chem.Mol(mol)
        try:
            AllChem.Compute2DCoords(alternativa)
            if _separacao(alternativa) > _separacao(alvo):
                alvo = alternativa
        except Exception:
            pass
    mol.RemoveAllConformers()
    try:
        mol.AddConformer(alvo.GetConformer(), assignId=True)
    except Exception:
        AllChem.Compute2DCoords(mol)
    if mol.GetNumHeavyAtoms() > 40:
        _deitar(mol)
    _espelhar(mol)


def _deitar(mol):
    """Gira o desenho até o eixo principal ficar na horizontal.

    Moléculas grandes e alongadas (mivacúrio) saem do CoordGen na diagonal e
    ficam minúsculas na caixa; deitadas, ocupam a largura da figura."""
    c = mol.GetConformer()
    p = np.array([[c.GetAtomPosition(i).x, c.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())])
    centro = p.mean(0)
    _, _, vt = np.linalg.svd(p - centro, full_matrices=False)
    ang = np.arctan2(vt[0, 1], vt[0, 0])
    r = np.array([[np.cos(-ang), -np.sin(-ang)], [np.sin(-ang), np.cos(-ang)]])
    q = (p - centro) @ r.T
    for i, (x, y) in enumerate(q):
        c.SetAtomPosition(i, Geometry.Point3D(float(x), float(y), 0.0))


def _pos_mcs(m, ref, core):
    """Desenha o mol alinhado à referência pelo núcleo comum, sem espremer átomos.

    O alinhamento por subestrutura máxima é o que permite pintar de verde só o que
    mudou, mas ele impõe as coordenadas da referência ao núcleo e deixa os
    substituintes novos se acomodarem como der — na série do fentanil, o éster em
    C-4 da remifentanila e da carfentanila acabava por cima da anilida. Quando isso
    acontece, o desenho passa a ser o do CoordGen, apenas girado até a orientação da
    referência; o verde continua no lugar, porque ele é escolhido pelo grafo.
    """
    if m.HasSubstructMatch(_TROPANO):
        # nos tropanos, impor as coordenadas do núcleo amassa os substituintes do
        # nitrogênio (ipratrópio, tiotrópio): desenha-se pelo molde e só se gira.
        solto = Chem.Mol(m)
        _coords2d(solto)
        if _alinhar(solto, ref, core):
            m.RemoveAllConformers()
            m.AddConformer(solto.GetConformer(), assignId=True)
            return
    AllChem.GenerateDepictionMatching2DStructure(m, ref, refPatt=core)
    _recanonizar(m)
    if _separacao(m) >= 0.40:
        return
    solto = Chem.Mol(m)
    try:
        rdCoordGen.AddCoords(solto)
    except Exception:
        return
    if _separacao(solto) > _separacao(m) and _alinhar(solto, ref, core):
        m.RemoveAllConformers()
        m.AddConformer(solto.GetConformer(), assignId=True)


def _recanonizar(m):
    """Devolve a pose do gabarito depois de um alinhamento por MCS.

    O alinhamento por subestrutura máxima serve para pintar de verde o que mudou em
    relação à referência, mas pode girar ou espelhar a molécula: o MCS costuma ser
    menor que o núcleo inteiro e, em esqueletos simétricos, casa de mais de um jeito.
    Nos morfinanos a pose canônica vale mais que o alinhamento, e todos ficam na
    mesma orientação de qualquer modo, porque a referência também está nela.
    """
    for _, consulta in _gabaritos():
        if m.HasSubstructMatch(consulta):
            _coords2d(m)
            return


def _legenda_papeis(papeis):
    nomes = {"cation": "centro catiônico", "aceptor": "aceptor de ligação de H",
             "labil": "grupo lábil / reativo", "hidrofobico": "região hidrofóbica",
             "novo": "modificação em relação à referência"}
    itens = []
    for p in papeis:
        r, g, b = (int(255 * c) for c in DESTAQUE[p])
        itens.append(f'<span class="mv-chip" style="background:rgb({r},{g},{b})"></span>{nomes[p]}')
    return '<div class="mv-legenda">' + " &nbsp; ".join(itens) + "</div>"


def estrutura2d(smiles, nome="", papeis=None, largura=340, altura=250):
    """Uma estrutura 2D no padrão do livro, com papéis farmacofóricos opcionais.

    papeis: dict papel -> SMARTS, ex. {'cation': '[N+]', 'labil': 'C(=O)O'}
    """
    mol = Chem.MolFromSmiles(smiles)
    _coords2d(mol)
    svg = _svg(mol, nome, papeis, w=largura, h=altura)
    leg = _legenda_papeis(papeis) if papeis else ""
    display(HTML(f'<div class="mv-2d">{svg}{leg}</div>'))


def serie2d(itens, referencia=None, papeis=None, por_linha=None, largura=260, altura=200):
    """Série de análogos lado a lado, no mesmo padrão visual.

    itens: lista de (nome, smiles).
    referencia: SMILES. Quando dada e a subestrutura comum for substancial
      (>= 50 % dos átomos da referência), as moléculas são desenhadas na MESMA
      orientação do núcleo comum e os átomos que diferem ficam em verde
      ("o que mudou?"). Com análogos distantes demais, o alinhamento é
      descartado automaticamente — nesses casos use `papeis`.
    papeis: dict papel -> SMARTS aplicado a todas as moléculas (ex.
      {'cation': '[#7+]', 'aceptor': '[OX1]'}), para mostrar o farmacóforo comum
      em séries estruturalmente heterogêneas.
    """
    mols = [Chem.MolFromSmiles(s) for _, s in itens]
    ref = Chem.MolFromSmiles(referencia) if referencia else None
    if ref is not None:
        _coords2d(ref)
    blocos, alinhou = [], False
    for (nome, _), m in zip(itens, mols):
        atoms, cores, core = [], {}, None
        if ref is not None:
            mcs = rdFMCS.FindMCS([ref, m], ringMatchesRingOnly=True, completeRingsOnly=True,
                                 timeout=5)
            if mcs.numAtoms >= max(4, 0.5 * ref.GetNumAtoms()):
                core = Chem.MolFromSmarts(mcs.smartsString)
        if core is not None and m.HasSubstructMatch(core) and ref.HasSubstructMatch(core):
            try:
                _pos_mcs(m, ref, core)
                alinhou = True
                comum = set(m.GetSubstructMatch(core))
                atoms = [a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in comum]
                cores = {a: DESTAQUE["novo"] for a in atoms}
            except Exception:
                _coords2d(m)
        else:
            _coords2d(m)
        if papeis:
            atoms, cores = _papeis(m, papeis)
        blocos.append(f'<div class="mv-cel">{_svg(m, nome, atoms=atoms, cores=cores, w=largura, h=altura)}</div>')
    leg = _legenda_papeis(list(papeis)) if papeis else (_legenda_papeis(["novo"]) if alinhou else "")
    por_linha = por_linha or min(4, max(1, len(itens)))
    display(HTML(f'<div class="mv-grade" style="grid-template-columns:repeat({por_linha},1fr)">'
                 + "".join(blocos) + f"</div>{leg}"))


# ================================================================== propriedades
def propriedades(itens, pka=None):
    """Tabela de propriedades físico-químicas (RDKit) no mesmo formato em todo o livro.

    itens: lista de (nome, smiles); pka: dict nome -> pKa do ácido conjugado da amina
    (None = amônio quaternário, carga permanente). Calcula a fração neutra em pH 7,4.
    """
    pka = pka or {}
    linhas = []
    for nome, smi in itens:
        m = Chem.MolFromSmiles(smi)
        carga = Chem.GetFormalCharge(m)
        quat = any(a.GetSymbol() == "N" and a.GetFormalCharge() == 1 and a.GetTotalNumHs() == 0
                   and not a.GetIsAromatic() and a.GetDegree() == 4 for a in m.GetAtoms())
        if quat:
            neutra = "0 % (quaternário)"
        elif nome in pka and pka[nome] is not None:
            f = 1 / (1 + 10 ** (pka[nome] - 7.4))
            neutra = f"{100 * f:.1f} % (pKa ≈ {pka[nome]})"
        else:
            neutra = "—"
        linhas.append(
            f"<tr><td><b>{html.escape(nome)}</b></td><td>{Descriptors.MolWt(m):.1f}</td>"
            f"<td>{Crippen.MolLogP(m):.2f}</td><td>{rdMolDescriptors.CalcTPSA(m):.1f}</td>"
            f"<td>{rdMolDescriptors.CalcNumHBD(m)}/{rdMolDescriptors.CalcNumHBA(m)}</td>"
            f"<td>{carga:+d}</td><td>{neutra}</td></tr>")
    display(HTML(
        '<table class="mv-tab"><thead><tr><th>Composto</th><th>MM (g/mol)</th><th>cLogP*</th>'
        "<th>TPSA (Å²)</th><th>HBD/HBA</th><th>Carga formal</th><th>Fração neutra, pH 7,4</th>"
        "</tr></thead><tbody>" + "".join(linhas) + "</tbody></table>"
        '<div class="mv-nota">*cLogP de Crippen (RDKit) calculado para a espécie desenhada; '
        "valores de pKa são aproximados, da literatura.</div>"))


# ================================================================== 3D: ligante isolado
def ligante3d(smiles, nome="", medir=None, largura=LARGURA, altura=340, semente=7):
    """Conformação 3D (ETKDG + MMFF) de uma molécula, no estilo de ligante do livro.

    medir: lista de pares de SMARTS (o 1º átomo de cada padrão é usado), ex. [('[N+]', '[OX2]')]
    -> desenha a distância (Å) — útil para farmacóforos (N⁺···O, N⁺···N⁺).
    """
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=semente)
    AllChem.MMFFOptimizeMolecule(m)
    v = py3Dmol.view(width=largura, height=altura)
    v.addModel(Chem.MolToMolBlock(m), "mol")
    v.setStyle({}, {"stick": {"radius": 0.2, "colorscheme": COR["ligante"]},
                    "sphere": {"scale": 0.22, "colorscheme": COR["ligante"]}})
    conf = m.GetConformer()
    for a_s, b_s in medir or []:
        ma = m.GetSubstructMatches(Chem.MolFromSmarts(a_s))
        mb = m.GetSubstructMatches(Chem.MolFromSmarts(b_s))
        par = [(x[0], y[0]) for x in ma for y in reversed(mb) if x[0] != y[0]]
        if par:  # mesmo SMARTS duas vezes (ex. N⁺···N⁺) -> primeiro e último átomos distintos
            ia, ib = par[0]
            pa, pb = conf.GetAtomPosition(ia), conf.GetAtomPosition(ib)
            d = (pa - pb).Length()
            pa, pb = dict(x=pa.x, y=pa.y, z=pa.z), dict(x=pb.x, y=pb.y, z=pb.z)
            v.addCylinder({"start": pa, "end": pb, "radius": 0.05, "dashed": True,
                           "color": COR["hbond"]})
            meio = {k: (pa[k] + pb[k]) / 2 for k in "xyz"}
            v.addLabel(f"{d:.1f} Å", {"position": meio, "fontSize": 13, "fontColor": "black",
                                      "backgroundColor": "white", "backgroundOpacity": 0.8})
    v.zoomTo()
    _mostrar(v, nome, legenda=False)


# ================================================================== 3D: proteína e complexos
def _ler_pdb(caminho):
    with open(caminho) as f:
        return f.read()


def _filtrar_pdb(pdb, cadeia, aguas=False):
    """Mantém só a cadeia pedida; sem águas por padrão, o que deixa o HTML bem menor."""
    manter, seriais = [], set()
    for l in pdb.splitlines():
        if l.startswith(("ATOM", "HETATM")):
            if l[21] == cadeia and (aguas or l[17:20] not in ("HOH", "WAT", "DOD")):
                manter.append(l)
                seriais.add(l[6:11].strip())
    for l in pdb.splitlines():
        if l.startswith("CONECT"):
            campos = [l[i:i + 5].strip() for i in range(6, len(l), 5)]
            if campos and all(c in seriais for c in campos if c):
                manter.append(l)
    return "\n".join(manter) + "\nEND\n"


def _atomos(pdb, cadeia=None):
    out = []
    for l in pdb.splitlines():
        if l.startswith(("ATOM", "HETATM")):
            if cadeia and l[21] != cadeia:
                continue
            out.append(dict(rec=l[:6].strip(), nome=l[12:16].strip(), resn=l[17:20].strip(),
                            cad=l[21], resi=int(l[22:26]),
                            xyz=np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]),
                            el=(l[76:78].strip() or l[12:14].strip()[0]).upper()))
    return out


def _aneis_ligante(lig):
    """Anéis planares de 5/6 átomos do ligante (detecção geométrica, sem ordens de ligação)."""
    pos = np.array([a["xyz"] for a in lig])
    pesados = [i for i, a in enumerate(lig) if a["el"] != "H"]
    viz = {i: [j for j in pesados if j != i and np.linalg.norm(pos[i] - pos[j]) < 1.75] for i in pesados}
    aneis = set()

    def dfs(inicio, atual, caminho):
        if len(caminho) > 6:
            return
        for n in viz[atual]:
            if n == inicio and len(caminho) in (5, 6):
                aneis.add(tuple(sorted(caminho)))
            elif n not in caminho and n > inicio:
                dfs(inicio, n, caminho + [n])

    for i in pesados:
        dfs(i, i, [i])
    planos = []
    for r in aneis:
        p = pos[list(r)]
        c = p.mean(0)
        _, s, vt = np.linalg.svd(p - c)
        if s[-1] / np.sqrt(len(r)) < 0.12:  # RMS fora do plano < 0,12 Å
            planos.append((c, vt[-1]))
    return planos, viz


def _interacoes(atomos, lig_sel, cadeia):
    lig = [a for a in atomos if lig_sel(a)]
    prot = [a for a in atomos if a["rec"] == "ATOM" and a["cad"] == cadeia]
    aneis_l, viz = _aneis_ligante(lig)
    achados = []
    idx = {id(a): i for i, a in enumerate(lig)}
    # N "catiônico": N sp3 com ≥3 vizinhos pesados, fora de anel plano (amina protonável/quaternária)
    cations = [a for a in lig if a["el"] == "N" and len(viz.get(idx[id(a)], [])) >= 3
               and not any(np.linalg.norm(a["xyz"] - c) < 1.6 for c, _ in aneis_l)]
    carbox = [b for b in prot if b["resn"] in ("ASP", "GLU") and b["nome"] in ("OD1", "OD2", "OE1", "OE2")]
    # interação iônica: N catiônico···O carboxilato ≤ 4,5 Å (a de menor distância por resíduo)
    for a in cations:
        for b in carbox:
            d = np.linalg.norm(a["xyz"] - b["xyz"])
            if d <= 4.5:
                achados.append(("interação iônica", a["xyz"], b["xyz"], d, b))
    # ligação de H: N/O do ligante a ≤ 3,5 Å de N/O da proteína
    for a in lig:
        if a["el"] not in ("N", "O"):
            continue
        for b in prot:
            if b["el"] in ("N", "O"):
                d = np.linalg.norm(a["xyz"] - b["xyz"])
                if d <= 3.5 and not (a in cations and b in carbox):
                    achados.append(("ligação de H", a["xyz"], b["xyz"], d, b))
    for res_id, grupo in itertools.groupby(sorted(prot, key=lambda x: x["resi"]), key=lambda x: x["resi"]):
        grupo = list(grupo)
        resn = grupo[0]["resn"]
        if resn not in _AROM:
            continue
        anel = [a["xyz"] for a in grupo if a["nome"] in _AROM[resn]]
        if len(anel) < 5:
            continue
        cent = np.mean(anel, 0)
        for a in cations:
            d = np.linalg.norm(a["xyz"] - cent)
            if d <= 5.0:
                achados.append(("cátion–π", a["xyz"], cent, d, grupo[0]))
        for c, _ in aneis_l:
            d = np.linalg.norm(c - cent)
            if d <= 5.5:
                achados.append(("π–π", c, cent, d, grupo[0]))
    return achados


def _rotulo(a):
    return f"{_TRES.get(a['resn'], a['resn'].title())}{a['resi']}"


def complexo(arquivo_pdb, ligante, cadeia="A", raio=4.0, residuos=None, interacoes=True,
             titulo="", ocultar_resi_acima=None, superficie=False, aguas=False,
             largura=LARGURA, altura=ALTURA):
    """Complexo proteína–ligante no padrão do livro.

    ligante: código de 3 letras do HETATM (ex. 'E20').
    residuos: lista de números de resíduos a destacar; se None, usa todos a ≤ `raio` Å.
    interacoes: desenha ligações de H/pontes salinas, cátion–π e π–π detectadas
                geometricamente e imprime uma tabela-resumo.
    ocultar_resi_acima: oculta resíduos com número maior (ex. 1000 para a lisozima
                        T4 fundida em estruturas de GPCR).
    aguas: desenha as moléculas de água do arquivo como esferas, com as pontes de
           hidrogênio até o ligante e até os resíduos do sítio. Use só quando as
           águas forem relevantes para o argumento — e diga na legenda se elas foram
           modeladas e não observadas na densidade.
    """
    pdb = _filtrar_pdb(_ler_pdb(arquivo_pdb), cadeia, aguas=aguas)
    atomos = _atomos(pdb)
    lig_sel = lambda a: a["resn"] == ligante and a["cad"] == cadeia
    lig = [a for a in atomos if lig_sel(a)]
    if not lig:
        raise ValueError(f"Ligante {ligante} não encontrado na cadeia {cadeia}")
    lpos = np.array([a["xyz"] for a in lig])
    if residuos is None:
        residuos = sorted({a["resi"] for a in atomos if a["rec"] == "ATOM" and a["cad"] == cadeia
                           and np.min(np.linalg.norm(lpos - a["xyz"], axis=1)) <= raio})
    v = py3Dmol.view(width=largura, height=altura)
    v.addModel(pdb, "pdb")
    v.setStyle({}, {})  # parte do zero: nada visível
    prot = {"chain": cadeia, "hetflag": False}
    if ocultar_resi_acima:
        prot["resi"] = f"-999-{ocultar_resi_acima}"
    v.setStyle(prot, {"cartoon": {"color": COR["proteina"], "opacity": 0.85}})
    sel_res = {"chain": cadeia, "resi": residuos, "hetflag": False}
    v.addStyle({**sel_res, "not": {"atom": ["N", "C", "O"]}},
               {"stick": {"radius": 0.14, "colorscheme": COR["residuo"]}})
    v.setStyle({"resn": ligante, "chain": cadeia},
               {"stick": {"radius": 0.27, "colorscheme": COR["ligante"]}})
    if superficie:
        v.addSurface("VDW", {"opacity": 0.25, "color": "white"}, sel_res)
    # rótulos
    vistos = {}
    for a in atomos:
        if a["rec"] == "ATOM" and a["cad"] == cadeia and a["resi"] in residuos and a["nome"] == "CA":
            vistos[a["resi"]] = a
    for r, a in vistos.items():
        v.addLabel(_rotulo(a), {"position": dict(zip("xyz", map(float, a["xyz"]))), "fontSize": 11,
                                "fontColor": "#004d5a", "backgroundColor": "white",
                                "backgroundOpacity": 0.75, "borderThickness": 0})
    tabela = ""
    if interacoes:
        ach = _interacoes(atomos, lig_sel, cadeia)
        cor = {"ligação de H": COR["hbond"], "interação iônica": "#1f5fbf",
               "cátion–π": COR["cation_pi"], "π–π": COR["pi_pi"]}
        linhas, ja = [], set()
        for tipo, p1, p2, d, res in sorted(ach, key=lambda x: x[3]):
            chave = (tipo, res["resi"])
            v.addCylinder({"start": dict(zip("xyz", map(float, p1))), "end": dict(zip("xyz", map(float, p2))),
                           "radius": 0.06, "dashed": True, "color": cor[tipo], "fromCap": 1, "toCap": 1})
            if chave not in ja:
                ja.add(chave)
                linhas.append(f"<tr><td>{_rotulo(res)}</td><td>{tipo}</td><td>{d:.1f}</td></tr>")
        if linhas:
            tabela = ('<details class="mv-det"><summary>Interações detectadas (critério geométrico)</summary>'
                      '<table class="mv-tab"><thead><tr><th>Resíduo</th><th>Tipo</th><th>Distância (Å)</th>'
                      "</tr></thead><tbody>" + "".join(linhas) + "</tbody></table>"
                      '<div class="mv-nota">Critérios: N/O···N/O ≤ 3,5 Å; N⁺···O⁻ (Asp/Glu) ≤ 4,5 Å; N catiônico···centróide aromático ≤ 5,0 Å; '
                      "centróide···centróide ≤ 5,5 Å. É uma triagem didática, não substitui PLIP/LigPlot.</div></details>")
    if aguas:
        w = [a for a in atomos if a["resn"] in ("HOH", "WAT", "DOD") and a["cad"] == cadeia]
        if w:
            v.addStyle({"resn": ["HOH", "WAT", "DOD"], "chain": cadeia},
                       {"sphere": {"radius": 0.33, "color": "#1565c0"}})
            polares = [a for a in atomos if a["el"] in ("N", "O")
                       and (a["resn"] == ligante or (a["rec"] == "ATOM" and a["resi"] in residuos))]
            for ag in w:
                v.addLabel("H₂O", {"position": dict(zip("xyz", map(float, ag["xyz"]))),
                                   "fontSize": 10, "fontColor": "#1565c0", "backgroundColor": "white",
                                   "backgroundOpacity": 0.75, "borderThickness": 0})
                for p in polares:
                    d = float(np.linalg.norm(ag["xyz"] - p["xyz"]))
                    if d <= 3.4:
                        v.addCylinder({"start": dict(zip("xyz", map(float, ag["xyz"]))),
                                       "end": dict(zip("xyz", map(float, p["xyz"]))),
                                       "radius": 0.055, "dashed": True, "color": COR["hbond"],
                                       "fromCap": 1, "toCap": 1})
    v.zoomTo({"resn": ligante, "chain": cadeia})
    v.zoom(0.8)
    _mostrar(v, titulo, legenda=True, extra=tabela)


def proteina(arquivo_pdb, cadeia="A", dominios=None, destacar_hetero=None, ocultar_resi_acima=None,
             titulo="", largura=LARGURA, altura=ALTURA):
    """Visão geral de uma proteína no padrão do livro.

    dominios: lista de (nome, 'ini-fim', cor_hex) para colorir domínios com legenda;
              sem domínios, cartoon cinza-claro uniforme.
    destacar_hetero: lista de códigos HETATM (ex. ['ZN', '9EC']) mostrados como
                     esferas (íons) ou bastões laranja (ligantes).
    """
    pdb = _filtrar_pdb(_ler_pdb(arquivo_pdb), cadeia)
    v = py3Dmol.view(width=largura, height=altura)
    v.addModel(pdb, "pdb")
    v.setStyle({}, {})
    base = {"chain": cadeia, "hetflag": False}
    if ocultar_resi_acima:
        base["resi"] = f"-999-{ocultar_resi_acima}"
    v.setStyle(base, {"cartoon": {"color": COR["proteina"]}})
    itens_leg = []
    for nome, faixa, cor in dominios or []:
        v.setStyle({"chain": cadeia, "resi": faixa}, {"cartoon": {"color": cor}})
        itens_leg.append(f'<span class="mv-chip" style="background:{cor}"></span>{html.escape(nome)}')
    for het in destacar_hetero or []:
        if len(het) <= 2:
            v.setStyle({"resn": het, "chain": cadeia}, {"sphere": {"radius": 1.2, "color": "#7d7d7d"}})
        else:
            v.setStyle({"resn": het, "chain": cadeia}, {"stick": {"radius": 0.3, "colorscheme": COR["ligante"]}})
    v.zoomTo(base)
    extra = f'<div class="mv-legenda">{" &nbsp; ".join(itens_leg)}</div>' if itens_leg else ""
    _mostrar(v, titulo, legenda=False, extra=extra)


# ================================================================== saída
_LEGENDA_3D = (
    '<div class="mv-legenda">'
    '<span class="mv-chip" style="background:#ff8c00"></span>ligante &nbsp; '
    '<span class="mv-chip" style="background:#00c8c8"></span>resíduos do sítio &nbsp; '
    f'<span class="mv-traco" style="border-color:{COR["hbond"]}"></span>ligação de H &nbsp; '
    '<span class="mv-traco" style="border-color:#1f5fbf"></span>interação iônica &nbsp; '
    f'<span class="mv-traco" style="border-color:{COR["cation_pi"]}"></span>cátion–π &nbsp; '
    f'<span class="mv-traco" style="border-color:{COR["pi_pi"]}"></span>π–π'
    "</div>")


def _mostrar(v, titulo="", legenda=True, extra=""):
    uid = "mv" + uuid.uuid4().hex[:8]
    corpo = v._make_html()
    topo = f'<div class="mv-titulo">{html.escape(titulo)}</div>' if titulo else ""
    dica = '<div class="mv-dica">🖱️ arraste = girar · roda = zoom · Ctrl+arraste = transladar</div>'
    display(HTML(f'<div class="mv-3d" id="{uid}">{topo}{corpo}{dica}'
                 f'{_LEGENDA_3D if legenda else ""}{extra}</div>'))


# ================================================================== ferramenta: matriz SAR
def matriz_sar(eixos, celulas, referencia=None, largura=300, altura=220):
    """Widget de SAR com interruptores (um por modificação estrutural).

    eixos: lista de rótulos, ex. ['β-metil (escudo estérico)', 'carbamato (NH₂ no lugar de CH₃)']
    celulas: dict chave -> dict(nome, smiles, texto, barras=[(rótulo, 0–100), ...]);
             a chave é a sequência de 0/1 dos interruptores, ex. '00', '10', '01', '11'.
    referencia: SMILES; átomos que diferem dela ficam destacados em verde.
    O widget é desenhado no navegador por assets/interativos.js.
    """
    import json
    ref = Chem.MolFromSmiles(referencia) if referencia else None
    if ref is not None:
        _coords2d(ref)
    cfg = {"eixos": [{"rotulo": r} for r in eixos], "celulas": {}}
    for chave, c in celulas.items():
        m = Chem.MolFromSmiles(c["smiles"])
        atoms, cores = [], {}
        if ref is not None:
            mcs = rdFMCS.FindMCS([ref, m], timeout=5)
            core = Chem.MolFromSmarts(mcs.smartsString)
            try:
                _pos_mcs(m, ref, core)
            except Exception:
                _coords2d(m)
            comum = set(m.GetSubstructMatch(core))
            atoms = [a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in comum]
            cores = {a: DESTAQUE["novo"] for a in atoms}
        else:
            _coords2d(m)
        cfg["celulas"][chave] = {"nome": c["nome"], "texto": c["texto"], "barras": c.get("barras", []),
                                 "svg": _svg(m, "", atoms=atoms, cores=cores, w=largura, h=altura)}
    dados = html.escape(json.dumps(cfg, ensure_ascii=False), quote=True)
    display(HTML(f'<div class="matriz" data-config="{dados}"></div>'))


def calc_ionizacao(farmacos):
    """Calculadora interativa fração neutra × pH. farmacos: lista de (nome, pKa ou None)."""
    import json
    dados = html.escape(json.dumps([{"nome": n, "pka": p} for n, p in farmacos], ensure_ascii=False), quote=True)
    display(HTML(f'<div class="calc-ion" data-farmacos="{dados}"></div>'))


# ================================================================== 3D -> plano
_RES_COR = {"interação iônica": "#1f5fbf", "ligação de H": "#c99700",
            "cátion–π": "#2e7d32", "π–π": "#c2185b", "contato hidrofóbico": "#8a8a8a"}


def _achata(m):
    """Cópia do grafo sem ordens de ligação, cargas ou H implícitos — só para casar átomos."""
    q = Chem.RWMol(m)
    for b in q.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in q.GetAtoms():
        a.SetFormalCharge(0)
        a.SetIsAromatic(False)
        a.SetNumExplicitHs(0)
        a.SetNoImplicit(True)
    out = q.GetMol()
    Chem.SanitizeMol(out, Chem.SanitizeFlags.SANITIZE_SYMMRINGS | Chem.SanitizeFlags.SANITIZE_ADJUSTHS,
                     catchErrors=True)
    return out


def _mol_do_pdb(pdb, ligante, cadeia, smiles):
    """Ligante do PDB como molécula RDKit limpa, com as coordenadas cristalográficas.

    O PDB não traz ordens de ligação nem cargas. Em vez de adivinhá-las, casamos o
    grafo do HETATM com um template SMILES e transferimos as coordenadas para ele:
    o desenho sai correto (aromáticos, N⁺) e a geometria continua sendo a do cristal.
    """
    blk = "\n".join(l for l in pdb.splitlines()
                     if l.startswith("HETATM") and l[17:20] == ligante and l[21] == cadeia
                     and (l[76:78].strip() or l[12:16].strip()[:1]) != "H")
    bruto = Chem.MolFromPDBBlock(blk, proximityBonding=True, removeHs=True, sanitize=False)
    if bruto is None or bruto.GetNumAtoms() == 0:
        raise ValueError(f"não consegui ler o ligante {ligante} na cadeia {cadeia}")
    pos = bruto.GetConformer().GetPositions()
    if not smiles:
        for a in bruto.GetAtoms():
            if a.GetSymbol() == "N" and a.GetDegree() == 4:
                a.SetFormalCharge(1)
        Chem.SanitizeMol(bruto, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
                         catchErrors=True)
        return bruto
    tpl = Chem.MolFromSmiles(smiles)
    if tpl.GetNumAtoms() != bruto.GetNumAtoms():
        raise ValueError(f"o template tem {tpl.GetNumAtoms()} átomos pesados e o ligante "
                         f"{ligante} tem {bruto.GetNumAtoms()}")
    casa = _achata(tpl).GetSubstructMatch(_achata(bruto))
    if not casa:
        raise ValueError(f"o template não casa com o ligante {ligante} ({smiles})")
    conf = Chem.Conformer(tpl.GetNumAtoms())
    for i_bruto, i_tpl in enumerate(casa):
        conf.SetAtomPosition(i_tpl, [float(c) for c in pos[i_bruto]])
    mol = Chem.Mol(tpl)
    mol.RemoveAllConformers()
    mol.AddConformer(conf, assignId=True)
    return mol


def _projecao(p3d, p2d):
    """Melhor transformação afim 3D -> 2D (mínimos quadrados) a partir dos átomos do ligante.

    É isto que 'achata' a pose cristalográfica no plano do papel preservando a
    vizinhança: cada resíduo cai perto de onde realmente está em torno do ligante.
    """
    X = np.hstack([p3d, np.ones((len(p3d), 1))])
    M, *_ = np.linalg.lstsq(X, p2d, rcond=None)
    return lambda v: np.hstack([np.asarray(v), 1.0]) @ M


def mapa2d(arquivo_pdb, ligante, smiles=None, cadeia="A", raio=4.2, hidrofobicos=True,
           titulo="", largura=760, altura=540, afastamento=1.9):
    """Diagrama de interação 2D gerado **a partir da estrutura cristalográfica** (não desenhado à mão).

    Faz o que um esquema de livro faz, mas com os resíduos e as distâncias reais do PDB:
    projeta a pose 3D no plano por mínimos quadrados, desenha o ligante com o traço
    padrão do livro e coloca cada resíduo em volta, na direção em que ele realmente está.

    smiles: template para recuperar as ordens de ligação (o PDB não as traz). Sem ele,
            o ligante sai só como esqueleto.
    hidrofobicos: também mostra, em cinza, resíduos apolares em contato (sem linha tracejada).
    """
    pdb = _ler_pdb(arquivo_pdb)
    atomos = _atomos(pdb)
    mol = _mol_do_pdb(pdb, ligante, cadeia, smiles)
    conf = mol.GetConformer()
    p3d = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])

    plano = Chem.Mol(mol)
    plano.RemoveAllConformers()
    _coords2d(plano)
    c2 = plano.GetConformer()
    p2d = np.array([[c2.GetAtomPosition(i).x, c2.GetAtomPosition(i).y] for i in range(plano.GetNumAtoms())])
    proj = _projecao(p3d, p2d)

    # --- interações, agrupadas por resíduo ---
    lig_sel = lambda a: a["resn"] == ligante and a["cad"] == cadeia
    achados = _interacoes(atomos, lig_sel, cadeia)
    # por resíduo fica a interação mais específica (iônica > cátion–π > π–π > lig. de H)
    prior = {"interação iônica": 0, "cátion–π": 1, "π–π": 2, "ligação de H": 3}
    porres = {}
    for tipo, pl, pr, d, res in achados:
        ch = (res["resi"], res["resn"])
        chave = (prior[tipo], d)
        if ch not in porres or chave < porres[ch]["ordem"]:
            porres[ch] = {"tipo": tipo, "d": d, "pl": np.array(pl), "pr": np.array(pr),
                          "res": res, "ordem": chave}

    # --- contatos hidrofóbicos (apolares a <= raio, sem interação polar registrada) ---
    if hidrofobicos:
        apolar = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "TYR", "CYS", "GLY"}
        for l in atomos:
            if l["rec"] != "ATOM" or l["cad"] != cadeia or l["resn"] not in apolar or l["el"] != "C":
                continue
            ch = (l["resi"], l["resn"])
            if ch in porres:
                continue
            dd = np.linalg.norm(p3d - l["xyz"], axis=1)
            if dd.min() <= raio:
                i = int(dd.argmin())
                porres[ch] = {"tipo": "contato hidrofóbico", "d": float(dd.min()),
                              "pl": p3d[i], "pr": l["xyz"], "res": l, "ordem": (9, 0.0)}

    # --- posiciona os rótulos no plano ---
    centro = p2d.mean(0)
    raio_lig = max(np.linalg.norm(p2d - centro, axis=1).max(), 1.0)
    rotulos = []
    for (resi, resn), info in sorted(porres.items()):
        alvo = proj(info["pr"])
        v = alvo - centro
        n = np.linalg.norm(v) or 1.0
        pos = centro + v / n * min(max(np.linalg.norm(v), raio_lig * afastamento), raio_lig * 2.4)
        rotulos.append({"pos": pos, "ancora": proj(info["pl"]), **info,
                        "texto": _rotulo(info["res"])})
    for _ in range(400):  # relaxamento: afasta rótulos que se sobrepõem
        for i, a in enumerate(rotulos):
            for b in rotulos[i + 1:]:
                dv = a["pos"] - b["pos"]
                # as caixas são largas e baixas: a repulsão também precisa ser
                esc = np.array([3.4, 1.25])
                dist = np.linalg.norm(dv / esc) or 1e-6
                if dist < 1.0:
                    emp = (dv / esc) / dist * (1.0 - dist) / 2 * esc
                    a["pos"] = a["pos"] + emp
                    b["pos"] = b["pos"] - emp
            v = a["pos"] - centro
            n = np.linalg.norm(v) or 1.0
            a["pos"] = centro + v / n * min(max(n, raio_lig * 1.45), raio_lig * 2.6)

    # --- desenha ---
    todos = np.vstack([p2d] + [r["pos"] for r in rotulos])
    mn, mx = todos.min(0) - 0.9, todos.max(0) + 0.9
    dx, dy = np.maximum(mx - mn, 1e-6)
    altura = int(min(max(largura * dy / dx, 260), altura))  # evita faixas vazias
    d = rdMolDraw2D.MolDraw2DSVG(largura, altura)
    _opcoes(d)
    rdMolDraw2D.PrepareMolForDrawing(plano)
    d.SetScale(largura, altura, Point2D(*mn), Point2D(*mx), plano)
    rdMolDraw2D.PrepareAndDrawMolecule(d, plano)
    d.FinishDrawing()
    svg = d.GetDrawingText().replace("<?xml version='1.0' encoding='iso-8859-1'?>", "")

    partes, usados = [], set()
    for r in rotulos:
        pr = d.GetDrawCoords(Point2D(*r["pos"]))
        pa = d.GetDrawCoords(Point2D(*r["ancora"]))
        cor = _RES_COR[r["tipo"]]
        larg = 8.0 * len(r["texto"]) + 14
        if r["tipo"] != "contato hidrofóbico":
            partes.append(f'<line x1="{pa.x:.1f}" y1="{pa.y:.1f}" x2="{pr.x:.1f}" y2="{pr.y:.1f}" '
                          f'stroke="{cor}" stroke-width="2" stroke-dasharray="5,4"/>')
            meio_x, meio_y = (pa.x + pr.x) / 2, (pa.y + pr.y) / 2
            partes.append(f'<text x="{meio_x:.1f}" y="{meio_y - 3:.1f}" font-size="11" fill="{cor}" '
                          f'text-anchor="middle" style="paint-order:stroke;stroke:#fff;stroke-width:3px">'
                          f'{r["d"]:.1f} Å</text>')
        else:
            partes.append(f'<line x1="{pa.x:.1f}" y1="{pa.y:.1f}" x2="{pr.x:.1f}" y2="{pr.y:.1f}" '
                          f'stroke="{cor}" stroke-width="1.5" stroke-dasharray="1.5,3" opacity="0.8"/>')
        partes.append(f'<rect x="{pr.x - larg / 2:.1f}" y="{pr.y - 11:.1f}" width="{larg:.1f}" height="22" '
                      f'rx="11" fill="#fff" stroke="{cor}" stroke-width="1.6"/>')
        partes.append(f'<text x="{pr.x:.1f}" y="{pr.y + 4:.1f}" font-size="12.5" fill="{cor}" '
                      f'text-anchor="middle" font-weight="600">{html.escape(r["texto"])}</text>')
        usados.add(r["tipo"])

    svg = svg.replace("</svg>", "".join(partes) + "</svg>")
    leg = " &nbsp; ".join(f'<span class="mv-traco" style="border-color:{_RES_COR[t]}"></span>{t}'
                          for t in _RES_COR if t in usados)
    topo = f'<div class="mv-titulo">{html.escape(titulo)}</div>' if titulo else ""
    display(HTML(f'<div class="mv-2d mv-mapa">{topo}{svg}<div class="mv-legenda">{leg}</div>'
                 f'<div class="mv-nota">Diagrama gerado automaticamente a partir de {html.escape(arquivo_pdb.split("/")[-1])}: '
                 "a pose cristalográfica foi projetada no plano por mínimos quadrados; distâncias são as reais.</div></div>"))


# ================================================================== widgets de conteúdo
def _widget(classe, cfg, extra=""):
    import json
    dados = html.escape(json.dumps(cfg, ensure_ascii=False), quote=True)
    display(HTML(f'<div class="{classe}" data-config="{dados}">{extra}</div>'))


def explorador_subtipos(itens):
    """Explorador de subtipos de receptor: subtipo -> via -> órgão -> fármaco -> efeito adverso.

    itens: lista de dicts com nome, cor, cadeia (lista de etapas), onde, efeito, farmacos, adverso.
    """
    _widget("subtipos", {"itens": itens})


def _embutir_img(caminho, largura_max=1000, qualidade=82):
    """Devolve a imagem como data URI, para que ela viaje dentro do HTML.

    O widget de mecanismo monta as <img> por JavaScript, depois do render: o
    `embed-resources` do Quarto não as alcança, e a página publicada sem a
    pasta `img/` ao lado mostrava imagem quebrada. Aqui elas entram no próprio
    arquivo, o que também mantém a página funcionando offline.
    """
    import base64
    import os
    if not caminho or caminho.startswith(("data:", "http://", "https://")):
        return caminho
    if not os.path.exists(caminho):
        return caminho
    ext = os.path.splitext(caminho)[1].lower()
    if ext == ".svg":
        dados = open(caminho, "rb").read()
        return "data:image/svg+xml;base64," + base64.b64encode(dados).decode()
    try:
        from PIL import Image
        import io
        im = Image.open(caminho)
        # fundo branco sob a transparência: convert("RGB") direto deixava o
        # fundo transparente preto (os esquemas exportados do ChemDraw).
        rgba = im.convert("RGBA")
        fundo = Image.new("RGBA", rgba.size, "white")
        fundo.alpha_composite(rgba)
        im = fundo.convert("RGB")
        traco = ext == ".png"   # esquema de traço: PNG indexado fica menor e nítido
        if max(im.size) > largura_max:
            escala = largura_max / max(im.size)
            im = im.resize((round(im.width * escala), round(im.height * escala)),
                           Image.LANCZOS)
        buf = io.BytesIO()
        if traco:
            im.quantize(256, method=Image.Quantize.MEDIANCUT).save(buf, "PNG", optimize=True)
            mime = "image/png"
        else:
            im.save(buf, "JPEG", quality=qualidade, optimize=True)
            mime = "image/jpeg"
        dados = buf.getvalue()
    except Exception:
        dados = open(caminho, "rb").read()
        mime = {".png": "image/png", ".gif": "image/gif",
                ".webp": "image/webp"}.get(ext, "image/jpeg")
    return f"data:{mime};base64," + base64.b64encode(dados).decode()


def mecanismo(passos):
    """Mecanismo em passo a passo navegável. passos: lista de dicts rotulo, img, texto, eletrons."""
    passos = [dict(p, img=_embutir_img(p.get("img", ""))) for p in passos]
    _widget("mecanismo", {"passos": passos})


def sinapse(etapas, svg):
    """Esquema de sinapse clicável: cada elemento do SVG com data-etapa abre um texto."""
    _widget("sinapse", {"etapas": etapas}, extra=svg + '<div class="sin-info"></div>')


def sitio3d(arquivo_pdb, regioes, cadeia="A", ligante=None, superficie=True, titulo="",
            largura=LARGURA, altura=460):
    """Mapa 3D de um sítio ativo por regiões funcionais, com legenda.

    regioes: lista de (nome, cor, [números de resíduo]) — ex. sítio periférico, sítio
             aniônico catalítico, tríade, bolsão acila. Cada resíduo entra em bastões,
             com rótulo, e a legenda explica a função de cada região.
    ligante: código HETATM a mostrar em laranja (opcional), usado também para centralizar.
    superficie: cobre os resíduos das regiões com uma superfície translúcida — é o que
                deixa a 'garganta' visível como um desfiladeiro.
    """
    pdb = _filtrar_pdb(_ler_pdb(arquivo_pdb), cadeia)
    atomos = _atomos(pdb)
    v = py3Dmol.view(width=largura, height=altura)
    v.addModel(pdb, "pdb")
    v.setStyle({}, {})
    v.setStyle({"chain": cadeia, "hetflag": False},
               {"cartoon": {"color": COR["proteina"], "opacity": 0.55}})
    todos = []
    for nome, cor, resis in regioes:
        sel = {"chain": cadeia, "resi": resis, "hetflag": False}
        v.addStyle(sel, {"stick": {"radius": 0.17, "colorscheme": {"prop": "elem", "map": {"C": cor}}}})
        if superficie:
            v.addSurface("VDW", {"opacity": 0.4, "color": cor}, sel)
        todos += list(resis)
        for a in atomos:
            if a["rec"] == "ATOM" and a["cad"] == cadeia and a["resi"] in resis and a["nome"] == "CA":
                v.addLabel(_rotulo(a), {"position": dict(zip("xyz", map(float, a["xyz"]))),
                                        "fontSize": 11, "fontColor": cor, "backgroundColor": "white",
                                        "backgroundOpacity": 0.85, "borderThickness": 0})
    if ligante:
        v.setStyle({"resn": ligante, "chain": cadeia},
                   {"stick": {"radius": 0.25, "colorscheme": COR["ligante"]}})
        v.zoomTo({"resn": ligante, "chain": cadeia})
    else:
        v.zoomTo({"chain": cadeia, "resi": todos})
    v.zoom(0.62)
    leg = " &nbsp; ".join(f'<span class="mv-chip" style="background:{c}"></span>{html.escape(n)}'
                          for n, c, _ in regioes)
    _mostrar(v, titulo, legenda=False, extra=f'<div class="mv-legenda">{leg}</div>')


def _enf(texto):
    """Escapa o texto e converte a marcação leve do markdown usada nos painéis:
    **negrito**, *itálico*, ~subscrito~, ^sobrescrito^ e [texto](#ancora).

    Só links internos (começados por #) são aceitos — é o que o capítulo usa
    para mandar o leitor de volta à seção onde o assunto foi visto."""
    s = html.escape(str(texto))
    s = re.sub(r"\[([^\]\n]+?)\]\(#([A-Za-z0-9_:.-]+)\)",
               r'<a class="mv-volta" href="#\2">\1</a>', s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"(?<!\*)\*([^*\n]+?)\*(?!\*)", r"<i>\1</i>", s)
    s = re.sub(r"~([^~\s]{1,12})~", r"<sub>\1</sub>", s)
    s = re.sub(r"\^([^\^\s]{1,12})\^", r"<sup>\1</sup>", s)
    return s


def rea(itens, referencia=None, papeis=None, por_linha=None, largura=300, altura=250,
        rotulo_muda="muda", rotulo_efeito="efeito"):
    """Painel de relação estrutura–atividade: a série desenhada + o que cada
    modificação faz.

    itens: lista de dicts com as chaves
        nome    (str)  — nome do fármaco
        smiles  (str)
        muda    (str, opcional) — a modificação em relação à referência/ao anterior
        efeito  (str, opcional) — a consequência farmacológica
        adverso (str, opcional) — a consequência indesejada
    referencia: SMILES do protótipo. Quando dado, as moléculas saem na mesma
      orientação do núcleo comum e os átomos novos ficam em verde.
    papeis: como em serie2d, para séries heterogêneas demais para alinhar.
    """
    norm = []
    for it in itens:
        if isinstance(it, dict):
            norm.append(it)
        else:  # (nome, smiles, muda, efeito)
            d = dict(zip(("nome", "smiles", "muda", "efeito", "adverso"), it))
            norm.append(d)

    mols = [Chem.MolFromSmiles(d["smiles"]) for d in norm]
    ref = Chem.MolFromSmiles(referencia) if referencia else None
    if ref is not None:
        _coords2d(ref)

    cels, alinhou = [], False
    for d, m in zip(norm, mols):
        atoms, cores, core = [], {}, None
        if ref is not None:
            mcs = rdFMCS.FindMCS([ref, m], ringMatchesRingOnly=True, completeRingsOnly=True,
                                 timeout=5)
            if mcs.numAtoms >= max(4, 0.5 * ref.GetNumAtoms()):
                core = Chem.MolFromSmarts(mcs.smartsString)
        if core is not None and m.HasSubstructMatch(core) and ref.HasSubstructMatch(core):
            try:
                _pos_mcs(m, ref, core)
                alinhou = True
                comum = set(m.GetSubstructMatch(core))
                atoms = [a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in comum]
                cores = {a: DESTAQUE["novo"] for a in atoms}
            except Exception:
                _coords2d(m)
        else:
            _coords2d(m)
        if papeis:
            atoms, cores = _papeis(m, papeis)

        linhas = ""
        if d.get("muda"):
            linhas += (f'<div class="rea-muda"><b>{html.escape(rotulo_muda)}:</b> '
                       f'{_enf(d["muda"])}</div>')
        if d.get("efeito"):
            linhas += (f'<div class="rea-efeito"><b>{html.escape(rotulo_efeito)}:</b> '
                       f'{_enf(d["efeito"])}</div>')
        if d.get("adverso"):
            linhas += f'<div class="rea-adverso">⚠️ {_enf(d["adverso"])}</div>'
        cels.append(f'<div class="rea-cel">'
                    + _svg(m, d["nome"], atoms=atoms, cores=cores, w=largura, h=altura)
                    + f'<div class="rea-txt">{linhas}</div></div>')

    leg = _legenda_papeis(list(papeis)) if papeis else (_legenda_papeis(["novo"]) if alinhou else "")
    por_linha = por_linha or min(4, max(1, len(norm)))
    display(HTML(f'<div class="rea" style="grid-template-columns:repeat({por_linha},1fr)">'
                 + "".join(cels) + f"</div>{leg}"))


def rea_tabela(linhas, cabecalho=("Mudança estrutural", "Consequência farmacológica",
                                  "Consequência clínica")):
    """Tabela compacta de REA, para fechar uma classe sem redesenhar as estruturas."""
    th = "".join(f"<th>{html.escape(c)}</th>" for c in cabecalho)
    tr = "".join("<tr>" + "".join(f"<td>{_enf(c)}</td>" for c in li) + "</tr>"
                 for li in linhas)
    display(HTML(f'<table class="rea-tab"><thead><tr>{th}</tr></thead><tbody>{tr}</tbody></table>'))


def escala_log(itens, titulo="", unidade="× a potência da morfina", base_rotulo="morfina = 1"):
    """Régua logarítmica de potência relativa.

    itens: lista de (nome, valor, nota). O valor é a potência relativa (morfina = 1).
    Desenha barras proporcionais a log10(valor), que é a única forma honesta de pôr
    morfina (1) e carfentanila (10 000) na mesma figura.
    """
    import math
    vals = [v for _, v, _ in itens]
    lo = math.log10(min(min(vals), 1.0))
    hi = math.log10(max(vals))
    span = (hi - lo) or 1.0
    linhas = []
    for nome, v, nota in itens:
        frac = (math.log10(v) - lo) / span
        larg = max(2.0, frac * 100)
        rot = (f"{v:g}" if v >= 1 else f"{v:g}") + "×"
        linhas.append(
            f'<div class="esc-linha"><div class="esc-nome">{html.escape(nome)}</div>'
            f'<div class="esc-barra"><i style="width:{larg:.1f}%"></i>'
            f'<b class="{"dentro" if larg > 72 else ""}">{rot}</b></div>'
            f'<div class="esc-nota">{_enf(nota)}</div></div>')
    marcas = "".join(f'<span>10<sup>{e}</sup></span>' for e in range(int(lo), int(hi) + 1))
    eixo = (f'<div class="esc-linha"><div></div>'
            f'<div class="esc-eixo">{marcas}</div><div></div></div>')
    display(HTML(
        f'<div class="molviz escala">'
        + (f'<div class="mv-nome">{html.escape(titulo)}</div>' if titulo else "")
        + "".join(linhas)
        + eixo
        + f'<div class="mv-rodape">Escala logarítmica · {html.escape(base_rotulo)} · '
        f'{html.escape(unidade)}. Potências equianalgésicas são aproximadas e variam com a via, '
        f'a espécie e o modelo de dor.</div></div>'))
