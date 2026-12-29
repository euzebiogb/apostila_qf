"""Banco de estruturas do capítulo 1 (colinérgicos).

Cada entrada foi conferida contra a fórmula molecular e a massa molar da
literatura — `python farmacos.py` repete a conferência e lista divergências.
Formas ionizadas (amônios quaternários, piridínios) estão como o cátion, que é
a espécie que existe em pH fisiológico e a que entra nos cálculos do RDKit.
"""
from __future__ import annotations

# nome de exibição: (SMILES, fórmula esperada, massa molar esperada)
FARMACOS: dict[str, tuple[str, str, float]] = {
    # --- agonistas: a acetilcolina e seus análogos diretos
    "acetilcolina":   ("CC(=O)OCC[N+](C)(C)C", "C7H16NO2+", 146.21),
    "metacolina":     ("CC(=O)OC(C)C[N+](C)(C)C", "C8H18NO2+", 160.23),
    "carbacol":       ("NC(=O)OCC[N+](C)(C)C", "C6H15N2O2+", 147.20),
    "betanecol":      ("NC(=O)OC(C)C[N+](C)(C)C", "C7H17N2O2+", 161.22),
    # --- agonistas naturais e não quaternários
    "muscarina":      ("C[C@@H]1O[C@@H](C[N+](C)(C)C)C[C@@H]1O", "C9H20NO2+", 174.26),
    "pilocarpina":    ("CC[C@H]1[C@@H](Cc2cncn2C)COC1=O", "C11H16N2O2", 208.26),
    "cevimelina":     ("CC1OC2(CS1)C[NH+]1CCC2CC1", "C10H18NOS+", 200.32),
    # --- nicotínicos
    "nicotina":       ("CN1CCC[C@H]1c1cccnc1", "C10H14N2", 162.24),
    "citisina":       ("O=c1cccc2n1C[C@@H]1CNC[C@H]2C1", "C11H14N2O", 190.24),
    "vareniclina":    ("C1[C@@H]2CNC[C@H]1c1cc3nccnc3cc12", "C13H13N3", 211.27),
    # --- inibidores da AChE: carbamatos e congêneres
    "neostigmina":    ("CN(C)C(=O)Oc1cccc(c1)[N+](C)(C)C", "C12H19N2O2+", 223.29),
    "piridostigmina": ("CN(C)C(=O)Oc1ccc[n+](C)c1", "C9H13N2O2+", 181.21),
    "fisostigmina":   ("CNC(=O)Oc1ccc2c(c1)[C@@]1(C)CCN(C)[C@@H]1N2C", "C15H21N3O2", 275.35),
    "rivastigmina":   ("CCN(C)C(=O)Oc1cccc(c1)[C@H](C)N(C)C", "C14H22N2O2", 250.34),
    "edrofônio":      ("CC[N+](C)(C)c1cccc(O)c1", "C10H16NO+", 166.24),
    "tacrina":        ("Nc1c2CCCCc2nc2ccccc12", "C13H14N2", 198.27),
    "donepezila":     ("COc1cc2CC(CC3CCN(Cc4ccccc4)CC3)C(=O)c2cc1OC", "C24H29NO3", 379.50),
    "galantamina":    ("CN1CC[C@]23C=C[C@H](O)C[C@H]2Oc2c(OC)ccc(c23)C1", "C17H21NO3", 287.36),
    # --- organofosforados e o antídoto
    "paration":       ("CCOP(=S)(OCC)Oc1ccc(cc1)[N+](=O)[O-]", "C10H14NO5PS", 291.26),
    "paraoxon":       ("CCOP(=O)(OCC)Oc1ccc(cc1)[N+](=O)[O-]", "C10H14NO6P", 275.19),
    "malation":       ("CCOC(=O)CC(SP(=S)(OC)OC)C(=O)OCC", "C10H19O6PS2", 330.36),
    "soman":          ("CP(=O)(F)OC(C)C(C)(C)C", "C7H16FO2P", 182.19),
    "pralidoxima":    ("C[n+]1ccccc1/C=N/O", "C7H9N2O+", 137.16),
    # --- antagonistas muscarínicos
    "atropina":       ("CN1C2CCC1CC(C2)OC(=O)C(CO)c1ccccc1", "C17H23NO3", 289.37),
    "escopolamina":   ("CN1[C@@H]2C[C@H](C[C@@H]1[C@@H]1O[C@@H]21)OC(=O)[C@H](CO)c1ccccc1",
                       "C17H21NO4", 303.35),
    "homatropina":    ("CN1C2CCC1CC(C2)OC(=O)C(O)c1ccccc1", "C16H21NO3", 275.34),
    "ipratrópio":     ("CC(C)[N+]1(C)C2CCC1CC(C2)OC(=O)C(CO)c1ccccc1", "C20H30NO3+", 332.46),
    "tiotrópio":      ("C[N+]1(C)C2CC(CC1C1OC21)OC(=O)C(O)(c1cccs1)c1cccs1",
                       "C19H22NO4S2+", 392.51),
    "oxibutinina":    ("CCN(CC)CC#CCOC(=O)C(O)(C1CCCCC1)c1ccccc1", "C22H31NO3", 357.49),
    "tróspio":        ("OC(c1ccccc1)(c1ccccc1)C(=O)OC1CC2CCC(C1)[N+]23CCCC3",
                       "C25H30NO3+", 392.51),
    "darifenacina":   ("NC(=O)C(c1ccccc1)(c1ccccc1)C1CCN(CCc2ccc3OCCc3c2)C1",
                       "C28H30N2O2", 426.56),
    "xanomelina":     ("CCCCCCOc1nsnc1C1=CCCN(C)C1", "C14H23N3OS", 281.42),
    # --- bloqueadores neuromusculares
    "decametônio":    ("C[N+](C)(C)CCCCCCCCCC[N+](C)(C)C", "C16H38N2+2", 258.49),
    "suxametônio":    ("C[N+](C)(C)CCOC(=O)CCC(=O)OCC[N+](C)(C)C", "C14H30N2O4+2", 290.40),
    "pancurônio":     ("CC(=O)O[C@H]1C[C@H]2CC[C@@H]3[C@@H](CC[C@]4(C)[C@H]3C[C@H]"
                       "([N+]3(C)CCCCC3)[C@@H]4OC(C)=O)[C@]2(C)C[C@@H]1[N+]1(C)CCCCC1",
                       "C35H60N2O4+2", 572.87),
    "vecurônio":      ("CC(=O)O[C@H]1C[C@H]2CC[C@@H]3[C@@H](CC[C@]4(C)[C@H]3C[C@H]"
                       "(N3CCCCC3)[C@@H]4OC(C)=O)[C@]2(C)C[C@@H]1[N+]1(C)CCCCC1",
                       "C34H57N2O4+", 557.84),
    "rocurônio":      ("O[C@H]1C[C@H]2CC[C@@H]3[C@@H](CC[C@]4(C)[C@H]3C[C@H](N3CCOCC3)"
                       "[C@@H]4OC(C)=O)[C@]2(C)C[C@@H]1[N+]1(CC=C)CCCC1",
                       "C32H53N2O4+", 529.78),
    "atracúrio":      ("COc1cc2c(cc1OC)[C@@H](Cc1ccc(OC)c(OC)c1)[N+](C)(CCC(=O)OCCCCCOC(=O)"
                       "CC[N+]1(C)[C@H](Cc3ccc(OC)c(OC)c3)c3cc(OC)c(OC)cc3CC1)CC2",
                       "C53H72N2O12+2", 929.16),
    # --- acréscimos da versão no padrão do cap. 11 (SMILES de ChEMBL quando indicado)
    "colina":         ("C[N+](C)(C)CCO", "C5H14NO+", 104.17),
    "nicotina (protonada)": ("C[NH+]1CCC[C@H]1c1cccnc1", "C10H15N2+", 163.24),
    "hemicolínio-3":  ("C[N+]1(C)CCOC(O)(c2ccc(-c3ccc(C4(O)C[N+](C)(C)CCO4)cc3)cc2)C1", "C24H34N2O4+2", 414.55),
    "vesamicol":      ("OC1CCCCC1N1CCC(c2ccccc2)CC1", "C17H25NO", 259.39),
    "iperoxo":        ("C[N+](C)(C)CC#CCOC1=NOCC1", "C10H17N2O2+", 197.26),
    "ecotiofato":     ("CCOP(=O)(OCC)SCC[N+](C)(C)C", "C9H23NO3PS+", 256.32),
    "malaoxon":       ("CCOC(=O)CC(SP(=O)(OC)OC)C(=O)OCC", "C10H19O7PS", 314.29),
    "sarin":          ("CC(C)OP(C)(=O)F", "C4H10FO2P", 140.09),
    "clorpirifós":    ("CCOP(=S)(OCC)Oc1nc(Cl)c(Cl)cc1Cl", "C9H11Cl3NO3PS", 350.59),
    "aldicarbe":      ("CC(C)(SC)/C=N/OC(=O)NC", "C7H14N2O2S", 190.26),
    "butilescopolamina": ("CCCC[N+]1(C)[C@@H]2C[C@H](C[C@@H]1[C@@H]1O[C@@H]21)OC(=O)[C@H](CO)c1ccccc1", "C21H30NO4+", 360.47),
    "glicopirrônio":  ("C[N+]1(C)CCC(OC(=O)C(O)(c2ccccc2)C2CCCC2)C1", "C19H28NO3+", 318.44),   # ChEMBL1201335
    "tropicamida":    ("CCN(Cc1ccncc1)C(=O)C(CO)c1ccccc1", "C17H20N2O2", 284.36),            # ChEMBL1200604
    "ciclopentolato": ("CN(C)CCOC(=O)C(c1ccccc1)C1(O)CCCC1", "C17H25NO3", 291.39),           # ChEMBL1201338
    "solifenacina":   ("O=C(O[C@H]1CN2CCC1CC2)N1CCc2ccccc2[C@@H]1c1ccccc1", "C23H26N2O2", 362.47),  # ChEMBL1734
    "pirenzepina":    ("CN1CCN(CC(=O)N2c3ccccc3C(=O)Nc3cccnc32)CC1", "C19H21N5O2", 351.41),   # ChEMBL9967
    "hexametônio":    ("C[N+](C)(C)CCCCCC[N+](C)(C)C", "C12H30N2+2", 202.38),
    "laudanosina":    ("COc1ccc(C[C@@H]2c3cc(OC)c(OC)cc3CCN2C)cc1OC", "C21H27NO4", 357.45),
    "mivacúrio":      ("COc1cc2c(cc1OC)[C@@H](Cc1cc(OC)c(OC)c(OC)c1)[N+](C)(CCCOC(=O)CC/C=C/CCC(=O)OCCC[N+]1(C)CCc3cc(OC)c(OC)cc3[C@H]1Cc1cc(OC)c(OC)c(OC)c1)CC2", "C58H80N2O14+2", 1029.28),
}

SMILES: dict[str, str] = {n: v[0] for n, v in FARMACOS.items()}


def s(*nomes: str) -> list[tuple[str, str]]:
    """[(nome, SMILES)] na ordem pedida — pronto para serie2d/rea."""
    return [(n, SMILES[n]) for n in nomes]


def conferir() -> list[str]:
    """Refaz a conferência de fórmula e massa; devolve as divergências."""
    from rdkit import Chem
    from rdkit.Chem import Descriptors
    from rdkit.Chem import rdMolDescriptors as R

    erros = []
    for nome, (smi, formula, massa) in FARMACOS.items():
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            erros.append(f"{nome}: SMILES inválido")
            continue
        obtida = R.CalcMolFormula(mol)
        mm = Descriptors.MolWt(mol)
        if obtida != formula or abs(mm - massa) > 0.8:
            erros.append(f"{nome}: {obtida} / {mm:.2f} — esperado {formula} / {massa}")
    return erros


if __name__ == "__main__":
    problemas = conferir()
    print("\n".join(problemas) if problemas else
          f"{len(FARMACOS)} fármacos conferidos: fórmula e massa batem.")
