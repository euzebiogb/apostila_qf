"""Banco de estruturas do capítulo 11 (opioides).

Cada entrada é ``nome: (SMILES, fórmula esperada, massa molecular esperada)``.
``python opioides.py`` reconfere fórmula e massa de todas as entradas com o
RDKit, para que nenhuma estrutura entre no capítulo sem verificação.
"""
from __future__ import annotations

OPIOIDES: dict[str, tuple[str, str, float]] = {
    # --- núcleo morfinano pentacíclico ---------------------------------
    "morfina": ("CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5", "C17H19NO3", 285.34),
    "tebaína": ("CN1CC[C@]23c4c5ccc(OC)c4O[C@H]2C(OC)=CC=C3[C@H]1C5", "C19H21NO3", 311.38),
    "normorfina": ("N1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5", "C16H17NO3", 271.31),
    "codeína": ("CN1CC[C@]23c4c5ccc(OC)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5", "C18H21NO3", 299.36),
    "heroína": ("CN1CC[C@]23c4c5ccc(OC(C)=O)c4O[C@H]2[C@@H](OC(C)=O)C=C[C@H]3[C@H]1C5", "C21H23NO5", 369.41),
    "6-acetilmorfina": ("CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](OC(C)=O)C=C[C@H]3[C@H]1C5", "C19H21NO4", 327.38),
    "hidromorfona": ("CN1CC[C@]23c4c5ccc(O)c4O[C@H]2C(=O)CC[C@H]3[C@H]1C5", "C17H19NO3", 285.34),
    "hidrocodona": ("CN1CC[C@]23c4c5ccc(OC)c4O[C@H]2C(=O)CC[C@H]3[C@H]1C5", "C18H21NO3", 299.36),
    "oximorfona": ("CN1CC[C@]23c4c5ccc(O)c4O[C@H]2C(=O)CC[C@]3(O)[C@H]1C5", "C17H19NO4", 301.34),
    "oxicodona": ("CN1CC[C@]23c4c5ccc(OC)c4O[C@H]2C(=O)CC[C@]3(O)[C@H]1C5", "C18H21NO4", 315.36),
    "N-fenetilnormorfina": ("C(Cc1ccccc1)N1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5", "C24H25NO3", 375.47),
    # --- antagonistas e mistos do mesmo núcleo -------------------------
    "nalorfina": ("C=CCN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5", "C19H21NO3", 311.38),
    "naloxona": ("C=CCN1CC[C@]23c4c5ccc(O)c4O[C@H]2C(=O)CC[C@]3(O)[C@H]1C5", "C19H21NO4", 327.37),
    "naltrexona": ("C(C1CC1)N1CC[C@]23c4c5ccc(O)c4O[C@H]2C(=O)CC[C@]3(O)[C@H]1C5", "C20H23NO4", 341.40),
    "nalbufina": ("C(C1CCC1)N1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)CC[C@]3(O)[C@H]1C5", "C21H27NO4", 357.44),
    "metilnaltrexona": ("C(C1CC1)[N+]1(C)CC[C@]23c4c5ccc(O)c4O[C@H]2C(=O)CC[C@]3(O)[C@H]1C5", "C21H26NO4+", 356.43),
    # --- morfinanos (sem o anel E) -------------------------------------
    "levorfanol": ("CN1CC[C@]23CCCC[C@H]2[C@H]1Cc1ccc(O)cc13", "C17H23NO", 257.37),
    "dextrometorfano": ("CN1CC[C@@]23CCCC[C@@H]2[C@@H]1Cc1ccc(OC)cc13", "C18H25NO", 271.40),
    "levalorfano": ("C=CCN1CC[C@]23CCCC[C@H]2[C@H]1Cc1ccc(O)cc13", "C19H25NO", 283.41),
    "butorfanol": ("C(C1CCC1)N1CC[C@]23CCC[C@H](O)[C@H]2[C@H]1Cc1ccc(O)cc13", "C21H29NO2", 327.46),
    # --- benzomorfanos (sem o anel C) ----------------------------------
    "metazocina": ("CC1[C@@H]2Cc3ccc(O)cc3[C@@]1(C)CCN2C", "C15H21NO", 231.33),
    "pentazocina": ("CC1[C@@H]2Cc3ccc(O)cc3[C@@]1(C)CCN2CC=C(C)C", "C19H27NO", 285.42),
    "fenazocina": ("CC1[C@@H]2Cc3ccc(O)cc3[C@@]1(C)CCN2CCc1ccccc1", "C22H27NO", 321.46),
    # --- 4-fenilpiperidinas e 4-anilidopiperidinas ---------------------
    "meperidina": ("CCOC(=O)C1(c2ccccc2)CCN(C)CC1", "C15H21NO2", 247.33),
    "cetobemidona": ("CCC(=O)C1(c2cccc(O)c2)CCN(C)CC1", "C15H21NO2", 247.33),
    "fentanila": ("CCC(=O)N(c1ccccc1)C1CCN(CCc2ccccc2)CC1", "C22H28N2O", 336.48),
    "sufentanila": ("CCC(=O)N(c1ccccc1)C1(COC)CCN(CCc2cccs2)CC1", "C22H30N2O2S", 386.55),
    "alfentanila": ("CCC(=O)N(c1ccccc1)C1(COC)CCN(CCN2N=NN(CC)C2=O)CC1", "C21H32N6O3", 416.52),
    "remifentanila": ("CCC(=O)N(c1ccccc1)C1(C(=O)OC)CCN(CCC(=O)OC)CC1", "C20H28N2O5", 376.45),
    "carfentanila": ("CCC(=O)N(c1ccccc1)C1(C(=O)OC)CCN(CCc2ccccc2)CC1", "C24H30N2O3", 394.51),
    "loperamida": ("CN(C)C(=O)C(CCN1CCC(O)(c2ccc(Cl)cc2)CC1)(c1ccccc1)c1ccccc1", "C29H33ClN2O2", 477.04),
    "difenoxilato": ("CCOC(=O)C1(c2ccccc2)CCN(CCC(C#N)(c2ccccc2)c2ccccc2)CC1", "C30H32N2O2", 452.60),
    # --- simplificações extremas (acíclicas) ---------------------------
    "metadona": ("CCC(=O)C(CC(C)N(C)C)(c1ccccc1)c1ccccc1", "C21H27NO", 309.45),
    "dextropropoxifeno": ("CCC(=O)O[C@](Cc1ccccc1)(c1ccccc1)[C@@H](C)CN(C)C", "C22H29NO2", 339.48),
    "tramadol": ("CN(C)C[C@H]1CCCC[C@@]1(O)c1cccc(OC)c1", "C16H25NO2", 263.38),
    "tapentadol": ("CC[C@@H](CN(C)C)[C@@H](C)c1cccc(O)c1", "C14H23NO", 221.34),
    # --- orvinóis (ponte 6,14-etano) -----------------------------------
    "buprenorfina": ("CO[C@]12CC[C@@]3(C[C@@H]1[C@](C)(O)C(C)(C)C)[C@H]1Cc4ccc(O)c5c4[C@@]3(CCN1CC1CC1)[C@H]2O5", "C29H41NO4", 467.65),
    "etorfina": ("CO[C@]12C=C[C@@]3(C[C@@H]1[C@](C)(O)CCC)[C@H]1Cc4ccc(O)c5c4[C@@]3(CCN1C)[C@H]2O5", "C25H33NO4", 411.54),
    "diprenorfina": ("CO[C@]12CC[C@@]3(C[C@@H]1C(C)(C)O)[C@H]1Cc4ccc(O)c5c4[C@@]3(CCN1CC1CC1)[C@H]2O5", "C26H35NO4", 425.57),
    # --- antagonistas seletivos e periféricos --------------------------
    "naltrindol": ("C(C1CC1)N1CC[C@]23c4c5ccc(O)c4O[C@H]2C2=C(Nc4ccccc42)C[C@]3(O)[C@H]1C5", "C26H26N2O3", 414.50),
    "alvimopan": ("C[C@H]1CN(C[C@@H](Cc2ccccc2)C(=O)NCC(=O)O)CC[C@]1(C)c1cccc(O)c1", "C25H32N2O4", 424.54),

    # --- metabolitos (ativos e inativos) --------------------------------
    "morfina-3-glicuronídeo": ("CN1CC[C@]23c4c5ccc(O[C@@H]6O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]6O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5", "C23H27NO9", 461.47),
    "morfina-6-glicuronídeo": ("CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O[C@@H]2O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]2O)C=C[C@H]3[C@H]1C5", "C23H27NO9", 461.47),
    "normeperidina": ("CCOC(=O)C1(c2ccccc2)CCNCC1", "C14H19NO2", 233.31),
    "norpropoxifeno": ("CCC(=O)O[C@](Cc1ccccc1)(c1ccccc1)[C@@H](C)CNC", "C21H27NO2", 325.45),
    "O-desmetiltramadol": ("CN(C)C[C@H]1CCCC[C@@]1(O)c1cccc(O)c1", "C15H23NO2", 249.35),
    "noroxicodona": ("N1CC[C@]23c4c5ccc(OC)c4O[C@H]2C(=O)CC[C@]3(O)[C@H]1C5", "C17H19NO4", 301.34),
    "norbuprenorfina": ("CO[C@]12CC[C@@]3(C[C@@H]1[C@](C)(O)C(C)(C)C)[C@H]1Cc4ccc(O)c5c4[C@@]3(CCN1)[C@H]2O5", "C25H35NO4", 413.56),
    "EDDP": ("CC=C1N(C)[C@@H](C)CC1(c1ccccc1)c1ccccc1", "C20H23N", 277.41),

    # --- outros alcaloides e agonistas enviesados -----------------------
    "oripavina": ("CN1CC[C@]23c4c5ccc(O)c4O[C@H]2C(OC)=CC=C3[C@H]1C5", "C18H19NO3", 297.35),
    "oliceridina": ("COc1ccsc1CNCC[C@@]1(c2ccccn2)CCOC2(CCCC2)C1", "C22H30N2O2S", 386.56),
    "NFEPP": ("CCC(=O)N(c1ccccc1)[C@H]1CCN(CCc2ccccc2)C[C@@H]1F", "C22H27FN2O", 354.47),
    "dezocina": ("C[C@@]12CCCCC[C@@H](Cc3ccc(O)cc31)[C@@H]2N", "C16H23NO", 245.37),

    # --- antagonistas periféricos e de subtipo --------------------------
    "naloxegol": ("C=CCN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](OCCOCCOCCOCCOCCOCCOCCOC)CC[C@@]3(O)[C@H]1C5", "C34H53NO11", 651.79),
    "naldemedina": ("CC(C)(NC(=O)C1=C(O)[C@@H]2Oc3c(O)ccc4c3[C@@]23CCN(CC2CC2)[C@H](C4)[C@]3(O)C1)c1nc(-c2ccccc2)no1", "C32H34N4O6", 570.65),
    "nalfurafina": ("CN(C(=O)/C=C/c1ccoc1)[C@@H]1CC[C@@]2(O)[C@H]3Cc4ccc(O)c5c4[C@@]2(CCN3CC2CC2)[C@H]1O5", "C28H32N2O5", 476.57),
    "samidorfano": ("NC(=O)c1ccc2c(c1O)[C@]13CCN(CC4CC4)[C@H](C2)[C@]1(O)CCC(=O)C3", "C21H26N2O4", 370.45),

    # --- nao opioides citados no capitulo -------------------------------
    "droperidol": ("O=C(CCCN1CC=C(n2c(=O)[nH]c3ccccc32)CC1)c1ccc(F)cc1", "C22H22FN3O2", 379.44),
    "venlafaxina": ("COc1ccc(C(CN(C)C)C2(O)CCCCC2)cc1", "C17H27NO2", 277.41),
}

SMILES = {n: v[0] for n, v in OPIOIDES.items()}


def s(*nomes):
    """Devolve [(nome, smiles)] na ordem pedida, para serie2d/rea."""
    return [(n, SMILES[n]) for n in nomes]


def conferir() -> list[str]:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
    erros = []
    for nome, (smi, formula, mw) in OPIOIDES.items():
        m = Chem.MolFromSmiles(smi)
        if m is None:
            erros.append(f"{nome}: SMILES inválido")
            continue
        f = rdMolDescriptors.CalcMolFormula(m)
        w = Descriptors.MolWt(m)
        if f != formula:
            erros.append(f"{nome}: fórmula {f}, esperada {formula}")
        elif abs(w - mw) > 0.6:
            erros.append(f"{nome}: massa {w:.2f}, esperada {mw}")
    return erros


if __name__ == "__main__":
    e = conferir()
    if e:
        print(f"{len(e)} problema(s):")
        for x in e:
            print("  -", x)
    else:
        print(f"{len(OPIOIDES)} opioides conferidos: fórmula e massa batem.")
