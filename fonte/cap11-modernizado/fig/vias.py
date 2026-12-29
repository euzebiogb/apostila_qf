# -*- coding: utf-8 -*-
"""Gera os SVGs do mecanismo 'proteína G x beta-arrestina' do capítulo 11.

Seis quadros acumulativos, no padrão visual do livro (molviz.COR):
receptor cinza-azulado, ligante laranja, efetores em azul-petróleo,
beta-arrestina em roxo. Saída: img/via-1.svg ... img/via-6.svg
"""
import os

AZUL, LARANJA, PETROLEO = "#14375e", "#e8730c", "#00695c"
ROXO, VERDE, VERMELHO, CINZA = "#6a1b9a", "#2e7d32", "#c62828", "#5f6b76"
W, H = 900, 500
MEM_TOPO, MEM_BASE = 118, 218

FONTE = "font-family='system-ui,-apple-system,Segoe UI,sans-serif'"


def txt(x, y, s, tam=13, cor="#263238", peso="400", anc="middle"):
    return (f"<text x='{x}' y='{y}' {FONTE} font-size='{tam}' fill='{cor}' "
            f"font-weight='{peso}' text-anchor='{anc}'>{s}</text>")


def seta(x1, y1, x2, y2, cor=CINZA, larg=2.2, trac=None):
    d = f" stroke-dasharray='{trac}'" if trac else ""
    return (f"<path d='M{x1},{y1} L{x2},{y2}' stroke='{cor}' stroke-width='{larg}' "
            f"fill='none' marker-end='url(#pta-{cor.lstrip('#')})'{d}/>")


def curva(x1, y1, cx, cy, x2, y2, cor=CINZA, larg=2.2):
    return (f"<path d='M{x1},{y1} Q{cx},{cy} {x2},{y2}' stroke='{cor}' "
            f"stroke-width='{larg}' fill='none' marker-end='url(#pta-{cor.lstrip('#')})'/>")


def caixa(x, y, w, h, s, cor, fundo="#ffffff", tam=13, peso="600"):
    linhas = s.split("|")
    dy = h / 2 - (len(linhas) - 1) * 8 + 5
    corpo = "".join(txt(x + w / 2, y + dy + i * 17, l, tam, cor, peso)
                    for i, l in enumerate(linhas))
    return (f"<rect x='{x}' y='{y}' width='{w}' height='{h}' rx='8' fill='{fundo}' "
            f"stroke='{cor}' stroke-width='1.6'/>{corpo}")


def receptor(tm6=False, fosforilado=0):
    """Feixe de 7 helices visto de lado. tm6: TM6 deslocado (estado ativo)."""
    g = []
    xs = [318, 342, 366, 390, 414, 438, 462]
    for i, x in enumerate(xs):
        desloc = 9 if (tm6 and i == 5) else 0
        cor = AZUL if i != 5 else (VERMELHO if tm6 else AZUL)
        g.append(f"<rect x='{x + desloc}' y='{MEM_TOPO - 6}' width='15' "
                 f"height='{MEM_BASE - MEM_TOPO + 12}' rx='7' fill='{cor}' "
                 f"fill-opacity='{0.9 if i == 5 else 0.75}'/>")
        if i in (2, 5):
            g.append(txt(x + desloc + 7, MEM_BASE + (16 if i != 5 else 30),
                         f"TM{i+1}", 9, "#78909c"))
    # cauda C-terminal intracelular
    g.append(f"<path d='M470,{MEM_BASE + 6} Q500,{MEM_BASE + 30} 530,{MEM_BASE + 18} "
             f"T590,{MEM_BASE + 34}' stroke='{AZUL}' stroke-width='4' fill='none' "
             f"stroke-linecap='round' opacity='0.8'/>")
    g.append(txt(560, MEM_BASE + 58, "cauda C-terminal", 11, "#78909c"))
    for k in range(fosforilado):
        cx, cy = 505 + k * 26, MEM_BASE + 24 + (6 if k % 2 else -4)
        g.append(f"<circle cx='{cx}' cy='{cy}' r='8' fill='{VERMELHO}'/>")
        g.append(txt(cx, cy + 4, "P", 10, "#fff", "700"))
    return "".join(g)


def membrana():
    return (f"<rect x='0' y='{MEM_TOPO}' width='{W}' height='{MEM_BASE - MEM_TOPO}' "
            f"fill='#eef2f6'/>"
            f"<line x1='0' y1='{MEM_TOPO}' x2='{W}' y2='{MEM_TOPO}' stroke='#cfd8dc' stroke-width='2'/>"
            f"<line x1='0' y1='{MEM_BASE}' x2='{W}' y2='{MEM_BASE}' stroke='#cfd8dc' stroke-width='2'/>"
            + txt(60, MEM_TOPO - 14, "meio extracelular", 11, "#90a4ae")
            + txt(66, MEM_BASE + 22, "citoplasma (neurônio)", 11, "#90a4ae"))


def agonista(rotulo="agonista μ", ligado=True):
    x, y = 396, (MEM_TOPO + 34) if ligado else 60
    return (f"<polygon points='{x},{y-13} {x+12},{y-6} {x+12},{y+7} {x},{y+14} "
            f"{x-12},{y+7} {x-12},{y-6}' fill='{LARANJA}' stroke='#b35600' stroke-width='1.4'/>"
            + txt(x + 118, MEM_TOPO - 16, rotulo, 12, "#b35600", "600")            + (f"<path d='M{x+74},{MEM_TOPO-20} Q{x+40},{MEM_TOPO-16} {x+12},{y-10}' "
               f"stroke='#b35600' stroke-width='1' fill='none' opacity='0.6'/>" if ligado else ""))


def proteina_g(solta=False, rotulo=True):
    bx = 300 if not solta else 170
    g = [f"<ellipse cx='{bx}' cy='{MEM_BASE + 46}' rx='34' ry='22' fill='{PETROLEO}' "
         f"fill-opacity='0.85'/>", txt(bx, MEM_BASE + 51, "Gα", 13, "#fff", "700")]
    if not solta:
        g += [f"<ellipse cx='{bx + 58}' cy='{MEM_BASE + 52}' rx='26' ry='19' fill='{PETROLEO}' "
              f"fill-opacity='0.45'/>", txt(bx + 58, MEM_BASE + 57, "βγ", 12, "#004d40", "700")]
    else:
        g += [f"<ellipse cx='{bx + 380}' cy='{MEM_BASE + 86}' rx='26' ry='19' fill='{PETROLEO}' "
              f"fill-opacity='0.45'/>", txt(bx + 380, MEM_BASE + 91, "βγ", 12, "#004d40", "700")]
    if rotulo:
        g.append(txt(bx + (0 if solta else 28), MEM_BASE + 80,
                     "Gα-GTP" if solta else "proteína G heterotrimérica (αβγ)", 11, "#004d40"))
    return "".join(g)


def marcadores():
    m = []
    for cor in (CINZA, PETROLEO, ROXO, VERMELHO, VERDE, LARANJA):
        m.append(f"<marker id='pta-{cor.lstrip('#')}' viewBox='0 0 10 10' refX='9' refY='5' "
                 f"markerWidth='6' markerHeight='6' orient='auto'>"
                 f"<path d='M0,0 L10,5 L0,10 z' fill='{cor}'/></marker>")
    return "<defs>" + "".join(m) + "</defs>"


def quadro(corpo, titulo):
    return (f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' "
            f"width='{W}' height='{H}' role='img'>"
            f"<rect width='{W}' height='{H}' fill='#ffffff'/>"
            + marcadores()
            + txt(W / 2, 32, titulo, 17, AZUL, "700")
            + corpo + "</svg>")


# ---------------------------------------------------------------- quadros
def q1():
    c = membrana() + receptor() + proteina_g()
    c += txt(W / 2, 64, "nenhum sinal: o receptor está em equilíbrio entre estados", 13, CINZA)
    c += txt(W / 2, MEM_BASE + 140, "o mesmo receptor, ativado, abre DOIS caminhos:", 13, CINZA)
    c += caixa(80, MEM_BASE + 160, 320, 72,
               "VIA 1 · proteína Gi/o|analgesia", VERDE, "#f6faf6", 13, "700")
    c += caixa(500, MEM_BASE + 160, 320, 72,
               "VIA 2 · β-arrestina 2|dessensibilização e tolerância", ROXO, "#faf7fb", 13, "700")
    c += txt(W / 2, MEM_BASE + 254, "separar os dois é o problema central desta seção", 12, CINZA)
    return quadro(c, "1 · O receptor μ em repouso")


def q2():
    c = membrana() + receptor(tm6=True) + proteina_g() + agonista()
    c += caixa(600, MEM_TOPO - 10, 250, 70,
               "O Trp295 (6.48) gira, o TM6 se afasta|do feixe e abre, na face intracelular,|a cavidade que acopla a proteína G",
               VERMELHO, "#fdecea", 12, "500")
    c += curva(500, MEM_BASE + 6, 540, MEM_BASE - 40, 455, MEM_BASE - 6, VERMELHO, 1.8)
    return quadro(c, "2 · O agonista liga e o TM6 se desloca")


def q3():
    c = membrana() + receptor(tm6=True) + agonista() + proteina_g(solta=True)
    c += seta(170, MEM_BASE + 86, 150, MEM_BASE + 112, PETROLEO)
    c += seta(556, MEM_BASE + 106, 578, MEM_BASE + 112, PETROLEO)
    c += caixa(30, MEM_BASE + 112, 230, 86,
               "Gαi-GTP|↓ adenilil-ciclase → ↓ AMPc|↓ PKA → ↓ excitabilidade",
               PETROLEO, "#e0f2f1", 12, "500")
    c += caixa(450, MEM_BASE + 112, 290, 86,
               "Gβγ|abre GIRK (K⁺ sai → hiperpolariza)|fecha Ca²⁺ (↓ glutamato, ↓ substância P)",
               PETROLEO, "#e0f2f1", 12, "500")
    c += caixa(762, MEM_BASE + 129, 118, 52, "ANALGESIA", VERDE, "#e8f5e9", 15, "700")
    c += seta(742, MEM_BASE + 155, 758, MEM_BASE + 155, VERDE)
    return quadro(c, "3 · Via 1 — proteína Gi/o: é daqui que vem a analgesia")


def q4():
    c = membrana() + receptor(tm6=True, fosforilado=3) + agonista() + proteina_g(solta=True, rotulo=False)
    c += caixa(620, MEM_BASE + 70, 260, 76,
               "GRK2/GRK5 fosforilam serinas|e treoninas da cauda C-terminal|(a marca que a arrestina reconhece)",
               VERMELHO, "#fdecea", 12, "500")
    c += seta(700, MEM_BASE + 66, 580, MEM_BASE + 40, VERMELHO)
    c += txt(W / 2, 64, "o receptor ativo é, ao mesmo tempo, substrato das GRK", 13, CINZA)
    return quadro(c, "4 · A cauda é fosforilada: começa o desligamento")


def q5():
    c = membrana() + receptor(tm6=True, fosforilado=3) + agonista()
    c += (f"<path d='M560,{MEM_BASE + 150} q-40,-30 -10,-56 q40,-34 92,-10 q34,26 4,58 "
          f"q-44,32 -86,8 z' fill='{ROXO}' fill-opacity='0.85'/>")
    c += txt(610, MEM_BASE + 130, "β-arrestina 2", 12, "#fff", "700")
    c += seta(600, MEM_BASE + 88, 578, MEM_BASE + 52, ROXO)
    c += seta(690, MEM_BASE + 140, 756, MEM_BASE + 160, ROXO)
    c += caixa(30, MEM_BASE + 96, 300, 96,
               "1 · impede novo acoplamento da proteína G|(dessensibilização)|2 · recruta clatrina → internalização|3 · sinalização própria (ERK, p38)",
               ROXO, "#f3e5f5", 12, "500")
    c += caixa(758, MEM_BASE + 140, 125, 56, "tolerância|internalização", ROXO, "#f3e5f5", 12, "700")
    c += txt(W / 2, 64, "a mesma conformação que acende a via G também convoca a arrestina", 13, CINZA)
    return quadro(c, "5 · Via 2 — β-arrestina 2: dessensibilização e tolerância")


def q6():
    c = membrana() + receptor(tm6=True) + agonista("agonista enviesado") + proteina_g(solta=True)
    c += seta(170, MEM_BASE + 86, 158, MEM_BASE + 100, PETROLEO)
    c += caixa(40, MEM_BASE + 100, 250, 56, "via G preservada → ANALGESIA", VERDE, "#e8f5e9", 13, "700")
    c += (f"<path d='M640,{MEM_BASE + 120} q-40,-30 -10,-56 q40,-34 92,-10 q34,26 4,58 "
          f"q-44,32 -86,8 z' fill='{ROXO}' fill-opacity='0.22'/>")
    c += txt(690, MEM_BASE + 100, "β-arrestina 2", 12, ROXO, "600")
    c += (f"<line x1='596' y1='{MEM_BASE + 58}' x2='664' y2='{MEM_BASE + 118}' stroke='{VERMELHO}' "
          f"stroke-width='4' stroke-linecap='round'/>"
          f"<line x1='664' y1='{MEM_BASE + 58}' x2='596' y2='{MEM_BASE + 118}' stroke='{VERMELHO}' "
          f"stroke-width='4' stroke-linecap='round'/>")
    c += caixa(40, MEM_BASE + 172, 420, 66,
               "A hipótese: recrutar pouca arrestina daria|analgesia sem tolerância nem depressão|respiratória. A oliceridina testou a ideia.",
               AZUL, "#eef2f6", 12, "500")
    c += caixa(478, MEM_BASE + 180, 404, 46,
               "mas o que se mede pode ser apenas|BAIXA EFICÁCIA INTRÍNSECA",
               VERMELHO, "#fdecea", 12, "700")
    return quadro(c, "6 · O agonismo enviesado — e a ressalva")


if __name__ == "__main__":
    dest = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "img")
    for i, f in enumerate((q1, q2, q3, q4, q5, q6), 1):
        caminho = os.path.join(dest, f"via-{i}.svg")
        with open(caminho, "w", encoding="utf-8") as fh:
            fh.write(f())
        print("escrito", os.path.relpath(caminho, dest), len(f()), "bytes")
