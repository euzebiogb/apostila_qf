"""Monta chapter1.qmd a partir de partes/*.qmd, puxando blocos do capítulo anterior."""
import re, os, glob
antigo = open("chapter1_antigo.qmd", encoding="utf-8").read().split("\n")
def bloco(m):
    a, b = int(m.group(1)), int(m.group(2))
    return "\n".join(antigo[a-1:b])
txt = "\n".join(open(p, encoding="utf-8").read() for p in sorted(glob.glob("partes/*.qmd")))
txt = re.sub(r"@@BLOCO:(\d+)-(\d+)@@", bloco, txt)
# callouts antigos -> caixas do padrão do cap. 11
def caixa(m):
    cls, tit = m.group(1), m.group(2)
    tit = re.sub(r"^[^\wÀ-ÿ'\"*]+", "", tit).strip()
    tit = re.sub(r"^Estrutura → efeito adverso: ", "", tit)
    tit = tit[0].upper() + tit[1:]
    return f"::: {{.{cls}}}\n**{tit}.**"
txt = re.sub(r'::: \{\.callout-note \.(historia|atomico|sar|toxico) title="([^"]+)" icon=false\}\n', lambda m: caixa(m) + " ", txt)
# caminhos
def img(m):
    n = m.group(1)
    for ext in (".png", ".jpg"):
        if os.path.exists(f"img/{n}{ext}"):
            return f"img/{n}{ext}"
    raise SystemExit(f"imagem ausente: {n}")
txt = re.sub(r"\.\./([A-Za-z0-9_-]+)\.(?:png|jpg)", img, txt)
txt = re.sub(r"\.\./([A-Za-z0-9_.-]+\.pdb)", r"pdbs/\1", txt)
assert "@@BLOCO" not in txt and "callout-note" not in txt, "sobrou marcador"
open("chapter1.qmd", "w", encoding="utf-8").write(txt)
print(len(txt.split("\n")), "linhas")
