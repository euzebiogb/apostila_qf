# Capítulo 1 — versão interativa (2026)

Fonte Quarto da página publicada em `chapter1-modernizado.html` (na raiz deste
repositório). A versão original do capítulo continua em `chapter1.html`, intacta.

## O que tem aqui

| arquivo | o que é |
|---|---|
| `chapter1.qmd` | o capítulo, em Quarto markdown |
| `molviz.py` | padrão único de visualização molecular do livro (2D, 3D, mapas de interação, widgets) |
| `assets/interativos.{css,js}` | quizzes, matriz de SAR, calculadora de ionização, caixas temáticas |
| `assets/sinapse.svg` | esquema da sinapse colinérgica |
| `pdbs/` | estruturas baixadas do RCSB para as figuras 3D |
| `_quarto.yml` | projeto isolado, para pré-visualizar o capítulo sem tocar no livro |
| `LEIA-ME.md` | como a página foi montada e como manter |

## Como renderizar

```bash
cd fonte/cap1-modernizado
quarto render chapter1.qmd
```

Requer Python com `rdkit`, `py3Dmol`, `numpy` e `pandas`.

As imagens e os arquivos PDB herdados do livro (`ache_local.png`,
`4EY7-donepezil.pdb`, `5ZHP.pdb`, `3BTA_tb.pdb` e outros) são referenciados como
`../arquivo` e ficam na pasta de trabalho local do livro, fora deste repositório.
Já estão embutidos no HTML publicado.
