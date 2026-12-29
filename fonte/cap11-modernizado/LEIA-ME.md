# Capítulo 11 — Opioides, versão interativa

Reescrita do capítulo 11 no mesmo padrão do capítulo 1 modernizado. O capítulo original
(`chapter11.html`, publicado) não foi alterado.

## O que mudou em relação ao original

| | original | esta versão |
|---|---|---|
| tamanho do HTML | 10,5 MB | 4,8 MB |
| história do ópio | 7 subseções em prosa | 1 linha do tempo interativa de 8 marcos |
| figuras de estrutura | capturas de outros livros | geradas pelo `molviz.py`, a partir de SMILES conferidos |
| figuras 3D | 2, quebradas ("3Dmol.js failed to load") | 6, funcionando offline |
| mapas de interação | esquema 2D copiado | projetados dos próprios PDBs |
| REA | diluída no texto | 9 painéis + 2 tabelas-síntese |
| exercícios | nenhum | 6 quizzes + 10 casos clínicos |

## Estrutura do capítulo

1. Linha do tempo do ópio (Suméria → síntese total)
2. O farmacóforo opioide
3. O alvo em nível atômico: receptor μ (PDB 8EF6)
4. REA 1 — posições 3 e 6 da morfina
5. REA 2 — a família da tebaína (14-OH e 6-cetona)
6. REA 3 — o nitrogênio como interruptor agonista/antagonista
7. REA 4 — a escada da simplificação molecular (5 degraus)
8. A régua logarítmica de potência
9. Fentanila: a comparação 8EF6 × 8EF5
10. Orvinóis e buprenorfina
11. Antagonistas; PAMORAs
12. Seletividade μ/δ/κ; agonismo enviesado
13. As sete alavancas; dez casos clínicos

## Arquivos

| arquivo | o que é |
|---|---|
| `chapter11.qmd` | o capítulo |
| `opioides.py` | banco de 41 opioides (SMILES, fórmula, massa). `python opioides.py` reconfere tudo |
| `molviz.py` | o padrão de visualização do livro, com duas funções novas: `rea()` e `escala_log()` |
| `assets/` | quizzes, matriz de SAR, calculadora de ionização, 3Dmol local |
| `pdbs/` | estruturas do RCSB usadas nas figuras |
| `img/` | as fotos históricas aproveitadas do capítulo original |

## Como renderizar

```bash
cd fonte/cap11-modernizado
quarto render chapter11.qmd
```

Requer Python com `rdkit`, `py3Dmol`, `numpy` e `pandas`.

## Notas técnicas

- **`assets/3Dmol-min.js` é servido localmente** e carregado antes dos visualizadores. Com isso a
  página abre e gira as estruturas 3D **sem internet** — o py3Dmol só busca o CDN quando `$3Dmol`
  ainda não existe. Foi assim que as figuras 3D do capítulo original, que dependiam do CDN,
  deixaram de quebrar.
- Os dois PDBs do receptor μ foram reduzidos à cadeia do receptor (`8EF5_mu_fentanila.pdb` e
  `8EF6_mu_morfina.pdb`): sem a proteína G e o scFv, o arquivo cai de 1 MB para 190 kB e o
  visualizador abre instantaneamente.
- As distâncias citadas no texto foram medidas nas próprias estruturas, não copiadas da literatura.
- A numeração dos resíduos difere entre estruturas (rato: Asp147/Trp293/His297; construção humana:
  Asp149/Trp295/His299). O capítulo usa a da estrutura mostrada e dá sempre o índice de
  Ballesteros-Weinstein, que é independente da espécie.
