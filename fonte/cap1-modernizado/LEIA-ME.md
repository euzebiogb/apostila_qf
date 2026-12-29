# Capítulo 1 modernizado — piloto

O `chapter1.qmd` original **não foi alterado**. Tudo aqui dentro é uma cópia de trabalho.

## O que tem nesta pasta

| Arquivo | O que é |
|---|---|
| `chapter1.qmd` | capítulo 1 reescrito (as figuras apontam para `../*.png`, os PDBs para `../*.pdb`) |
| `molviz.py` | **o padrão único de visualização molecular** do livro — reutilizável em todos os capítulos |
| `assets/interativos.css` | estilo das caixas didáticas, quizzes e ferramentas |
| `assets/interativos.js` | quizzes, matriz de SAR, calculadora de ionização, tabela "preveja e confira" |
| `_quarto.yml` | projeto isolado só para pré-visualizar este capítulo |
| `chapter1.html` | a renderização pronta (basta abrir no navegador, é autocontida) |
| `assets/sinapse.svg` | o esquema da sinapse colinérgica, clicável |
| `pdbs/` | estruturas baixadas do RCSB para as figuras novas (4MQS, 4U15, 5KXI) |

## Como pré-visualizar

```powershell
cd "G:\Meu Drive\LIVRO_QF_maravilha\my-book\cap1_modernizado"
quarto preview chapter1.qmd
```

Dependências Python: `pip install rdkit py3Dmol numpy`.

## Como levar para o livro (quando aprovado)

1. Copie `molviz.py` e a pasta `assets/` para a raiz de `my-book/`.
2. Substitua o `chapter1.qmd` da raiz por este, **trocando `../` por nada** nos caminhos
   das imagens e dos PDBs (ex.: `../ach.png` → `ach.png`).
3. No `_quarto.yml` do livro, acrescente ao bloco `format: html:`:

```yaml
    css: assets/interativos.css
    include-in-header:
      - text: <script defer src="assets/interativos.js"></script>
```

   (feito isso, apague as duas linhas do bloco `{=html}` no topo do `chapter1.qmd`).

## O padrão de visualização (`molviz.py`)

Um só módulo para todas as figuras moleculares do livro:

```python
from molviz import *

estrutura2d(smiles, nome, papeis={"cation": "[N+]", "labil": "C(=O)O"})
serie2d([(nome, smiles), ...], referencia=smiles)      # alinha análogos e marca o que mudou
serie2d([...], papeis={...})                           # séries heterogêneas: marca o farmacóforo
ligante3d(smiles, medir=[("[N+]", "[OX2]")])           # conformação 3D + distância farmacofórica
complexo("4EY7.pdb", ligante="E20", cadeia="A")        # proteína–ligante + interações automáticas
proteina("3BTA.pdb", dominios=[(nome, "1-437", cor)])  # visão geral por domínios
propriedades([(nome, smiles)], pka={...})              # MM, cLogP, TPSA, fração neutra em pH 7,4
matriz_sar(eixos, celulas, referencia=smiles)          # widget de SAR com interruptores
calc_ionizacao([(nome, pKa)])                          # fração neutra × pH, interativa

mapa2d("4U15.pdb", "0HK", smiles=...)                  # diagrama de interação 2D A PARTIR DO CRISTAL
sitio3d("4EY7.pdb", regioes=[(nome, cor, [resi])])     # sítio ativo 3D por região funcional
explorador_subtipos([...])                             # subtipo -> via -> órgão -> fármaco -> efeito adverso
sinapse(etapas, svg)                                   # esquema de sinapse clicável
mecanismo([{rotulo, img, texto, eletrons}])            # mecanismo em passo a passo
```

### `mapa2d`: traduzir o real (PDB) para o plano

É a função que substitui os esquemas de interação copiados de livros. Ela lê o ligante do PDB,
recupera as ordens de ligação casando o grafo com um template SMILES (o PDB não as traz), ajusta
por **mínimos quadrados** a melhor transformação afim 3D → 2D usando os próprios átomos do ligante
e aplica essa mesma transformação aos resíduos vizinhos. Cada resíduo cai no papel aproximadamente
onde está no cristal; um relaxamento afasta os rótulos que se sobrepõem. As distâncias impressas
são as medidas na estrutura.

Convenções fixas (valem para o livro inteiro):

* proteína em cinza-claro, ligante com carbonos **laranja**, resíduos do sítio com carbonos
  **azul-petróleo** e rótulo (Trp86, Asp147…);
* tracejados: amarelo = ligação de H, azul = interação iônica, verde = cátion–π, magenta = π–π;
* 2D: azul = centro catiônico, vermelho = aceptor de H, laranja = grupo lábil, verde = modificação
  em relação à molécula de referência.

As interações mostradas em `complexo()` são detectadas por **critério geométrico** (N/O···N/O ≤ 3,5 Å;
N⁺···O⁻ de Asp/Glu ≤ 4,5 Å; cátion···centróide aromático ≤ 5,0 Å; centróide···centróide ≤ 5,5 Å).
É uma triagem didática — para um trabalho publicado, confirme com PLIP ou LigPlot+.

`complexo()` e `proteina()` filtram automaticamente a cadeia pedida e removem as águas antes de
mandar o PDB para o navegador: a página fica muito mais leve do que embutindo o arquivo inteiro.

## Ferramentas interativas da página

* **Quiz** — `::: {.quiz data-resposta="3"}` com uma lista de alternativas e um bloco
  `::: {.quiz-exp}` com a explicação. Corrige no clique e mantém um placar no canto.
* **Matriz de SAR** — `matriz_sar(...)`: interruptores que combinam modificações estruturais
  (usada em ACh → metacolina → carbacol → betanecol).
* **Calculadora de ionização** — `calc_ionizacao(...)`: fração neutra × pH (Henderson–Hasselbalch),
  com atalhos para estômago, intestino e plasma.
* **Tabela "preveja e confira"** — `::: {.revelar}` em volta de uma tabela: as células ficam
  cobertas até o clique.
* **Caixas temáticas** — `.historia` 📜, `.atomico` ⚛️, `.sar` 🧪, `.toxico` ⚠️ aplicadas a um
  `callout-note`, com cor própria cada uma.

## Conteúdo novo em relação à versão anterior

Entre outras coisas: numeração de Ballesteros–Weinstein e a gaiola aromática dos mAChR; a prova
experimental da interação cátion–π no nAChR (triptofano fluorado) e por que a nicotina não paralisa;
o aviso sobre numeração *Torpedo* × humana na AChE; mecanismo molecular do envelhecimento (*aging*);
a explicação do pKa da escopolamina (epóxido) para os efeitos centrais; o alerta estrutural da
tacrina (bioativação por CYP1A2); seletividade **cinética** do tiotrópio; o princípio de Bowman
(rocurônio); a química da eliminação de Hofmann; a combinação xanomelina–tróspio (2024); e o motivo
HExxH da protease da toxina botulínica.

**A revisar pelo professor:** os números de resíduo foram conferidos nos PDBs usados (4EY7, 5ZHP,
3BTA), mas as afirmações históricas e clínicas vieram da literatura corrente e merecem sua leitura
crítica antes de publicar.

## Rodada 2 de ajustes (dez/2026)

* **Figura "tipos de receptores muscarínicos" removida** e substituída pelo explorador de subtipos
  (M₁ a M₅), que encadeia subtipo → proteína G → via → órgão → fármaco → efeito adverso.
* **Esquemas de interação copiados de outro livro trocados por diagramas gerados do PDB real:**
  o agonista iperoxo no M₂ ativo (4MQS) no lugar do esquema da ACh, e o tiotrópio no M₃ (4U15) no
  lugar do desenho dos "grupos em V". Ambos com resíduos e distâncias reais.
* **Figura do neurônio (fig. 22) e a fenda sináptica estática** substituídas por um esquema SVG
  clicável: oito pontos de intervenção, cada um com texto e os fármacos que agem ali.
* **Garganta da AChE (fig. 24) agora em 3D** (`sitio3d` sobre 4EY7), colorida por região funcional:
  sítio periférico, subsítio aniônico, tríade, cavidade do oxiânion e bolsão acila.
* **Mecanismo de hidrólise da ACh** virou um passo a passo navegável, com o movimento dos elétrons
  descrito em cada etapa (as imagens são as suas, reaproveitadas).
* **Fisostigmina corrigida:** o alinhamento forçado ao núcleo da neostigmina a entortava. Agora a
  série é desenhada com o melhor layout de cada molécula e os papéis farmacofóricos destacados.
* **Dez casos clínicos** ao final, cada um com resolução recolhível, cobrindo organofosforado,
  suxametônio em queimado, cascata de prescrição no idoso, reversão com neostigmina, betanecol em
  asma, midriáticos, edrofônio na miastenia, bloqueio em falência de órgãos, pilocarpina em Sjögren
  e a combinação xanomelina–tróspio.

As estruturas 4MQS, 4U15 e 5KXI foram baixadas do RCSB PDB e estão em `pdbs/`.
