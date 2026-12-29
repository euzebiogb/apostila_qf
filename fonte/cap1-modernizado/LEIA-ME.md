# Capítulo 1 — Colinérgicos, no padrão do capítulo 11 (v2, dez/2026)

Pasta nova: nada da `cap1_modernizado/` original foi alterado.

## O que abrir
- `chapter1.html` — o capítulo, arquivo único (abre offline; figuras ampliam ao clicar).
- `audio/roteiros/` — 16 roteiros TTS, um por seção (~9.900 palavras, ~66 min).
  O texto a narrar fica entre `[TEXTO PARA O SINTETIZADOR — começa aqui]` e `… termina aqui]`;
  cabeçalho e referências ficam fora.
- `cap1_v2_fonte.zip` — o projeto Quarto inteiro para re-renderizar.

## Como re-renderizar
```
python colinergicos.py      # confere fórmula e massa das 57 moléculas
python montar.py            # junta partes/01..06.qmd e os blocos do capítulo antigo -> chapter1.qmd
quarto render chapter1.qmd
```
(Renderizar fora do Google Drive: o dart-sass do Quarto falha em pastas sincronizadas.)

## O que mudou em relação ao cap1_modernizado
- Toda molécula citada está desenhada (`colinergicos.py`: 57, eram 38).
- Painéis de REA com grade automática; atracúrio e mivacúrio em figura própria; laudanosina desenhada.
- Caixas `.historia`, `.atomico`, `.sar`, `.toxico` com estilo, e 9 caixas "No Brasil, na bancada"
  (Liberan, Mestinon, Eranz/Reminyl/Exelon e PCDT, Contrathion/chumbinho, Buscopan, Atrovent,
  Spiriva, Retemic, Vesicare, Mydriacyl, Champix, Esmeron/Bridion, toxinas botulínicas). Sem fotos de embalagem.
- Painel final "As alavancas deste capítulo", com links ↩ de volta a cada seção.
- O widget do mecanismo da acetilcolinesterase agora embute as imagens (estava quebrado no site).
- Players de áudio por seção, ocultos até existirem os MP3 em `audio/cap1/faixa-NN.mp3`.
- `molviz.py`: tropanos desenhados pelo gabarito da tropina (tróspio, ipratrópio), epóxido
  recolocado sem cruzar ligações, biciclos em ponte (quinuclidina) sem cruzamentos, moléculas
  grandes deitadas na horizontal.
