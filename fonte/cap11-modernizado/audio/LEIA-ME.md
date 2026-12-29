# Narração do capítulo 11 — roteiros para o sintetizador de voz

Quinze faixas, uma por seção da página. Os textos estão em `roteiros/`, em `.txt` puro,
codificação UTF-8, sem marcação nenhuma.

## Como usar

1. Abra o `.txt` da faixa. **Narre apenas o que está entre as marcas
   `[TEXTO PARA O SINTETIZADOR — começa aqui]` e `[TEXTO PARA O SINTETIZADOR — termina aqui]`.**
   O cabeçalho e o bloco de referências do fim não devem ser lidos em voz alta.
2. Gere o áudio e salve com o nome exato da tabela abaixo, em MP3.
3. Devolva os arquivos. Eu coloco a pasta `audio/` no repositório e ligo cada faixa à sua
   seção da página.

## Nomes dos arquivos de áudio

| Roteiro | Arquivo de áudio | Seção da página |
|---|---|---|
| `01-abertura.txt` | `faixa-01.mp3` | topo do capítulo |
| `02-historia.txt` | `faixa-02.mp3` | Do ópio à morfina |
| `03-farmacoforo.txt` | `faixa-03.mp3` | O farmacóforo opioide |
| `04-receptor-mu.txt` | `faixa-04.mp3` | O alvo, em nível atômico |
| `05-rea-posicoes-3-e-6.txt` | `faixa-05.mp3` | REA 1 — posições 3 e 6 |
| `06-rea-tebaina.txt` | `faixa-06.mp3` | REA 2 — família da tebaína |
| `07-nitrogenio-interruptor.txt` | `faixa-07.mp3` | REA 3 — o nitrogênio |
| `08-escada-degraus-1-a-3.txt` | `faixa-08.mp3` | REA 4 — degraus 1 a 3 |
| `09-escada-degraus-4-e-5.txt` | `faixa-09.mp3` | REA 4 — degraus 4 e 5 |
| `10-fentanila.txt` | `faixa-10.mp3` | Fentanila: por que cem vezes |
| `11-orvinois-buprenorfina.txt` | `faixa-11.mp3` | Orvinóis e buprenorfina |
| `12-antagonistas.txt` | `faixa-12.mp3` | Antagonistas e a ideia de receptor |
| `13-pamoras.txt` | `faixa-13.mp3` | PAMORAs |
| `14-subtipos-e-futuro.txt` | `faixa-14.mp3` | Seletividade μ/δ/κ e o futuro |
| `15-sete-alavancas.txt` | `faixa-15.mp3` | As sete alavancas e o fechamento |

## Formato recomendado

- **MP3, mono, 48 kbps, 44,1 kHz.** É voz: estéreo e taxas altas só aumentam o arquivo.
  A 48 kbps, uma faixa de 7 minutos fica em torno de 2,5 MB, e as quinze somam cerca de 30 MB.
- Se o sintetizador só exportar WAV, converta antes:
  `ffmpeg -i faixa-01.wav -ac 1 -b:a 48k faixa-01.mp3`
- Velocidade de fala um pouco abaixo do padrão. O texto tem muito termo técnico.

## Como os textos foram escritos para o sintetizador

- Sem símbolos: μ virou "mi", Å virou "angstroms", pKa virou "pê Ká", pH virou "pê agá",
  CYP2D6 virou "CYP dois D seis", β virou "beta".
- Números escritos por extenso quando a leitura automática erraria o caso ou a ordem de
  grandeza ("mil oitocentos e quatro", "três vírgula seis sete angstroms").
- Frases curtas, uma ideia por frase, parágrafos curtos para dar respiração ao sintetizador.
- Nomes próprios estrangeiros aparecem só na forma escrita usual; se a sua voz errar algum
  (Sertürner, Tschudi, Nyswander, Kliewer), me diga qual e eu reescrevo foneticamente.

## Conteúdo

Cada faixa acompanha a seção correspondente da página, com os mesmos números e os mesmos
exemplos, e explica os termos técnicos em vez de supô-los conhecidos. As três ideias
transversais (afinidade ≠ eficácia; a derivada da concentração, não o valor; todo efeito
adverso tem endereço estrutural) são apresentadas na faixa 1 e retomadas nas demais.

## Referências citadas

Quinze referências primárias, listadas ao fim de cada roteiro, fora do trecho narrado.
Todos os DOIs foram resolvidos e conferidos no Crossref; nenhum dos artigos consta como
retratado. Onde um artigo é citado sem ter sido lido na íntegra, o roteiro diz isso
explicitamente no bloco de referências — e as distâncias medidas nas estruturas 8EF5 e 8EF6
não vêm dos artigos, foram calculadas diretamente dos arquivos PDB.
