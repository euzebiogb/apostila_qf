"""Gera as faixas do cap. 1 com o mesmo Kokoro do TTS-pc do Euzebio (pf_dora, pt-br, 1,0x),
replicando as pausas do app (0,22 s por frase, +0,45 s por parágrafo). Saída: MP3 mono 48 kbps."""
import re, sys, time, subprocess, pathlib
import numpy as np, soundfile as sf
from kokoro_onnx import Kokoro
# uso: python gerar_kokoro.py PASTA_DOS_MODELOS [NN ...]  (pasta com kokoro-v1.0.onnx e voices-v1.0.bin)
M = str(pathlib.Path(sys.argv.pop(1))) + "/"
SR, SG, PG = 24000, 0.22, 0.45
AQUI = pathlib.Path(__file__).parent
ROT = AQUI / "roteiros"; OUT = AQUI / "cap1"; OUT.mkdir(exist_ok=True)
k = Kokoro(M + "kokoro-v1.0.onnx", M + "voices-v1.0.bin")
def frases(p):
    return [f for f in re.split(r"(?<=[.!?:])\s+", p.strip()) if re.search(r"\w", f)]
for f in sorted(ROT.glob("*.txt")):
    nn = f.name[:2]
    if len(sys.argv) > 1 and nn not in sys.argv[1:]: continue
    t = f.read_text(encoding="utf-8")
    corpo = t.split("começa aqui]", 1)[1].split("[TEXTO PARA O SINTETIZADOR — termina aqui]")[0]
    paras = [p for p in corpo.split("\n\n") if p.strip()]
    t0 = time.time(); partes = []
    for p in paras:
        for fr in frases(p):
            a, _ = k.create(fr, voice="pf_dora", speed=1.0, lang="pt-br")
            partes += [np.asarray(a, np.float32), np.zeros(int(SR * SG), np.float32)]
        partes.append(np.zeros(int(SR * PG), np.float32))
    audio = np.concatenate(partes)
    wav = OUT / f"faixa-{nn}.wav"; sf.write(wav, audio, SR, subtype="PCM_16")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(wav), "-ac", "1", "-ar", "24000", "-b:a", "48k",
                    "-codec:a", "libmp3lame", str(OUT / f"faixa-{nn}.mp3")], check=True)
    print(nn, f"{len(audio)/SR/60:.2f} min", f"{len(paras)} parágrafos", f"gerado em {time.time()-t0:.0f} s", flush=True)
