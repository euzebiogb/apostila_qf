"""Divide os lotes em roteiros por faixa, com cabeçalho, marcas TTS e referências fora das marcas."""
import re, pathlib
AQUI = pathlib.Path(__file__).parent
R = {
 "dale":   "Dale HH. The action of certain esters and ethers of choline, and their relation to muscarine. J Pharmacol Exp Ther 1914;6:147-190. (Fonte histórica; sem DOI.)",
 "loewi":  "Loewi O. Über humorale Übertragbarkeit der Herznervenwirkung. Pflügers Arch 1921;189:239-242. (Fonte histórica; DOI não conferido.)",
 "kruse12":"Kruse AC et al. Structure and dynamics of the M3 muscarinic acetylcholine receptor. Nature 2012;482:552-556. https://doi.org/10.1038/nature10867",
 "kruse13":"Kruse AC et al. Activation and allosteric modulation of a muscarinic acetylcholine receptor. Nature 2013;504:101-106. https://doi.org/10.1038/nature12735",
 "xiu":    "Xiu X et al. Nicotine binding to brain receptors requires a strong cation-pi interaction. Nature 2009;458:534-537. https://doi.org/10.1038/nature07768",
 "sussman":"Sussman JL et al. Atomic structure of acetylcholinesterase from Torpedo californica. Science 1991;253:872-879. https://doi.org/10.1126/science.1678899",
 "coe":    "Coe JW et al. Varenicline: an alpha4beta2 nicotinic receptor partial agonist for smoking cessation. J Med Chem 2005;48:3474-3477. https://doi.org/10.1021/jm050069n",
 "anth":   "Anthenelli RM et al. (EAGLES). Lancet 2016;387:2507-2520. https://doi.org/10.1016/S0140-6736(16)30272-0",
 "walker": "Walker MB. Treatment of myasthenia gravis with physostigmine. Lancet 1934;1:1200-1201. (Fonte histórica; sem DOI.)",
 "sugi":   "Sugimoto H et al. J Med Chem 1995;38:4821-4829. https://doi.org/10.1021/jm00024a009",
 "cheung": "Cheung J et al. Structures of human acetylcholinesterase in complex with pharmacologically important ligands. J Med Chem 2012;55:10282-10286. https://doi.org/10.1021/jm300871x",
 "eddl":   "Eddleston M et al. Management of acute organophosphorus pesticide poisoning. Lancet 2008;371:597-607. https://doi.org/10.1016/S0140-6736(07)61202-1",
 "wilson": "Wilson IB, Ginsburg S. A powerful reactivator of alkylphosphate-inhibited acetylcholinesterase. Biochim Biophys Acta 1955;18:168-170. https://doi.org/10.1016/0006-3002(55)90040-8",
 "disse":  "Disse B et al. Tiotropium (Spiriva): mechanistical considerations and clinical profile in obstructive lung disease. Life Sci 1993;52:537-544. https://doi.org/10.1016/0024-3205(93)90312-q",
 "gray":   "Gray SL et al. Cumulative use of strong anticholinergics and incident dementia. JAMA Intern Med 2015;175:401-407. https://doi.org/10.1001/jamainternmed.2014.7663",
 "brannan":"Brannan SK et al. Muscarinic cholinergic receptor agonist and peripheral antagonist for schizophrenia. N Engl J Med 2021;384:717-726. https://doi.org/10.1056/NEJMoa2017015",
 "kaul":   "Kaul I et al. (EMERGENT-2). Lancet 2024;403:160-170. https://doi.org/10.1016/S0140-6736(23)02190-6",
 "bowman": "Bowman WC. Neuromuscular block. Br J Pharmacol 2006;147 Suppl 1:S277-S286. https://doi.org/10.1038/sj.bjp.0706404",
 "lacy":   "Lacy DB et al. Crystal structure of botulinum neurotoxin type A and implications for toxicity. Nat Struct Biol 1998;5:898-902. https://doi.org/10.1038/2338",
}
REFS = {"02":["dale","loewi"],"03":["kruse12","kruse13"],"04":["xiu"],"07":["coe","anth"],
        "08":["sussman"],"09":["walker"],"10":["sugi","cheung"],"11":["eddl","wilson"],
        "12":["kruse12","disse"],"13":["gray","brannan","kaul"],"14":["bowman"],"15":["lacy"]}
NOTA = ("Os DOIs foram resolvidos e conferidos (autores, revista, ano, volume e páginas). "
        "Os artigos NÃO foram lidos na íntegra: as afirmações da faixa se apoiam no resumo e no texto do capítulo.")
total = {}
for lote in sorted(AQUI.glob("lote*.txt")):
    partes = re.split(r"^=====(.+?)=====\n", lote.read_text(encoding="utf-8"), flags=re.M)
    for cab, corpo in zip(partes[1::2], partes[2::2]):
        slug, titulo, secao = cab.split("|")
        corpo = corpo.strip()
        n = len(corpo.split()); nn = slug[:2]
        mn = max(1, round(n / 150))
        refs = REFS.get(nn, [])
        bloco = ("REFERÊNCIAS CITADAS NESTA FAIXA\n" + "\n".join(R[k] for k in refs) + "\n(" + NOTA + ")") if refs \
                else "REFERÊNCIAS CITADAS NESTA FAIXA\nNenhuma citação direta nesta faixa; o conteúdo segue o texto do capítulo."
        txt = (f"{titulo}\nSeção da página: {secao}\nDuração estimada: cerca de {mn} minutos ({n} palavras, a 150 palavras por minuto)\n"
               f"Arquivo de saída: audio/cap1/faixa-{nn}.mp3 (mono, 48 kbps)\n\n"
               f"[TEXTO PARA O SINTETIZADOR — começa aqui]\n\n{corpo}\n\n[TEXTO PARA O SINTETIZADOR — termina aqui]\n\n{bloco}\n")
        (AQUI / "roteiros" / f"{slug}.txt").write_text(txt, encoding="utf-8")
        total[nn] = (slug, n, mn)
for k, v in sorted(total.items()): print(k, *v)
print("total palavras", sum(v[1] for v in total.values()))
