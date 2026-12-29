/* Ferramentas interativas da apostila (sem dependências externas).
   - .quiz[data-resposta=N]   : múltipla escolha com explicação (.quiz-exp)
   - .matriz[data-config]     : matriz de SAR com interruptores estruturais
   - .calc-ion[data-farmacos] : ionização × pH (Henderson–Hasselbalch)
   - div.revelar table        : tabela "preveja e confira"                      */
(function () {
  "use strict";
  const pronto = (fn) => document.readyState !== "loading" ? fn() : document.addEventListener("DOMContentLoaded", fn);

  /* ---------------- quiz ---------------- */
  function quizzes() {
    const qs = [...document.querySelectorAll("div.quiz")];
    if (!qs.length) return;
    let acertos = 0, feitos = 0;
    const placar = document.createElement("div");
    placar.className = "quiz-placar";
    const atualiza = () => placar.textContent = `Quiz: ${acertos}/${feitos} certas · ${qs.length - feitos} restantes`;
    qs.forEach((q) => {
      const certa = parseInt(q.dataset.resposta, 10) - 1;
      const lista = q.querySelector("ul, ol");
      if (!lista) return;
      [...lista.children].forEach((li, i) => {
        const b = document.createElement("button");
        b.type = "button";
        b.innerHTML = `<b>${String.fromCharCode(97 + i)})</b> ` + li.innerHTML;
        li.innerHTML = "";
        li.appendChild(b);
        b.addEventListener("click", () => {
          if (q.classList.contains("respondido")) return;
          q.classList.add("respondido");
          feitos++;
          if (i === certa) { acertos++; b.classList.add("certo"); }
          else {
            b.classList.add("errado");
            lista.children[certa].querySelector("button").classList.add("certo");
          }
          atualiza();
        });
      });
    });
    atualiza();
    document.querySelector("main")?.appendChild(placar);
  }

  /* ---------------- matriz SAR ---------------- */
  function matrizes() {
    document.querySelectorAll("div.matriz[data-config]").forEach((m) => {
      const cfg = JSON.parse(m.dataset.config);
      const ctr = document.createElement("div");
      ctr.className = "controles";
      const estado = cfg.eixos.map(() => 0);
      cfg.eixos.forEach((e, i) => {
        const l = document.createElement("label");
        const c = document.createElement("input");
        c.type = "checkbox";
        c.addEventListener("change", () => { estado[i] = c.checked ? 1 : 0; desenha(); });
        l.appendChild(c);
        l.appendChild(document.createTextNode(e.rotulo));
        ctr.appendChild(l);
      });
      const saida = document.createElement("div");
      saida.className = "saida";
      m.appendChild(ctr);
      m.appendChild(saida);
      function desenha() {
        const cel = cfg.celulas[estado.join("")];
        const barras = (cel.barras || []).map(([rot, v]) =>
          `<div class="rot">${rot}</div><div class="barra"><span style="width:${v}%"></span></div>`).join("");
        saida.innerHTML = `<div>${cel.svg}</div><div><div class="nome">${cel.nome}</div>${barras}<div>${cel.texto}</div></div>`;
      }
      desenha();
    });
  }

  /* ---------------- ionização × pH ---------------- */
  function calcIon() {
    document.querySelectorAll("div.calc-ion[data-farmacos]").forEach((c) => {
      const fs = JSON.parse(c.dataset.farmacos);
      const topo = document.createElement("div");
      topo.className = "ph";
      topo.innerHTML = `<b>pH</b> <input type="range" min="1" max="9" step="0.1" value="7.4">
        <output>7,4</output>
        <button data-ph="1.5">estômago 1,5</button><button data-ph="6.5">intestino 6,5</button>
        <button data-ph="7.4">plasma 7,4</button>`;
      c.appendChild(topo);
      const cab = document.createElement("div");
      cab.className = "linha";
      cab.innerHTML = "<small><b>Fármaco (pKa)</b></small><small>fração NEUTRA (atravessa membranas)</small><small></small>";
      c.appendChild(cab);
      const linhas = fs.map((f) => {
        const l = document.createElement("div");
        l.className = "linha";
        l.innerHTML = `<span>${f.nome} <small>(${f.pka == null ? "N⁺ quaternário" : f.pka.toString().replace(".", ",")})</small></span>
          <div class="trilho"><span></span></div><span class="v"></span>`;
        c.appendChild(l);
        return [f, l];
      });
      const r = topo.querySelector("input"), o = topo.querySelector("output");
      function calcula() {
        const ph = parseFloat(r.value);
        o.textContent = ph.toFixed(1).replace(".", ",");
        linhas.forEach(([f, l]) => {
          const neutra = f.pka == null ? 0 : 100 / (1 + Math.pow(10, f.pka - ph));
          l.querySelector(".trilho span").style.width = neutra + "%";
          l.querySelector(".v").textContent = (neutra < 0.1 && f.pka != null ? "<0,1" : neutra.toFixed(1).replace(".", ",")) + " %";
        });
      }
      r.addEventListener("input", calcula);
      topo.querySelectorAll("button").forEach((b) => b.addEventListener("click", () => { r.value = b.dataset.ph; calcula(); }));
      calcula();
    });
  }

  /* ---------------- tabela preveja-e-confira ---------------- */
  function revelar() {
    document.querySelectorAll("div.revelar table").forEach((t) => {
      t.classList.add("revelar");
      t.querySelectorAll("tbody tr").forEach((tr) => {
        [...tr.children].slice(1).forEach((td) => {
          td.classList.add("oculto");
          td.addEventListener("click", () => td.classList.remove("oculto"), { once: true });
        });
      });
    });
  }

  pronto(() => { quizzes(); matrizes(); calcIon(); revelar(); });
})();

/* ===================== widgets adicionais ===================== */
(function () {
  "use strict";
  const pronto = (fn) => document.readyState !== "loading" ? fn() : document.addEventListener("DOMContentLoaded", fn);
  const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));

  /* --- explorador de subtipos de receptor --- */
  function subtipos() {
    document.querySelectorAll("div.subtipos[data-config]").forEach((el) => {
      const cfg = JSON.parse(el.dataset.config);
      const abas = document.createElement("div");
      abas.className = "st-abas";
      const painel = document.createElement("div");
      painel.className = "st-painel";
      cfg.itens.forEach((it, i) => {
        const b = document.createElement("button");
        b.type = "button";
        b.innerHTML = esc(it.nome);
        b.addEventListener("click", () => mostra(i));
        abas.appendChild(b);
      });
      el.appendChild(abas);
      el.appendChild(painel);
      function mostra(i) {
        [...abas.children].forEach((b, j) => b.classList.toggle("ativa", i === j));
        const it = cfg.itens[i];
        painel.style.setProperty("--st-cor", it.cor || "#1f5fbf");
        painel.innerHTML = `
          <div class="st-cadeia">${it.cadeia.map((p) => `<span>${esc(p)}</span>`).join('<i aria-hidden="true">→</i>')}</div>
          <div class="st-grade">
            <div><h5>Onde está</h5><p>${esc(it.onde)}</p></div>
            <div><h5>O que faz quando ativado</h5><p>${esc(it.efeito)}</p></div>
            <div><h5>Fármacos que mexem aqui</h5><p>${esc(it.farmacos)}</p></div>
            <div class="st-adv"><h5>⚠️ Efeito adverso quando o fármaco erra o alvo</h5><p>${esc(it.adverso)}</p></div>
          </div>`;
      }
      mostra(0);
    });
  }

  /* --- sinapse colinérgica clicável --- */
  function sinapses() {
    document.querySelectorAll("div.sinapse[data-config]").forEach((el) => {
      const cfg = JSON.parse(el.dataset.config);
      const info = el.querySelector(".sin-info") || (() => {
        const d = document.createElement("div"); d.className = "sin-info"; el.appendChild(d); return d;
      })();
      const alvos = [...el.querySelectorAll("[data-etapa]")];
      function mostra(id) {
        const e = cfg.etapas[id];
        if (!e) return;
        alvos.forEach((a) => a.classList.toggle("ativo", a.dataset.etapa === id));
        info.innerHTML = `<h5>${esc(e.titulo)}</h5><p>${esc(e.texto)}</p>` +
          (e.farmaco ? `<p class="sin-farmaco"><b>Fármacos aqui:</b> ${esc(e.farmaco)}</p>` : "");
      }
      alvos.forEach((a) => {
        a.setAttribute("tabindex", "0");
        a.addEventListener("click", () => mostra(a.dataset.etapa));
        a.addEventListener("keydown", (ev) => { if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); mostra(a.dataset.etapa); } });
      });
      mostra(Object.keys(cfg.etapas)[0]);
    });
  }

  /* --- mecanismo passo a passo --- */
  function mecanismos() {
    document.querySelectorAll("div.mecanismo[data-config]").forEach((el) => {
      const cfg = JSON.parse(el.dataset.config);
      let i = 0;
      const trilha = document.createElement("div"); trilha.className = "mec-trilha";
      const fig = document.createElement("div"); fig.className = "mec-fig";
      const txt = document.createElement("div"); txt.className = "mec-txt";
      const nav = document.createElement("div"); nav.className = "mec-nav";
      nav.innerHTML = '<button type="button" data-d="-1">← anterior</button><span class="mec-pos"></span><button type="button" data-d="1">próximo →</button>';
      cfg.passos.forEach((p, j) => {
        const b = document.createElement("button");
        b.type = "button"; b.innerHTML = `<b>${j + 1}</b> ${esc(p.rotulo)}`;
        b.addEventListener("click", () => mostra(j));
        trilha.appendChild(b);
      });
      el.append(trilha, fig, txt, nav);
      nav.querySelectorAll("button").forEach((b) =>
        b.addEventListener("click", () => mostra(i + parseInt(b.dataset.d, 10))));
      function mostra(j) {
        i = Math.max(0, Math.min(cfg.passos.length - 1, j));
        const p = cfg.passos[i];
        [...trilha.children].forEach((b, k) => b.classList.toggle("ativa", k === i));
        fig.innerHTML = `<img src="${esc(p.img)}" alt="${esc(p.rotulo)}">`;
        txt.innerHTML = `<h5>${esc(p.rotulo)}</h5><p>${p.texto}</p>` +
          (p.eletrons ? `<p class="mec-e"><b>Os elétrons:</b> ${esc(p.eletrons)}</p>` : "");
        nav.querySelector(".mec-pos").textContent = `${i + 1} / ${cfg.passos.length}`;
      }
      mostra(0);
    });
  }

  /* --- casos clínicos: revela a resolução --- */
  function casos() {
    document.querySelectorAll("div.caso").forEach((c, i) => {
      const n = document.createElement("div");
      n.className = "caso-n";
      n.textContent = "Caso " + (i + 1);
      c.prepend(n);
    });
  }

  pronto(() => { subtipos(); sinapses(); mecanismos(); casos(); });
})();

/* ---- faixa de narração por seção -------------------------------------
   <div class="faixa" data-faixa="04" data-min="7"></div> procura o arquivo
   audio/faixa-04.mp3 ao lado da página. Enquanto o arquivo não existir, o
   bloco permanece oculto: a página funciona igual, com ou sem narração. */
(function () {
  function montar(el) {
    var n = el.getAttribute("data-faixa");
    if (!n) return;
    var min = el.getAttribute("data-min");
    var a = document.createElement("audio");
    a.controls = true;
    a.preload = "metadata";
    a.src = (el.getAttribute("data-dir") || "audio/") + "faixa-" + n + ".mp3";
    var ico = document.createElementNS("http://www.w3.org/2000/svg", "svg");
    ico.setAttribute("class", "fx-ico");
    ico.setAttribute("viewBox", "0 0 24 24");
    ico.innerHTML = '<path fill="currentColor" d="M12 3a7 7 0 0 0-7 7v4a3 3 0 0 0 3 3h1v-6H7v-1a5 5 0 0 1 10 0v1h-2v6h1a3 3 0 0 0 3-3v-4a7 7 0 0 0-7-7z"/>';
    var t = document.createElement("div");
    t.className = "fx-txt";
    t.innerHTML = "<b>Ouvir esta seção</b>" + (min ? "narração de cerca de " + min + " min" : "narração");
    el.appendChild(ico); el.appendChild(t); el.appendChild(a);
    a.addEventListener("error", function () { el.classList.remove("ok"); });
    a.addEventListener("loadedmetadata", function () { el.classList.add("ok"); });
    // o arquivo só é buscado agora, uma vez, para decidir se o bloco aparece
    fetch(a.src, { method: "HEAD" })
      .then(function (r) { if (r.ok) el.classList.add("ok"); })
      .catch(function () {});
  }
  function iniciar() {
    var fs = document.querySelectorAll(".faixa[data-faixa]");
    for (var i = 0; i < fs.length; i++) montar(fs[i]);
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", iniciar);
  else iniciar();
})();
