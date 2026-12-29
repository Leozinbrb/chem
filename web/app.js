// Interface: guarda o último retrato, manda comandos ao motor e atualiza painéis. Nenhuma conta química aqui.

const $ = (id) => document.getElementById(id);
const el = (tag, attrs = {}, ...kids) => {
  const n = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k.startsWith('on')) n.addEventListener(k.slice(2), v);
    else if (k === 'html') n.innerHTML = v; // só textos fixos deste arquivo e fórmulas escapadas
    else if (v === true) n.setAttribute(k, '');
    else if (v !== false && v != null) n.setAttribute(k, v);
  }
  n.append(...kids.filter((x) => x != null));
  return n;
};
const fmt = (x, d = 1) => (Math.abs(x) < 0.5 * 10 ** -d ? 0 : x).toLocaleString('pt-BR', { minimumFractionDigits: d, maximumFractionDigits: d });
// Quantidades que vão de traço a molar: três algarismos, com potência de dez quando pequenas.
const small = (x) => {
  if (x >= 0.001 && x < 1e4) return x.toLocaleString('pt-BR', { maximumSignificantDigits: 3 });
  const e = Math.floor(Math.log10(x));
  return `${(x / 10 ** e).toLocaleString('pt-BR', { maximumFractionDigits: 1 })}×10<sup>${String(e).replace('-', '−')}</sup>`;
};
const clock = (t) => `${Math.floor(t / 3600)}:${String(Math.floor(t / 60) % 60).padStart(2, '0')}:${String(Math.floor(t) % 60).padStart(2, '0')}`;
const formula = (name) => {
  if (name === 'HOAc' || name === 'HOAc(g)') return 'CH<sub>3</sub>COOH';
  if (name === 'OAc-') return 'CH<sub>3</sub>COO<sup>−</sup>';
  const m = name.replace(/\((aq|g|filme)\)$/, '').match(/^(.*?)(?:([+-])(\d*))?$/);
  const body = m[1].replace(/([A-Za-z)])(\d+)/g, '$1<sub>$2</sub>');
  return body + (m[2] ? `<sup>${m[3]}${m[2] === '-' ? '−' : '+'}</sup>` : '');
};
const ICON = {
  play: '<svg viewBox="0 0 18 18" aria-hidden="true"><path d="M4 2.5v13l11-6.5z"/></svg>',
  pause: '<svg viewBox="0 0 18 18" aria-hidden="true"><path d="M3.5 2.5h4v13h-4zM10.5 2.5h4v13h-4z"/></svg>',
  bequer: '<svg viewBox="0 0 46 56" aria-hidden="true"><path d="M8 8c3 1 4 3 4 6v32c0 3 1 4 4 4h16c3 0 4-1 4-4V8H8zM12 30h24M28 20h8M28 38h8"/></svg>',
  erlenmeyer: '<svg viewBox="0 0 46 56" aria-hidden="true"><path d="M16 5h14M18 5v16L6 46c-1 3 0 4 3 4h28c3 0 4-1 3-4L28 21V5M12 34h22"/></svg>',
  balao: '<svg viewBox="0 0 46 56" aria-hidden="true"><path d="M17 5h12M19 5v14a16 16 0 1 0 8 0V5M8 36h30"/></svg>',
  condensador: '<svg viewBox="0 0 46 56" aria-hidden="true"><path d="M21 3v8c-4 4-4 7 0 11-4 4-4 7 0 11-4 4-4 7 0 11v9M25 3v8c4 4 4 7 0 11 4 4 4 7 0 11 4 4 4 7 0 11v9M13 10h20v35H13zM33 40h7M13 15H6"/></svg>',
};
const KINDS = { bequer: 'Béquer', erlenmeyer: 'Erlenmeyer', balao: 'Balão', condensador: 'Condensador' };
const SHORT = { bequer: 'Béq', erlenmeyer: 'Erl', balao: 'Bal', condensador: 'Con' };
const PIPES = { gas: 'Tubo de gás', bubbler: 'Borbulhador', siphon: 'Sifão', reflux: 'Condensador' };

// ---------- estado ----------

const scene = new Scene($('scene'));
const ui = {
  running: true, speed: 1, snap: { t: 0, items: [], pipes: [], events: [], focus: null },
  places: new Map(), names: new Map(), counts: {}, hist: new Map(), log: [], chosen: null, tab: 'solutions', filter: null,
  silent: 0, ready: false, crashed: false,
};
const item = (id) => scene.items.get(id);
const selected = () => (scene.selected == null ? null : item(scene.selected));

// ---------- motor ----------

const engineBytes = (() => {
  const s = atob($('wasm').textContent.trim());
  return Uint8Array.from(s, (c) => c.charCodeAt(0));
})();
let send, worker = null;
const waiting = new Map();
let tag = 0;
function boot() {
  const onmessage = (m) => receive(m);
  const inline = () => { const h = engine(onmessage); send = h; };
  try {
    const url = URL.createObjectURL(new Blob([`onmessage=(h=>e=>h(e.data))((${engine})(m=>postMessage(m)))`], { type: 'text/javascript' }));
    const w = (worker = new Worker(url));
    w.onmessage = (e) => onmessage(e.data);
    w.onerror = () => { if (!ui.ready && w === worker) { worker = null; inline(); send({ type: 'load', wasm: engineBytes, seed: seed() }); } };
    send = (m) => w.postMessage(m);
  } catch { inline(); }
  send({ type: 'load', wasm: engineBytes, seed: seed() });
}
const seed = () => (Math.random() * 2 ** 32) >>> 0;
const run = () => { send({ type: 'run', running: ui.running, speed: ui.speed }); scene.moving = ui.running; };

// Manda comandos em ordem; a promessa traz as respostas. Erros viram aviso na tela.
function act(...lines) {
  return new Promise((done) => {
    waiting.set(++tag, done);
    send({ type: 'cmd', lines, tag });
  });
}

function receive(m) {
  // Entre pedir uma bancada nova e ela ficar pronta ainda chegam retratos da antiga.
  if (m.type === 'snap') { if (ui.ready) take(m.snap); }
  else if (m.type === 'reply') {
    const bad = m.out.find((r) => !r.ok);
    if (m.tag && !bad) $('toast').hidden = true;
    if (bad) toast(bad.err[0].toUpperCase() + bad.err.slice(1) + '.');
    waiting.get(m.tag)?.(m.out);
    waiting.delete(m.tag);
  } else if (m.type === 'ready') {
    ui.ready = true;
    ui.silent = 0;
    ui.catalog = m.catalog;
    renderShelf();
    run();
    ui.onready?.();
    ui.onready = null;
  } else if (m.type === 'load') {
    $('late').hidden = !m.late;
    ui.busy = m.busy;
  } else if (m.type === 'crash') {
    crash(m.message);
  }
}

function take(s) {
  ui.snap = s;
  ui.silent = 0;
  for (const d of s.items) {
    if (ui.names.has(d.id)) continue;
    const n = (ui.counts[d.kind] = (ui.counts[d.kind] || 0) + 1);
    ui.names.set(d.id, n);
  }
  scene.update(s);
  for (const [id, it] of scene.items) {
    if (it.name) continue;
    const n = ui.names.get(id);
    it.name = `${KINDS[it.d.kind]} ${n}`;
    it.short = `${SHORT[it.d.kind]}${n}`;
    if (it.d.on == null) {
      it.x = Infinity;
      it.x = ui.places.get(id) ?? scene.freeSpot();
    }
  }
  if (scene.cam.auto) scene.fit();
  if (scene.selected != null && !item(scene.selected)) select(null);
  s.events.forEach(announce);
  record(s);
  $('empty').hidden = s.items.length > 0 || !ui.ready;
  $('clock').textContent = clock(s.t);
  ui.stale = true;
}

const GAUGE = (v) => `${fmt(Math.abs(v), 2)} bar`;
const EVENTS = {
  rolha: (n, v) => `A rolha do ${n} saltou a ${GAUGE(v)} acima do ar.`,
  pressao: (n, v) => `${n} quebrou por excesso de pressão, ${GAUGE(v)} acima do ar.`,
  implosao: (n, v) => `${n} implodiu: a pressão ficou ${GAUGE(v)} abaixo do ar.`,
  termico: (n) => `${n} quebrou pela diferença de temperatura no vidro.`,
  transbordo: (n) => `${n} transbordou.`,
  succao: (n) => `O líquido foi sugado para ${n} pelo tubo de gás.`,
};
function announce(e) {
  const n = item(e.id)?.name ?? 'Recipiente';
  const bad = ['pressao', 'implosao', 'termico'].includes(e.kind);
  const li = el('li', { class: bad ? 'bad' : null }, el('time', {}, clock(e.t)), EVENTS[e.kind](n, e.value));
  const log = $('log');
  log.append(li);
  while (log.children.length > (innerWidth < 640 ? 1 : 4)) log.firstChild.remove();
  setTimeout(() => li.remove(), 14000);
}
let toastTimer;
function toast(text) {
  $('toast').textContent = text;
  $('toast').hidden = false;
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => { $('toast').hidden = true; }, 5000);
}

// Histórico por recipiente. Quando enche, joga fora um ponto sim, outro não, e passa a guardar mais espaçado.
function record(s) {
  for (const d of s.items) {
    if (!['ok', 'parado'].includes(d.state)) continue;
    let h = ui.hist.get(d.id);
    if (!h) ui.hist.set(d.id, (h = { step: 0.1, rows: [] }));
    const last = h.rows[h.rows.length - 1];
    if (last && s.t - last.t < h.step) continue;
    h.rows.push({ t: s.t, T: d.T, P: d.P, pH: d.pH, mL: d.mL });
    if (h.rows.length > 600) {
      h.rows = h.rows.filter((_, i) => i % 2 === 0);
      h.step *= 2;
    }
  }
}

// ---------- barra ----------

function setRunning(v) {
  ui.running = v;
  $('play').innerHTML = v ? ICON.pause : ICON.play;
  $('play').setAttribute('aria-label', v ? 'Pausar' : 'Continuar');
  run();
}
function segmented(node, options, get, set) {
  node.replaceChildren(...options.map(([v, label]) => el('button', { type: 'button', role: 'radio', 'data-v': v, onclick: () => set(v) }, label)));
  node.refresh = () => {
    const cur = String(get());
    for (const b of node.children) {
      const on = b.dataset.v === cur;
      if (b.getAttribute('aria-checked') !== String(on)) b.setAttribute('aria-checked', on);
      b.tabIndex = on ? 0 : -1;
    }
    if (![...node.children].some((b) => b.tabIndex === 0)) node.firstChild.tabIndex = 0;
  };
  node.onkeydown = (e) => {
    const step = { ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 }[e.key];
    if (!step) return;
    e.preventDefault();
    const l = [...node.children], k = (l.indexOf(document.activeElement) + step + l.length) % l.length;
    l[k].focus();
    l[k].click();
  };
  node.refresh();
}

function crash(message) {
  ui.crashed = true;
  $('crash-detail').textContent = message;
  $('crash').hidden = false;
}

function reset(then) {
  const broken = ui.crashed;
  Object.assign(ui, { places: new Map(), names: new Map(), counts: {}, hist: new Map(), crashed: false, ready: false, silent: 0 });
  waiting.clear();
  ui.snap = { t: 0, items: [], pipes: [], events: [], focus: null };
  scene.items.clear();
  scene.pipes = [];
  scene.cam.auto = true;
  $('crash').hidden = true;
  $('log').replaceChildren();
  $('clock').textContent = clock(0);
  select(null);
  ui.onready = then;
  if (broken) { // o motor pode estar preso num cálculo: troca por outro
    worker?.terminate();
    boot();
    run();
  } else send({ type: 'reset', seed: seed() });
  $('empty').hidden = false;
}

// Montagens: lugares na bancada (m) e os comandos que as montam. Os números são a ordem de criação.
const PRESETS = [
  {
    name: 'Efervescência: aberto, rolha e travado', about: 'A mesma mistura em três frascos. Só um deles quebra.', select: 2,
    at: { 0: -0.13, 1: 0, 2: 0.13 },
    cmds: [0, 1, 2].flatMap((i) => [`add erlenmeyer boro 0`, `solution ${i} hcl 100 0.5 25`, `solid ${i} NaHCO3 4.2 0.2 0`]).concat(['close 1 stopper', 'close 2 clamp']),
  },
  {
    name: 'Titulação de vinagre', about: 'Ácido acético com fenolftaleína. Selecione o Erlenmeyer e despeje soda aos poucos.', select: 0, dose: ['naoh', { ml: 5, m: 0.5 }],
    at: { 0: 0 }, cmds: ['add erlenmeyer boro 0', 'solution 0 hoac 100 0.1 25', 'indicator 0 fenolftaleina', 'stir 0 0.6'],
  },
  {
    name: 'Zinco em cloreto de cobre', about: 'O azul some e o cobre se deposita sobre o zinco.', select: 0, speed: 10,
    at: { 0: 0 }, cmds: ['add bequer boro 0', 'solution 0 cucl2 150 0.1 25', 'solid 0 Zn 3 1.5 0', 'stir 0 0.5'],
  },
  {
    name: 'Refluxo', about: 'Água ferve no balão, condensa e volta. Corte a água do condensador e veja o vapor escapar.', select: 0, speed: 10,
    at: { 0: 0 }, cmds: ['add balao boro 0', 'solution 0 nacl 120 0.1 25', 'condenser 0', 'heat 0 300'],
  },
  {
    name: 'Sucção reversa', about: 'Vapor borbulha em água fria. Quando ferver, desligue o aquecimento.', select: 0, speed: 10,
    at: { 0: -0.08, 1: 0.08 },
    cmds: ['add balao boro 0', 'solution 0 agua 80 0 25', 'add bequer boro 0', 'solution 1 agua 200 0 10', 'tube bubbler 0 1 0', 'close 0 clamp', 'heat 0 250'],
  },
  {
    name: 'Sifão', about: 'O tubo cheio leva a água do béquer alto para o baixo.', select: 0,
    at: { 0: -0.08, 1: 0.08 },
    cmds: ['add bequer boro 0.2', 'solution 0 cucl2 220 0.05 25', 'add bequer boro 0', 'solution 1 agua 30 0 25', 'tube siphon 0 1 0', 'prime 0'],
  },
  {
    name: 'Bancada cheia', about: 'Seis recipientes funcionando juntos, a 10×.', select: 0, speed: 10,
    at: { 0: -0.3, 1: -0.18, 2: -0.05, 4: 0.08, 5: 0.2 },
    cmds: [
      'add erlenmeyer boro 0', 'solution 0 hcl 100 0.5 25', 'solid 0 CaCO3 5 5 0', 'add bequer boro 0', 'solution 1 caoh2 150 0.02 25', 'tube bubbler 0 1 0',
      'add balao boro 0', 'solution 2 nacl 100 0.1 25', 'condenser 2', 'heat 2 300', 'add bequer boro 0', 'solution 4 cucl2 150 0.1 25', 'solid 4 Zn 3 1.5 0', 'stir 4 0.5',
      'add erlenmeyer boro 0', 'solution 5 hcl 120 1 25', 'solid 5 CaCO3 8 3 0', 'indicator 5 bromotimol',
    ],
  },
];
function openPreset(p) {
  $('presets').hidePopover?.();
  reset(async () => {
    for (const [id, x] of Object.entries(p.at)) ui.places.set(+id, x);
    ui.speed = p.speed ?? 1;
    $('speed').refresh();
    setRunning(true);
    await act(...p.cmds);
    scene.fit(true);
    select(p.select);
    if (p.dose) chooseReagent(p.dose[0], p.dose[1]);
  });
}

// ---------- prateleira ----------

const REAGENTS = () => (ui.tab === 'solids' ? ui.catalog.solids : ui.catalog.solutions);
const SOLUTION_FORMULA = {
  agua: 'H2O', hcl: 'HCl', naoh: 'NaOH', hoac: 'HOAc', nh3: 'NH3', naoac: null, nacl: 'NaCl', na2co3: 'Na2CO3', nahco3: 'NaHCO3',
  nh4cl: 'NH4Cl', cacl2: 'CaCl2', caoh2: 'Ca(OH)2', cucl2: 'CuCl2', zncl2: 'ZnCl2', alcl3: 'AlCl3',
};
const formulaOf = (r) => (r.mw ? formula(r.key) : SOLUTION_FORMULA[r.key] ? formula(SOLUTION_FORMULA[r.key]) : 'CH<sub>3</sub>COONa');

function setTab(t) {
  for (const k of ['glass', 'solutions', 'solids']) {
    $(`tab-${k}`).setAttribute('aria-selected', k === t);
    $(`tab-${k}`).tabIndex = k === t ? 0 : -1;
  }
  $('pane-glass').hidden = t !== 'glass';
  $('pane-reagents').hidden = t === 'glass';
  if (t !== 'glass') {
    $('pane-reagents').setAttribute('aria-labelledby', `tab-${t}`);
    if (t !== ui.tab) ui.chosen = null;
    ui.tab = t;
    renderReagents();
  }
}

function renderShelf() {
  $('glassware').replaceChildren(...Object.entries(KINDS).map(([k, name]) =>
    el('button', { type: 'button', 'data-kind': k, onclick: () => addVessel(k), html: ICON[k] }, el('span', {}, name))));
  $('elements').replaceChildren(...['H', 'C', 'N', 'O', 'Na', 'Al', 'Cl', 'Ca', 'Cu', 'Zn'].map((e) =>
    el('button', { type: 'button', 'aria-pressed': 'false', onclick: () => { ui.filter = ui.filter === e ? null : e; renderReagents(); } }, e)));
  renderReagents();
}

function renderReagents() {
  if (!ui.catalog) return;
  for (const b of $('elements').children) b.setAttribute('aria-pressed', b.textContent === ui.filter);
  const list = REAGENTS().filter((r) => !ui.filter || r.el.includes(ui.filter));
  $('reagents').replaceChildren(...list.map((r) => el('li', {},
    el('button', { type: 'button', 'aria-pressed': ui.chosen === r.key, onclick: () => chooseReagent(r.key) },
      r.rgb ? el('i', { class: 'swatch', style: `background:rgb(${r.rgb})` }) : null, r.name, el('span', { class: 'formula', html: formulaOf(r) })))));
  if (!list.length) $('reagents').append(el('li', { class: 'none' }, `Nenhum reagente desta aba contém ${ui.filter}.`));
  renderDose();
}

function chooseReagent(key, preset) {
  const solid = ui.catalog.solids.some((r) => r.key === key);
  setTab(solid ? 'solids' : 'solutions');
  ui.chosen = key;
  ui.preset = preset;
  if (!REAGENTS().some((r) => r.key === key && (!ui.filter || r.el.includes(ui.filter)))) ui.filter = null;
  renderReagents();
}

const CONFIDENCE = { medida: 'medida', correlacionada: 'típica da classe', estimada: 'estimada' };
function renderDose() {
  const f = $('dose'), r = REAGENTS().find((x) => x.key === ui.chosen);
  f.hidden = !r;
  if (!r) return;
  const number = (name, label, value, min, max, step) =>
    el('label', { class: 'field' }, label, el('input', { type: 'number', name, value, min, max, step, required: true, inputmode: 'decimal' }));
  const v = ui.preset || {};
  ui.preset = null;
  f.replaceChildren(el('h3', {}, r.name, el('button', { type: 'button', class: 'btn swap', onclick: () => { ui.chosen = null; renderReagents(); } }, 'Trocar')));
  if (r.mw) {
    f.append(number('g', 'Massa (g)', v.g ?? 2, 0.01, 100, 'any'),
      el('label', { class: 'field' }, 'Forma', el('select', { name: 'mm' },
        ...[['0.05', 'Pó fino, 0,05 mm'], ['0.2', 'Pó, 0,2 mm'], ['1.5', 'Grânulos, 1,5 mm'], ['5', 'Lascas, 5 mm']].map(([x, t]) => el('option', { value: x, selected: x === (r.metal ? '1.5' : '0.2') }, t)))));
    if (r.metal && r.key !== 'Cu') {
      f.append(el('label', { class: 'field wide' }, 'Pureza', el('select', { name: 'cu' },
        ...[['0', 'Puro'], ['0.01', 'Com cobre em 1% da superfície'], ['0.1', 'Com cobre em 10% da superfície']].map(([x, t]) => el('option', { value: x }, t)))));
    }
    if (r.conf) f.append(el('small', { class: 'wide' }, `Velocidade de reação ${CONFIDENCE[r.conf]}.`));
  } else {
    f.append(number('ml', 'Volume (mL)', v.ml ?? 50, 0.1, 1000, 'any'), number('t', 'Temperatura (°C)', 25, 0, 100, 'any'));
    if (r.max > 0) f.append(el('div', { class: 'wide' }, number('m', `Concentração (mol/kg, até ${r.max.toLocaleString('pt-BR')})`, v.m ?? Math.min(0.1, r.max), 0, r.max, 'any')));
  }
  f.append(el('button', { class: 'btn primary wide', id: 'dose-go' }));
  refreshDose();
}
function refreshDose() {
  const b = $('dose-go');
  if (!b) return;
  const it = selected(), f = it && it.d.kind === 'condensador' && it.d.on != null ? item(it.d.on) : it;
  const text = !it ? 'Selecione um recipiente' : f.d.state === 'quebrado' ? `${f.name} está quebrado` : `Despejar no ${f.name}`;
  b.disabled = !f || f.d.state === 'quebrado';
  if (b.textContent !== text) b.textContent = text;
}
$('dose').addEventListener('submit', (e) => {
  e.preventDefault();
  const v = Object.fromEntries(new FormData(e.target)), id = scene.selected;
  if (id == null) return;
  act('g' in v ? `solid ${id} ${ui.chosen} ${v.g} ${v.mm} ${v.cu ?? 0}` : `solution ${id} ${ui.chosen} ${v.ml} ${v.m ?? 0} ${v.t}`);
});

async function addVessel(kind) {
  let out;
  if (kind === 'condensador') {
    if (scene.selected == null) return toast('Selecione antes o balão ou o Erlenmeyer que vai receber o condensador.');
    out = await act(`condenser ${scene.selected}`);
    scene.fit();
  } else {
    out = await act(`add ${kind} ${$('glass').value} 0 ${$('unbreakable').checked ? 'inquebravel' : ''}`);
  }
  if (out[0]?.ok && kind !== 'condensador') select(out[0].id);
}

// ---------- recipiente selecionado ----------

function select(id) {
  if (id != null && !item(id)) { ui.want = id; id = null; } else ui.want = null;
  const changed = scene.selected !== id;
  scene.selected = id;
  if (changed || id == null) {
    if (send) send({ type: 'cmd', lines: [`focus ${id ?? '-'}`], tag: 0 });
    buildDetail();
  }
  ui.stale = true;
  refreshDose();
}

let parts = {};
function slider(label, min, max, step, show, cmd) {
  const out = el('output'), input = el('input', { type: 'range', min, max, step });
  let hold = 0;
  const go = () => { hold = performance.now(); out.textContent = show(+input.value); act(cmd(+input.value)); };
  input.addEventListener('input', go);
  const node = el('label', { class: 'slide' }, label, out, input);
  node.set = (v, disabled = false) => {
    input.disabled = disabled;
    if (performance.now() - hold < 700) return; // a pessoa está mexendo
    if (Math.abs(+input.value - v) > step / 2) input.value = v;
    const t = show(v);
    if (out.textContent !== t) out.textContent = t;
  };
  return node;
}

function buildDetail() {
  const id = scene.selected, it = selected(), box = $('detail');
  $('none').hidden = !!it;
  box.hidden = !it;
  parts = {};
  if (!it) return box.replaceChildren();
  const p = parts, cond = it.d.kind === 'condensador';
  p.notice = el('p', { class: 'notice', role: 'status', hidden: true });
  p.read = el('dl', { class: 'readings' });
  p.meter = el('div', {}, el('div', { class: 'meter-row' }, 'Esforço no vidro ou na rolha', el('b')), el('div', { class: 'meter', role: 'meter', 'aria-label': 'Esforço no vidro ou na rolha', 'aria-valuemin': 0, 'aria-valuemax': 100 }, el('i')));
  p.controls = el('section', { class: 'group' }, el('h3', {}, 'Controles'));
  if (cond) {
    p.cool = slider('Água de resfriamento', 0, 20, 1, (v) => (v ? `${v} g/s` : 'desligada'), (v) => `cool ${id} ${v}`);
    p.controls.append(p.cool);
  } else {
    p.heat = slider('Aquecimento', 0, 500, 10, (v) => (v ? `${v} W` : 'desligado'), (v) => `heat ${id} ${v}`);
    p.stir = slider('Agitação', 0, 1, 0.05, (v) => `${Math.round(v * 100)}%`, (v) => `stir ${id} ${v}`);
    p.lift = slider('Altura do suporte', 0, 0.5, 0.05, (v) => `${Math.round(v * 100)} cm`, (v) => `lift ${id} ${v}`);
    p.lid = el('div', { class: 'seg', role: 'radiogroup', 'aria-label': 'Tampa' });
    segmented(p.lid, [['open', 'Aberto'], ['stopper', 'Rolha'], ['clamp', 'Travado']], () => item(id)?.d.lid, (v) => act(`close ${id} ${v}`));
    p.dye = el('select', { onchange: (e) => act(`indicator ${id} ${e.target.value}`) },
      ...[['nenhum', 'Nenhum'], ['fenolftaleina', 'Fenolftaleína'], ['bromotimol', 'Azul de bromotimol'], ['metila', 'Alaranjado de metila']].map(([v, t]) => el('option', { value: v }, t)));
    p.controls.append(p.lid, p.heat, p.stir, p.lift, el('label', { class: 'field' }, 'Indicador de pH', p.dye));
    p.target = el('select', { onchange: refreshLinks });
    p.ml = el('input', { type: 'number', min: 0.1, max: 330, step: 'any', value: 50, inputmode: 'decimal' });
    const link = (kind, t) => el('button', { type: 'button', class: 'btn', onclick: () => act(`tube ${kind} ${id} ${p.target.value} ${p.check.checked ? 1 : 0}`) }, t);
    p.check = el('input', { type: 'checkbox' });
    p.links = el('section', { class: 'group' }, el('h3', {}, 'Ligar a outro recipiente'),
      el('label', { class: 'field' }, 'Destino', p.target),
      el('div', { class: 'pour' }, el('label', { class: 'field' }, 'Volume (mL)', p.ml), el('button', { type: 'button', class: 'btn', onclick: () => +p.ml.value > 0 && act(`pour ${id} ${p.target.value} ${+p.ml.value}`) }, 'Verter')),
      el('div', { class: 'pair' }, link('bubbler', 'Borbulhar gás'), link('gas', 'Juntar os gases')),
      el('button', { type: 'button', class: 'btn', onclick: () => siphon(id, +p.target.value) }, 'Sifão'),
      el('label', { class: 'check' }, p.check, 'Com válvula de retenção no tubo de gás'));
  }
  p.pipes = el('ul', { class: 'pipes' });
  p.pipeBox = el('section', { class: 'group' }, el('h3', {}, 'Tubos deste recipiente'), p.pipes);
  p.charts = ['T', 'P', 'pH'].map((k) => chart(k, id));
  p.chartBox = el('section', { class: 'group' }, el('h3', {}, 'Histórico'), ...p.charts.map((c) => c.node),
    el('button', { type: 'button', class: 'btn', onclick: () => download(id) }, 'Baixar a tabela (CSV)'));
  p.compo = el('div');
  box.replaceChildren(p.notice, p.read, p.meter, p.controls, ...(p.links ? [p.links] : []), p.pipeBox, p.chartBox,
    el('section', { class: 'group' }, el('h3', {}, 'Composição'), p.compo),
    el('button', { type: 'button', class: 'btn danger', onclick: () => act(`remove ${id}`) }, 'Retirar da bancada'));
  p.pipeKey = null;
  refreshDetail();
}

async function siphon(a, b) {
  const [r] = await act(`tube siphon ${a} ${b} 0`);
  if (r?.ok) act(`prime ${r.id}`);
}

const text = (node, t) => { if (node.textContent !== t) node.textContent = t; };
const html = (node, t) => { if (node._h !== t) { node._h = t; node.innerHTML = t; } };

function refreshLinks() {
  const p = parts, id = scene.selected;
  if (!p.links) return;
  const others = [...scene.items].filter(([k, o]) => k !== id && o.d.kind !== 'condensador' && o.d.state !== 'quebrado');
  const key = others.map(([k]) => k).join();
  if (p.targetKey !== key) {
    const keep = p.target.value;
    p.target.replaceChildren(...others.map(([k, o]) => el('option', { value: k }, o.name)));
    if (others.some(([k]) => String(k) === keep)) p.target.value = keep;
    p.targetKey = key;
  }
  p.links.hidden = !others.length || selected().d.state === 'quebrado';
}

function refreshDetail() {
  const it = selected(), p = parts;
  if (!it) return;
  const d = it.d, dead = d.state === 'quebrado', dry = d.state === 'vazio' || d.state === 'seco';
  const note = dead ? 'Quebrado. O líquido caiu na bancada.'
    : d.state === 'vazio' ? 'Vazio. Despeje uma solução pela prateleira.'
      : d.state === 'seco' ? 'Sem água líquida, e o modelo só simula soluções. Acrescente água.'
        : d.state === 'parado' ? `${d.why[0].toUpperCase()}${d.why.slice(1)}.`
          : !d.trust ? 'Solução mais concentrada do que o modelo cobre bem: o pH é aproximado.' : '';
  p.notice.hidden = !note;
  p.notice.classList.toggle('bad', dead);
  text(p.notice, note);

  const rows = [['Temperatura', fmt(d.T), '°C'], ['Pressão', fmt(d.P, 2), 'bar'], ['pH', d.pH == null ? '–' : fmt(d.pH, 2), ''], ['Líquido', fmt(d.mL, d.mL < 10 ? 1 : 0), 'mL']];
  if (Math.abs(d.Tw - d.T) > 3 && !dry) rows.push(['Vidro', fmt(d.Tw), '°C']);
  if (d.E != null) rows.push(['Potencial do metal', fmt(d.E, 2), 'V']);
  if (d.spill > 0.05) rows.push(['Derramado', fmt(d.spill, 0), 'mL']);
  p.read.hidden = dead;
  html(p.read, rows.map(([k, v, u]) => `<div><dt>${k}</dt><dd>${v} <small>${u}</small></dd></div>`).join(''));

  const load = Math.min(Math.max(d.load, 0), 1), m = p.meter.lastChild;
  p.meter.hidden = dead || dry;
  text(p.meter.querySelector('b'), `${Math.round(load * 100)}%${load > 0.8 ? ', perto de falhar' : ''}`);
  m.className = `meter ${load > 0.8 ? 'high' : load > 0.5 ? 'mid' : ''}`;
  m.setAttribute('aria-valuenow', Math.round(load * 100));
  m.firstChild.style.width = `${load * 100}%`;

  p.controls.hidden = dead;
  if (p.cool) p.cool.set(d.cool);
  else {
    const crowned = scene.crowned(it);
    p.heat.set(d.heat);
    p.stir.set(d.stir);
    p.lift.set(d.z);
    p.lid.refresh();
    for (const b of p.lid.children) b.disabled = crowned;
    p.lid.title = crowned ? 'A boca está ocupada pelo condensador' : '';
    if (document.activeElement !== p.dye) p.dye.value = d.dye;
  }
  refreshLinks();
  refreshPipes();
  const f = ui.snap.focus;
  if (f && f.id === scene.selected) html(p.compo, composition(f.rows, dead));
  p.chartBox.hidden = (ui.hist.get(scene.selected)?.rows.length ?? 0) < 3;
  if (!p.chartBox.hidden) p.charts.forEach((c) => c.draw());
}

function composition(rows, dead) {
  if (dead) return '<p class="none">Restaram só os cacos.</p>';
  const UNIT = [['Em solução', 'mol/kg'], ['No gás', '%'], ['Sólidos', 'g']];
  return UNIT.map(([title, unit], k) => {
    // Solução: o que é traço demais só faz ruído na lista.
    const l = rows.filter((r) => r[0] === k && (k !== 0 || r[2] > 1e-8)).slice(0, 14);
    if (!l.length) return '';
    return `<table class="compo"><caption>${title} (${unit})</caption><tbody>${l.map(([, n, x]) =>
      `<tr><td>${formula(n)}</td><td>${small(k === 1 ? x * 100 : x)}</td></tr>`).join('')}</tbody></table>`;
  }).join('');
}

function refreshPipes() {
  const p = parts, id = scene.selected;
  const mine = ui.snap.pipes.filter((q) => q.from === id || q.to === id);
  p.pipeBox.hidden = !mine.length;
  const key = mine.map((q) => q.id).join();
  if (p.pipeKey !== key) {
    p.pipeKey = key;
    p.rows = mine.map((q) => {
      const other = item(q.from === id ? q.to : q.from), flow = el('span', { class: 'flow' });
      const li = el('li', {}, el('strong', {}, q.kind === 'reflux' ? `Junta com o ${other?.name}` : `${PIPES[q.kind]} ${q.from === id ? 'para' : 'vindo de'} ${other?.name}${q.check ? ', com retenção' : ''}`), flow);
      let valve;
      if (q.kind !== 'reflux') {
        valve = slider('Torneira', 0, 1, 0.05, (v) => (v ? `${Math.round(v * 100)}% aberta` : 'fechada'), (v) => `valve ${q.id} ${v}`);
        li.append(valve, el('div', { class: 'acts' },
          q.kind === 'siphon' ? el('button', { type: 'button', class: 'btn', onclick: () => act(`prime ${q.id}`) }, 'Encher o tubo') : null,
          el('button', { type: 'button', class: 'btn danger', onclick: () => act(`unplug ${q.id}`) }, 'Soltar')));
      }
      return { q: q.id, li, flow, valve };
    });
    p.pipes.replaceChildren(...p.rows.map((r) => r.li));
  }
  mine.forEach((q, i) => {
    const r = p.rows[i], away = (q.rate >= 0) === (q.from === id) ? 'saindo' : 'entrando';
    const amount = Math.abs(q.rate);
    text(r.flow, q.what === 'liquido' && amount > 1e-10 ? `Líquido ${away}: ${fmt(amount * 1e6, 2)} mL/s`
      : q.what === 'gas' && amount > 1e-9 ? `Gás ${away}: ${fmt(amount * 24.5e3, 2)} mL/s` : 'Nada passando');
    r.valve?.set(q.valve);
  });
}

// ---------- gráficos ----------

const CHARTS = { T: ['Temperatura (°C)', 1], P: ['Pressão (bar)', 2], pH: ['pH', 2] };
function chart(k, id) {
  const [title, digits] = CHARTS[k], canvas = el('canvas', { role: 'img', 'aria-label': `${title} ao longo do tempo` }), tip = el('span', { class: 'tip', hidden: true });
  const node = el('div', { class: 'chart' }, el('h4', {}, title), tip, canvas);
  let at = null;
  const draw = () => {
    const rows = (ui.hist.get(id)?.rows ?? []).filter((r) => r[k] != null);
    const w = canvas.clientWidth, h = canvas.clientHeight, dpr = Math.min(devicePixelRatio || 1, 2);
    if (!w || rows.length < 2) return;
    if (canvas.width !== Math.round(w * dpr)) { canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr); }
    const g = canvas.getContext('2d');
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.clearRect(0, 0, w, h);
    let lo = Infinity, hi = -Infinity;
    for (const r of rows) { lo = Math.min(lo, r[k]); hi = Math.max(hi, r[k]); }
    // Escala com um mínimo de abertura, para ruído pequeno não parecer grande variação.
    const min = { T: 4, P: 0.1, pH: 1 }[k], pad = Math.max(min - (hi - lo), (hi - lo) * 0.12) / 2;
    lo -= pad; hi += pad;
    const span = hi - lo, raw = span / 2.5, mag = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 5, 10].find((s) => s * mag >= raw) * mag;
    const left = 40, right = w - 8, top = 6, bottom = h - 18, t0 = rows[0].t, t1 = rows[rows.length - 1].t;
    const X = (t) => left + ((t - t0) / (t1 - t0 || 1)) * (right - left), Y = (v) => bottom - ((v - lo) / span) * (bottom - top);
    g.font = '11.5px system-ui, "Segoe UI", Roboto, sans-serif';
    g.fillStyle = '#4b5e64';
    g.strokeStyle = '#dbe3e3';
    g.lineWidth = 1;
    g.textAlign = 'right';
    g.textBaseline = 'middle';
    const places = Math.max(0, -Math.floor(Math.log10(step)));
    for (let v = Math.ceil(lo / step) * step; v <= hi; v += step) {
      const y = Math.round(Y(v)) + 0.5;
      g.beginPath(); g.moveTo(left, y); g.lineTo(right, y); g.stroke();
      g.fillText(fmt(v, places), left - 6, y);
    }
    g.textBaseline = 'alphabetic';
    g.textAlign = 'left'; g.fillText(clock(t0), left, h - 4);
    g.textAlign = 'right'; g.fillText(clock(t1), right, h - 4);
    g.strokeStyle = '#0b6470';
    g.lineWidth = 2;
    g.lineJoin = g.lineCap = 'round';
    g.beginPath();
    rows.forEach((r, i) => (i ? g.lineTo(X(r.t), Y(r[k])) : g.moveTo(X(r.t), Y(r[k]))));
    g.stroke();
    let mark = rows[rows.length - 1];
    if (at != null) {
      const t = t0 + ((at - left) / (right - left)) * (t1 - t0);
      mark = rows.reduce((a, b) => (Math.abs(b.t - t) < Math.abs(a.t - t) ? b : a));
      g.strokeStyle = '#4b5e64';
      g.lineWidth = 1;
      g.beginPath(); g.moveTo(X(mark.t), top); g.lineTo(X(mark.t), bottom); g.stroke();
      text(tip, `${fmt(mark[k], digits)} em ${clock(mark.t)}`);
    }
    tip.hidden = at == null;
    g.fillStyle = '#0b6470';
    g.strokeStyle = '#f8faf9';
    g.lineWidth = 2;
    g.beginPath(); g.arc(X(mark.t), Y(mark[k]), 4, 0, 7); g.fill(); g.stroke();
  };
  const move = (e) => { at = e.clientX - canvas.getBoundingClientRect().left; draw(); };
  canvas.addEventListener('pointermove', move);
  canvas.addEventListener('pointerdown', move);
  canvas.addEventListener('pointerleave', () => { at = null; draw(); });
  return { node, draw };
}

function download(id) {
  const n = (x) => (x == null ? '' : String(+x.toPrecision(7)).replace('.', ','));
  const rows = ui.hist.get(id)?.rows ?? [];
  const csv = '\ufefftempo_s;temperatura_C;pressao_bar;pH;liquido_mL\r\n' + rows.map((r) => [r.t, r.T, r.P, r.pH, r.mL].map(n).join(';')).join('\r\n');
  const a = el('a', { href: URL.createObjectURL(new Blob([csv], { type: 'text/csv' })), download: `${item(id).name}.csv` });
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

// ---------- gestos na bancada ----------

const touches = new Map();
let gesture = null;
const canvas = $('scene');
const local = (e) => { const r = canvas.getBoundingClientRect(); return { x: e.clientX - r.left, y: e.clientY - r.top }; };
canvas.addEventListener('pointerdown', (e) => {
  if (e.button) return;
  canvas.setPointerCapture(e.pointerId);
  const p = local(e);
  touches.set(e.pointerId, p);
  if (touches.size === 2) { // pinça: aproxima
    if (gesture?.it) gesture.it.z = undefined; // desiste do arrasto
    const [a, b] = [...touches.values()];
    gesture = { kind: 'pinch', d: Math.hypot(a.x - b.x, a.y - b.y), scale: scene.cam.scale };
    return;
  }
  const id = scene.hit(p.x, p.y);
  if (id == null) gesture = { kind: 'pan', p, cam: scene.cam.x };
  else {
    const it = item(id), root = it.d.on != null ? item(it.d.on) : it;
    gesture = { kind: 'move', id, it: root, p, x: root.x, z: root.d.z, far: false, auto: scene.cam.auto };
  }
});
canvas.addEventListener('pointermove', (e) => {
  if (!touches.has(e.pointerId)) {
    canvas.style.cursor = scene.hit(local(e).x, local(e).y) != null ? 'pointer' : '';
    return;
  }
  const p = local(e);
  touches.set(e.pointerId, p);
  const q = gesture;
  if (!q) return;
  if (q.kind === 'pinch' && touches.size === 2) {
    const [a, b] = [...touches.values()];
    scene.cam.auto = false;
    scene.cam.scale = Math.min(Math.max((q.scale * Math.hypot(a.x - b.x, a.y - b.y)) / q.d, 280), 4000);
    return;
  }
  const dx = p.x - q.p?.x, dy = p.y - q.p?.y;
  if (!q.far && Math.hypot(dx, dy) < 7) return;
  q.far = true;
  canvas.classList.add('dragging');
  if (q.kind === 'pan') {
    scene.cam.auto = false;
    scene.cam.x = q.cam - dx / scene.cam.scale;
  } else if (q.kind === 'move') {
    scene.cam.auto = false; // o enquadramento não foge debaixo do dedo
    q.it.x = q.x + dx / scene.cam.scale;
    if (q.it.d.kind !== 'condensador') q.it.z = Math.min(Math.max(Math.round((q.z - dy / scene.cam.scale) / 0.05) * 0.05, 0), 0.5);
    for (const o of scene.items.values()) if (o.d.on === q.it.d.id) o.x = q.it.x;
  }
});
const drop = async (e) => {
  if (!touches.delete(e.pointerId)) return;
  const q = gesture;
  canvas.classList.remove('dragging');
  if (touches.size) return;
  gesture = null;
  if (!q || q.kind === 'pinch') return;
  if (!q.far && e.type === 'pointerup') { select(q.kind === 'move' ? q.id : null); showItem(q.kind === 'move'); return; }
  if (q.kind === 'move') {
    if (e.type === 'pointercancel') { // o sistema tomou o gesto: volta ao lugar
      q.it.x = q.x;
      q.it.z = undefined;
      for (const o of scene.items.values()) if (o.d.on === q.it.d.id) o.x = q.x;
    }
    if (q.it.z != null && Math.abs(q.it.z - q.it.d.z) > 1e-6) await act(`lift ${q.it.d.id} ${q.it.z}`);
    q.it.z = undefined;
    if (q.auto) scene.fit();
  }
};
canvas.addEventListener('pointerup', drop);
canvas.addEventListener('pointercancel', drop);
canvas.addEventListener('wheel', (e) => {
  e.preventDefault();
  const at = scene.wx(local(e).x);
  scene.cam.auto = false;
  scene.cam.scale = Math.min(Math.max(scene.cam.scale * Math.exp(-e.deltaY * 0.0012), 280), 4000);
  scene.cam.x += at - scene.wx(local(e).x);
}, { passive: false });

// ---------- ligação dos controles ----------

const showItem = (v) => {
  document.body.classList.toggle('show-item', v);
  $('show-item').setAttribute('aria-pressed', v);
  $('show-shelf').setAttribute('aria-pressed', !v);
  if (v) refreshDetail();
};
$('show-item').onclick = () => showItem(true);
$('show-shelf').onclick = () => showItem(false);
$('play').onclick = () => setRunning(!ui.running);
$('fit').onclick = () => scene.fit();
$('reset').onclick = () => {
  if (!ui.snap.items.length || confirm('Limpar a bancada? Tudo o que está montado será descartado.')) reset();
};
$('crash-reset').onclick = () => reset();
$('presets').append(...PRESETS.map((p) => el('button', { type: 'button', onclick: () => openPreset(p) }, el('strong', {}, p.name), el('span', {}, p.about))));
segmented($('speed'), [['1', '1×'], ['10', '10×'], ['60', '60×'], ['600', '600×']], () => ui.speed, (v) => { ui.speed = +v; $('speed').refresh(); run(); });
for (const t of ['glass', 'solutions', 'solids']) $(`tab-${t}`).onclick = () => setTab(t);
document.querySelector('.tabs').addEventListener('keydown', (e) => {
  const step = { ArrowRight: 1, ArrowLeft: -1 }[e.key];
  if (!step) return;
  const l = [...e.currentTarget.children], n = l[(l.indexOf(document.activeElement) + step + 3) % 3];
  n.focus();
  n.click();
});
$('pick').onchange = (e) => select(e.target.value === '' ? null : +e.target.value);
document.addEventListener('keydown', (e) => {
  if (e.target.closest('input, select, button, [popover]')) return;
  if (e.key === ' ') { e.preventDefault(); setRunning(!ui.running); }
  if (e.key === 'f') $('fps').hidden = !$('fps').hidden;
});
new ResizeObserver(() => scene.resize()).observe(canvas);

// ---------- quadros ----------

const frames = { n: 0, since: 0, last: 0, cost: 0, gaps: [] };
function frame(now) {
  const dt = Math.min((now - frames.last) / 1000, 0.1);
  frames.gaps.push(now - frames.last);
  if (frames.gaps.length > 1200) frames.gaps.shift();
  frames.last = now;
  const t0 = performance.now();
  scene.draw(dt);
  if ((ui.running || !ui.ready) && !ui.crashed && (ui.silent += dt) > 8) crash('O cálculo não responde.');
  // Os painéis mudam poucas vezes por segundo: mais que isso ninguém lê.
  if (ui.stale && now - (ui.shown || 0) > 140) {
    ui.shown = now;
    ui.stale = false;
    if (ui.want != null && item(ui.want)) select(ui.want);
    refreshPicker();
    refreshDetail();
    refreshDose();
    const flask = selected();
    $('glassware').querySelector('[data-kind=condensador]')?.toggleAttribute('data-hint', !flask);
  }
  frames.cost += performance.now() - t0;
  frames.n++;
  if ($('fit').hidden !== scene.cam.auto) $('fit').hidden = scene.cam.auto;
  if (now - frames.since > 1000) {
    text($('fps'), `${Math.round((frames.n * 1000) / (now - frames.since))} quadros/s, ${fmt(frames.cost / frames.n)} ms cada, simulação em ${Math.round((ui.busy || 0) * 100)}%`);
    Object.assign(frames, { n: 0, since: now, cost: 0 });
  }
  requestAnimationFrame(frame);
}
function refreshPicker() {
  const key = [...scene.items].map(([id, it]) => id + it.name).join() + '|' + scene.selected;
  if (key === ui.pickKey) return;
  ui.pickKey = key;
  $('pick').replaceChildren(el('option', { value: '' }, scene.items.size ? 'Nenhum' : 'Bancada vazia'),
    ...[...scene.items].map(([id, it]) => el('option', { value: id }, it.name)));
  $('pick').value = scene.selected ?? '';
}

setTab('glass');
boot();
setRunning(true);
requestAnimationFrame((t) => { frames.last = frames.since = t; frame(t); });
