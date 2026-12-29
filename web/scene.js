// Cena: desenha a bancada no canvas. Só lê o último retrato; nenhuma conta daqui volta para a simulação.
// Coordenadas do mundo em metros, y para cima, tampo da bancada em y = 0.

const PLATE = 0.026; // altura da placa de aquecimento e agitação sob cada frasco

// Contorno interno de cada vidraria: [altura, raio], do fundo à boca.
const SHAPES = {
  bequer: { pts: [[0, 0.031], [0.002, 0.0338], [0.006, 0.035], [0.088, 0.035], [0.092, 0.037]], neck: 0.035, half: 0.046 },
  erlenmeyer: { pts: [[0, 0.038], [0.003, 0.0418], [0.009, 0.0425], [0.014, 0.0415], [0.092, 0.0185], [0.098, 0.017], [0.132, 0.017], [0.136, 0.019]], neck: 0.017, half: 0.052 },
  balao: {
    pts: (() => {
      const p = [], r = 0.0425;
      for (let k = 0; k <= 20; k++) {
        const a = (k / 20) * 2.82;
        p.push([r - r * Math.cos(a), Math.max(r * Math.sin(a), 0.001)]);
      }
      return p.concat([[0.092, 0.012], [0.132, 0.012], [0.136, 0.014]]);
    })(),
    neck: 0.012, half: 0.052,
  },
  condensador: { pts: [[0, 0.0075], [0.30, 0.0075]], neck: 0.0075, half: 0.03 },
};
for (const s of Object.values(SHAPES)) {
  s.top = s.pts[s.pts.length - 1][0];
  // Volume acumulado por altura, para achar o nível a partir do volume.
  const N = 160;
  s.vol = [0];
  for (let k = 1; k <= N; k++) {
    const r = radiusAt(s, ((k - 0.5) / N) * s.top);
    s.vol.push(s.vol[k - 1] + r * r);
  }
  const all = s.vol[N];
  s.vol = s.vol.map((v) => v / all);
}
function radiusAt(s, h) {
  const p = s.pts;
  for (let k = 1; k < p.length; k++) {
    if (h <= p[k][0]) {
      const f = (h - p[k - 1][0]) / (p[k][0] - p[k - 1][0] || 1);
      return p[k - 1][1] + f * (p[k][1] - p[k - 1][1]);
    }
  }
  return p[p.length - 1][1];
}
// Altura (m) alcançada por uma fração do volume total.
function heightOf(s, frac) {
  const f = Math.min(Math.max(frac, 0), 1), v = s.vol;
  let a = 0, b = v.length - 1;
  while (b - a > 1) {
    const m = (a + b) >> 1;
    if (v[m] < f) a = m; else b = m;
  }
  return ((a + (f - v[a]) / (v[b] - v[a] || 1)) / (v.length - 1)) * s.top;
}

const rnd = (n) => { // ruído fixo por índice: os grãos não tremem
  const s = Math.sin(n * 127.1 + 311.7) * 43758.5453;
  return s - Math.floor(s);
};
const mix = (a, b, f) => a.map((x, i) => x + (b[i] - x) * f);
const css = (c, a = 1) => `rgba(${c[0] | 0},${c[1] | 0},${c[2] | 0},${a})`;

function sprite(paint) {
  const c = document.createElement('canvas');
  c.width = c.height = 64;
  paint(c.getContext('2d'));
  return c;
}

class Scene {
  // Três camadas: fundo (parede, placas, tubos) e frente (vidro, tampas) só são redesenhados quando algo
  // muda de lugar ou de estado; o meio tem o que se mexe. Redesenhar o vidro a cada quadro custava os 60 fps.
  constructor(canvas) {
    this.canvas = canvas;
    const layer = (where) => {
      const c = document.createElement('canvas');
      c.className = 'layer';
      c.setAttribute('aria-hidden', 'true');
      canvas[where](c);
      return c.getContext('2d');
    };
    this.back = layer('before');
    this.front = layer('after');
    this.live = canvas.getContext('2d');
    this.g = this.live;
    this.cam = { x: 0, scale: 1300, auto: true };
    this.items = new Map(); // id → { x, name, d (retrato), shown (valores suavizados), bubbles, steam }
    this.pipes = [];
    this.selected = null;
    this.moving = false;
    this.bubble = sprite((g) => {
      g.fillStyle = 'rgba(255,255,255,.45)';
      g.strokeStyle = 'rgba(255,255,255,.95)';
      g.lineWidth = 5;
      g.beginPath(); g.arc(32, 32, 28, 0, 7); g.fill(); g.stroke();
    });
    this.puff = sprite((g) => {
      const f = g.createRadialGradient(32, 32, 4, 32, 32, 32);
      f.addColorStop(0, 'rgba(255,255,255,1)');
      f.addColorStop(1, 'rgba(255,255,255,0)');
      g.fillStyle = f;
      g.fillRect(0, 0, 64, 64);
    });
    this.resize();
  }

  resize() {
    const r = this.canvas.getBoundingClientRect();
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    this.w = r.width;
    this.h = r.height;
    for (const g of [this.back, this.live, this.front]) {
      g.canvas.width = Math.round(r.width * dpr);
      g.canvas.height = Math.round(r.height * dpr);
      g.setTransform(dpr, 0, 0, dpr, 0, 0);
    }
    this.drawn = null;
    this.benchY = this.h - Math.min(92, Math.max(64, this.h * 0.14));
    if (this.cam.auto) this.fit(true);
  }

  // Enquadra tudo o que está na bancada.
  fit(now = false) {
    let lo = Infinity, hi = -Infinity, top = 0.2;
    for (const it of this.items.values()) {
      const s = SHAPES[it.d.kind];
      lo = Math.min(lo, it.x - s.half);
      hi = Math.max(hi, it.x + s.half);
      top = Math.max(top, this.base(it) + s.top + 0.03);
    }
    if (lo > hi) [lo, hi] = [-0.2, 0.2];
    const scale = Math.min(Math.max(Math.min(this.w / (hi - lo + 0.05), (this.benchY - 16) / top), 280), 1700);
    this.goal = { x: (lo + hi) / 2, scale };
    if (now) Object.assign(this.cam, this.goal);
    this.cam.auto = true;
  }

  sx(x) { return this.w / 2 + (x - this.cam.x) * this.cam.scale; }
  sy(y) { return this.benchY - y * this.cam.scale; }
  wx(px) { return (px - this.w / 2) / this.cam.scale + this.cam.x; }

  // Altura em que o vidro se apoia.
  base(it) {
    if (it.d.kind === 'condensador') {
      const f = it.d.on != null && this.items.get(it.d.on);
      return f ? this.base(f) + SHAPES[f.d.kind].top - 0.006 : it.z ?? it.d.z;
    }
    return (it.z ?? it.d.z) + PLATE;
  }

  hit(px, py) {
    let best = null;
    for (const [id, it] of this.items) {
      const s = SHAPES[it.d.kind], half = Math.max(s.half * this.cam.scale, 24);
      const y0 = this.sy(this.base(it) - (it.d.kind === 'condensador' ? 0 : PLATE)), y1 = this.sy(this.base(it) + s.top + 0.02);
      const dx = Math.abs(px - this.sx(it.x));
      if (dx <= half && py <= y0 + 34 && py >= y1 && (!best || dx < best.dx)) best = { id, dx };
    }
    return best && best.id;
  }

  // Posição livre mais próxima do meio da bancada.
  freeSpot() {
    const used = [...this.items.values()].filter((i) => i.d.kind !== 'condensador').map((i) => i.x);
    for (let k = 0; ; k++) {
      const x = 0.125 * (k % 2 ? (k + 1) / 2 : -k / 2);
      if (used.every((u) => Math.abs(u - x) > 0.105)) return x;
    }
  }

  update(snap) {
    const seen = new Set();
    for (const d of snap.items) {
      seen.add(d.id);
      let it = this.items.get(d.id);
      if (!it) {
        it = { x: 0, name: '', bubbles: [], steam: [], due: 0, puff: 0, stain: [205, 226, 232], shown: { mL: d.mL, rgb: d.rgb.slice(), cloud: 0 } };
        this.items.set(d.id, it);
      }
      // A poça guarda a última cor que o líquido teve.
      if (d.mL > 0.01) it.stain = this.liquidColor(d.rgb).slice(0, 3);
      it.d = d;
      if (d.on != null && this.items.has(d.on)) it.x = this.items.get(d.on).x;
    }
    for (const id of [...this.items.keys()]) if (!seen.has(id)) this.items.delete(id);
    this.pipes = snap.pipes;
  }

  liquidColor(rgb) {
    const t = [0, 1, 2].map((i) => [168, 208, 222][i] * rgb[i]);
    return [...t, 0.55 + 0.42 * (1 - Math.min(...rgb))];
  }

  // Tudo o que aparece nas camadas paradas.
  state() {
    const parts = [this.selected, this.cam.x, this.cam.scale];
    for (const [id, it] of this.items) {
      const d = it.d;
      parts.push(id, it.x, it.z ?? d.z, d.state === 'quebrado', d.lid, d.on, d.heat, d.stir, d.cool > 0);
    }
    for (const p of this.pipes) parts.push(p.id, p.valve, this.carries(p) ? this.tubeColor(p) : 0);
    return parts.join();
  }

  draw(dt) {
    if (this.goal && this.cam.auto) {
      const f = 1 - Math.exp(-dt * 9), near = Math.abs(this.goal.scale - this.cam.scale) < 0.5 && Math.abs(this.goal.x - this.cam.x) < 5e-4;
      this.cam.x = near ? this.goal.x : this.cam.x + (this.goal.x - this.cam.x) * f;
      this.cam.scale = near ? this.goal.scale : this.cam.scale + (this.goal.scale - this.cam.scale) * f;
    }
    // O condensador fica sobre o frasco, então vem depois.
    const order = [...this.items.entries()].sort((a, b) => (a[1].d.kind === 'condensador') - (b[1].d.kind === 'condensador'));
    const state = this.state();
    if (state !== this.drawn) {
      this.drawn = state;
      this.g = this.back;
      this.wall();
      for (const [id, it] of order) this.stand(id, it);
      for (const [, it] of order) this.behind(it);
      for (const p of this.pipes) this.tube(p);
      this.g = this.front;
      this.g.clearRect(0, 0, this.w, this.h);
      for (const [, it] of order) this.ahead(it);
    }
    this.g = this.live;
    this.g.clearRect(0, 0, this.w, this.h);
    for (const [, it] of order) this.contents(it, dt);
    for (const p of this.pipes) this.flow(p, dt);
    for (const [id, it] of order) this.label(id, it);
  }

  behind(it) {
    if (it.d.state === 'quebrado') return;
    if (it.d.kind === 'condensador') return this.condenser(it);
    this.outline(it, 0, SHAPES[it.d.kind].top);
    this.g.fillStyle = 'rgba(255,255,255,.42)';
    this.g.fill();
  }

  ahead(it) {
    if (it.d.state === 'quebrado') return this.shards(it);
    if (it.d.kind === 'condensador') return;
    const s = SHAPES[it.d.kind], x = this.sx(it.x), y = this.sy(this.base(it));
    this.glass(it, s, x, y);
    this.lid(it, s, x, y - s.top * this.cam.scale);
  }

  wall() {
    const g = this.g, { w, h, benchY } = this;
    g.fillStyle = '#e6edec';
    g.fillRect(0, 0, w, h);
    // Azulejos: dão escala (10 cm cada) sem competir com o vidro.
    const s = 0.1 * this.cam.scale;
    g.strokeStyle = '#d9e2e1';
    g.lineWidth = 1;
    g.beginPath();
    for (let x = this.sx(Math.ceil(this.wx(0) / 0.1) * 0.1); x < w; x += s) { g.moveTo(Math.round(x) + 0.5, 0); g.lineTo(Math.round(x) + 0.5, benchY); }
    for (let y = benchY - s; y > 0; y -= s) { g.moveTo(0, Math.round(y) + 0.5); g.lineTo(w, Math.round(y) + 0.5); }
    g.stroke();
    g.fillStyle = '#4a5559';
    g.fillRect(0, benchY, w, 5);
    g.fillStyle = '#313a3d';
    g.fillRect(0, benchY + 5, w, h - benchY - 5);
  }

  // Suporte e placa de aquecimento. A placa acende conforme a potência.
  stand(id, it) {
    if (it.d.kind === 'condensador') {
      if (it.d.on == null && it.d.state !== 'quebrado') this.clamp(it);
      return;
    }
    const g = this.g, k = this.cam.scale, x = this.sx(it.x), z = it.z ?? it.d.z;
    const half = 0.047 * k, y1 = this.sy(z), y0 = this.sy(z + PLATE);
    g.fillStyle = 'rgba(20,32,36,.16)';
    g.beginPath();
    g.ellipse(x, this.benchY + 1, half * 1.12, 5, 0, 0, 7);
    g.fill();
    if (z > 0.002) { // macaco de laboratório
      g.strokeStyle = '#7d8c90';
      g.lineWidth = Math.max(2, 0.004 * k);
      const n = Math.max(1, Math.round(z / 0.06)), step = (this.benchY - 6 - y1) / n;
      g.beginPath();
      for (let i = 0; i < n; i++) {
        const a = y1 + i * step;
        g.moveTo(x - half * 0.72, a); g.lineTo(x + half * 0.72, a + step);
        g.moveTo(x + half * 0.72, a); g.lineTo(x - half * 0.72, a + step);
      }
      g.stroke();
      g.fillStyle = '#64757a';
      g.fillRect(x - half, this.benchY - 6, half * 2, 6);
      g.fillRect(x - half, y1, half * 2, Math.max(3, 0.004 * k));
    }
    g.fillStyle = '#f4f7f7';
    g.strokeStyle = '#a9b7ba';
    g.lineWidth = 1;
    g.beginPath();
    g.roundRect(x - half, y0 + 0.007 * k, half * 2, y1 - y0 - 0.007 * k, 3);
    g.fill();
    g.stroke();
    const hot = Math.min(it.d.heat / 400, 1);
    g.fillStyle = css(mix([92, 105, 110], [226, 84, 28], Math.sqrt(hot)));
    g.beginPath();
    g.roundRect(x - half * 0.94, y0, half * 1.88, 0.007 * k, 2);
    g.fill();
    // Botões: calor e agitação.
    const by = (y0 + 0.007 * k + y1) / 2, r = 0.0045 * k;
    for (const [dx, v] of [[-0.55, hot], [0.55, it.d.stir]]) {
      g.fillStyle = '#c8d3d5';
      g.beginPath(); g.arc(x + dx * half, by, r, 0, 7); g.fill();
      const a = -2.4 + v * 4.8;
      g.strokeStyle = '#2f3b3f';
      g.lineWidth = 1.5;
      g.beginPath(); g.moveTo(x + dx * half, by); g.lineTo(x + dx * half + Math.sin(a) * r, by - Math.cos(a) * r); g.stroke();
    }
    if (id === this.selected) {
      g.strokeStyle = '#0b6470';
      g.lineWidth = 2.5;
      g.beginPath();
      g.roundRect(x - half - 4, y0 - 3, half * 2 + 8, y1 - y0 + 7, 6);
      g.stroke();
    }
  }

  clamp(it) {
    const g = this.g, x = this.sx(it.x) + 0.045 * this.cam.scale;
    g.strokeStyle = '#7d8c90';
    g.lineWidth = Math.max(2, 0.006 * this.cam.scale);
    g.beginPath();
    g.moveTo(x, this.benchY);
    g.lineTo(x, this.sy(this.base(it) + 0.28));
    g.moveTo(x, this.sy(this.base(it) + 0.2));
    g.lineTo(this.sx(it.x), this.sy(this.base(it) + 0.2));
    g.stroke();
  }

  // Caminho do contorno interno entre duas alturas.
  outline(it, low, high, grow = 0) {
    const s = SHAPES[it.d.kind], k = this.cam.scale, x = this.sx(it.x), y = this.sy(this.base(it)), g = this.g;
    const side = [[low, radiusAt(s, low)], ...s.pts.filter((p) => p[0] > low && p[0] < high), [high, radiusAt(s, high)]];
    g.beginPath();
    side.forEach(([a, r], i) => (i ? g.lineTo(x + r * k + grow, y - a * k) : g.moveTo(x + r * k + grow, y + grow - a * k)));
    for (let i = side.length - 1; i >= 0; i--) g.lineTo(x - side[i][1] * k - grow, y - side[i][0] * k + (i ? 0 : grow));
    g.closePath();
  }

  // Líquido, sólidos, bolhas e vapor.
  contents(it, dt) {
    const { d, shown } = it, g = this.g, k = this.cam.scale;
    const f = 1 - Math.exp(-dt * 12);
    shown.mL += (d.mL - shown.mL) * f;
    shown.rgb = mix(shown.rgb, d.rgb, f);
    this.puddle(it);
    if (d.state === 'quebrado') return;
    const s = SHAPES[d.kind], x = this.sx(it.x), y = this.sy(this.base(it));
    if (d.kind === 'condensador') return this.drip(it, x, y, dt);

    let solids = 0, cloud = 0, cloudColor = [0, 0, 0];
    const beds = [];
    for (const p of d.solids) {
      const fine = p.mm < 0.05;
      const up = fine && !p.metal ? Math.min(1, 0.25 + d.stir * 1.5) : 0; // o que a agitação mantém suspenso
      cloud += p.mL * up;
      cloudColor = cloudColor.map((c, i) => c + p.rgb[i] * p.mL * up);
      solids += p.mL;
      if (p.mL * (1 - up) > 1e-5) beds.push({ ...p, fine, mL: p.mL * (1 - up) });
    }
    if (cloud > 0) cloudColor = cloudColor.map((c) => c / cloud);
    if (shown.mL <= 0.05) {
      this.sediment(it, beds, x, y);
      return;
    }
    const level = heightOf(s, (shown.mL + solids) / d.cap);
    const c = this.liquidColor(shown.rgb), murk = 1 - Math.exp(-(cloud / shown.mL) * 900);
    const body = mix(c.slice(0, 3), cloudColor, murk * 0.85), alpha = c[3] + (0.97 - c[3]) * murk;
    // Um pouco mais escuro embaixo: dá profundidade sem inventar cor.
    const grad = g.createLinearGradient(0, y - level * k, 0, y);
    grad.addColorStop(0, css(mix(body, [255, 255, 255], 0.1), alpha));
    grad.addColorStop(1, css(mix(body, [0, 20, 30], 0.08), Math.min(alpha + 0.06, 1)));
    this.outline(it, 0, level);
    g.fillStyle = grad;
    g.fill();
    this.sediment(it, beds, x, y);
    this.stirBar(it, x, y);
    this.rise(it, level, x, y, dt);
    // Menisco.
    const r = radiusAt(s, level) * k, ry = Math.max(1.5, r * 0.09);
    g.fillStyle = css(mix(body, [255, 255, 255], 0.35), 0.75);
    g.beginPath(); g.ellipse(x, y - level * k, r, ry, 0, 0, 7); g.fill();
    if (d.bubbles > 4) this.foam(it, x, y - level * k, r, ry);
    this.vapor(it, x, y - s.top * k, dt);
  }

  sediment(it, beds, x, y) {
    const g = this.g, k = this.cam.scale, s = SHAPES[it.d.kind];
    let below = 0, n = 0;
    for (const p of beds) {
      const h0 = heightOf(s, below / it.d.cap);
      below += p.mL * 1.7;
      const h1 = Math.max(heightOf(s, below / it.d.cap), h0 + (p.mL > 1e-3 ? 2 : 1) / k);
      if (p.fine || p.mm < 0.3) {
        g.fillStyle = css(p.metal ? mix(p.rgb, [60, 40, 34], 0.35) : p.rgb, 0.96);
        this.outline(it, h0, h1);
        g.fill();
        continue;
      }
      // Grãos: em número e tamanho parecidos com os reais, até onde dá para ver.
      const r = Math.max(p.mm * 5e-4 * k, 1.1), one = 0.52 * p.mm ** 3 * 1e-3;
      const count = Math.min(Math.max(Math.round(p.mL / one), 1), 90), R = radiusAt(s, 0.004) * k * 0.92;
      const row = Math.max(1, Math.floor((2 * R) / (r * 2.1)));
      for (let i = 0; i < count; i++, n++) {
        const gx = x + (rnd(n) * 2 - 1) * R, gy = y - h0 * k - r - Math.floor(i / row) * r * 1.5;
        g.fillStyle = css(mix(p.rgb, [30, 40, 44], rnd(n + 900) * 0.28));
        if (p.metal) g.fillRect(gx - r, gy - r * 0.7, 2 * r, 1.4 * r);
        else { g.beginPath(); g.arc(gx, gy, r, 0, 7); g.fill(); }
      }
    }
  }

  stirBar(it, x, y) {
    if (it.d.stir < 0.02 || it.d.kind === 'condensador') return;
    const g = this.g, k = this.cam.scale;
    it.spin = (it.spin || 0) + (this.moving ? 0.1 + it.d.stir * 0.7 : 0);
    const half = 0.012 * k * (0.25 + 0.75 * Math.abs(Math.cos(it.spin)));
    g.fillStyle = '#fbfdfd';
    g.strokeStyle = 'rgba(60,80,88,.5)';
    g.lineWidth = 1;
    g.beginPath();
    g.roundRect(x - half, y - 0.007 * k, 2 * half, 0.006 * k, 0.003 * k);
    g.fill();
    g.stroke();
  }

  // Bolhas: quantidade ligada à vazão de gás que o simulador informa.
  rise(it, level, x, y, dt) {
    const g = this.g, k = this.cam.scale, s = SHAPES[it.d.kind], b = it.bubbles;
    if (this.moving) {
      it.due = Math.min(it.due + dt * Math.min(it.d.bubbles * 2.2, 70), 12);
      while (it.due >= 1 && b.length < 80) {
        it.due -= 1;
        const spread = it.tip ? 0.004 : radiusAt(s, 0.004) * 0.85;
        b.push({ x: (Math.random() * 2 - 1) * spread, h: it.tip ?? 0.004, r: 0.0008 + Math.random() * 0.0014, p: Math.random() * 6 });
      }
      for (const q of b) q.h += dt * (0.09 + q.r * 22);
      it.bubbles = b.filter((q) => q.h < level);
    }
    for (const q of it.bubbles) {
      const r = q.r * k * (1 + q.h * 3) + 0.5, wall = Math.max(radiusAt(s, q.h) * k - r, 0);
      const px = Math.min(Math.max((q.x + Math.sin(q.h * 150 + q.p) * 0.0009) * k, -wall), wall);
      g.drawImage(this.bubble, x + px - r, y - q.h * k - r, 2 * r, 2 * r);
    }
  }

  foam(it, x, y, r, ry) {
    const n = Math.min(Math.round(it.d.bubbles * 0.5) + 4, 26);
    for (let i = 0; i < n; i++) {
      const a = rnd(i + 40) * 2 - 1, q = (0.0012 + 0.0018 * rnd(i + 7)) * this.cam.scale;
      const px = x + a * (r - q), py = y + ry * (rnd(i + 90) - 0.5) - q * 0.4;
      this.g.drawImage(this.bubble, px - q, py - q, 2 * q, 2 * q);
    }
  }

  vapor(it, x, y, dt) {
    const g = this.g, k = this.cam.scale, open = it.d.lid === 'open' || it.d.lid === 'tube';
    const force = open && it.d.mL > 0 ? Math.max(0, (it.d.T - 55) / 45) : 0;
    if (this.moving) {
      it.puff += dt * force * 7;
      while (it.puff >= 1) {
        it.puff -= 1;
        if (it.steam.length < 24) it.steam.push({ x: (Math.random() - 0.5) * SHAPES[it.d.kind].neck * 1.4, age: 0, d: Math.random() - 0.5 });
      }
      for (const q of it.steam) q.age += dt;
      it.steam = it.steam.filter((q) => q.age < 1.8);
    }
    for (const q of it.steam) {
      const f = q.age / 1.8, r = (0.008 + f * 0.024) * k;
      g.globalAlpha = 0.6 * (1 - f) * Math.min(1, f * 6);
      g.drawImage(this.puff, x + (q.x + q.d * f * 0.05) * k - r, y - f * 0.085 * k - r, 2 * r, 2 * r);
    }
    g.globalAlpha = 1;
  }

  glass(it, s, x, y) {
    const g = this.g, k = this.cam.scale, t = Math.max(1.6, 0.002 * k);
    this.outline(it, 0, s.top, t / 2);
    g.lineWidth = t;
    g.lineJoin = 'round';
    g.strokeStyle = { boro: '#86a3ab', cal: '#7fa58f', quartzo: '#a3a0b4' }[it.d.glass];
    g.stroke();
    // A boca é aberta: cobre o traço de cima.
    const r = radiusAt(s, s.top) * k;
    g.strokeStyle = 'rgba(134,163,171,.55)';
    g.lineWidth = 1;
    g.beginPath(); g.ellipse(x, y - s.top * k, r, Math.max(1.5, r * 0.12), 0, 0, 7); g.stroke();
    // Reflexo na lateral esquerda.
    g.strokeStyle = 'rgba(255,255,255,.75)';
    g.lineWidth = Math.max(1.5, 0.0025 * k);
    g.lineCap = 'round';
    g.beginPath();
    for (let i = 0; i <= 10; i++) {
      const h = s.top * (0.14 + 0.36 * (i / 10)), px = x - radiusAt(s, h) * k * 0.82, py = y - h * k;
      i ? g.lineTo(px, py) : g.moveTo(px, py);
    }
    g.stroke();
    g.lineCap = 'butt';
  }

  lid(it, s, x, y) {
    const g = this.g, k = this.cam.scale, r = s.neck * k;
    if (it.d.lid !== 'stopper' && it.d.lid !== 'clamp' || this.crowned(it)) return;
    const h = 0.018 * k;
    g.fillStyle = '#8a4a3c';
    g.beginPath();
    g.moveTo(x - r * 1.12, y - h * 0.6);
    g.lineTo(x + r * 1.12, y - h * 0.6);
    g.lineTo(x + r * 0.94, y + h * 0.5);
    g.lineTo(x - r * 0.94, y + h * 0.5);
    g.fill();
    if (it.d.lid === 'clamp') { // presilha que impede a rolha de saltar
      g.strokeStyle = '#3d4a4e';
      g.lineWidth = Math.max(2, 0.003 * k);
      g.beginPath();
      g.moveTo(x - r * 1.2, y + h);
      g.lineTo(x - r * 1.2, y - h * 0.85);
      g.lineTo(x + r * 1.2, y - h * 0.85);
      g.lineTo(x + r * 1.2, y + h);
      g.stroke();
    }
  }
  // Tem condensador em cima?
  crowned(it) {
    return this.pipes.some((p) => p.kind === 'reflux' && p.from === it.d.id);
  }

  condenser(it) {
    const g = this.g, k = this.cam.scale, x = this.sx(it.x), y = this.sy(this.base(it)), top = y - 0.3 * k;
    // Junta, tubo interno com bolas e camisa de água.
    g.fillStyle = it.d.cool > 0 ? 'rgba(150,200,222,.45)' : 'rgba(255,255,255,.4)';
    g.strokeStyle = '#86a3ab';
    g.lineWidth = Math.max(1.6, 0.002 * k);
    g.beginPath();
    g.roundRect(x - 0.02 * k, top + 0.03 * k, 0.04 * k, 0.225 * k, 0.012 * k);
    g.fill();
    g.stroke();
    for (const [side, h] of [[1, 0.075], [-1, 0.24]]) { // entrada embaixo, saída em cima
      g.beginPath();
      g.moveTo(x + side * 0.02 * k, y - h * k);
      g.lineTo(x + side * 0.032 * k, y - h * k);
      g.lineWidth = 0.007 * k;
      g.strokeStyle = it.d.cool > 0 ? '#7fb6cd' : '#b9c8cc';
      g.stroke();
    }
    g.fillStyle = 'rgba(255,255,255,.7)';
    g.strokeStyle = '#86a3ab';
    g.lineWidth = Math.max(1.4, 0.0016 * k);
    g.beginPath();
    const r = 0.0065 * k;
    g.moveTo(x - r, y);
    const wall = (side) => {
      for (let i = 0; i <= 48; i++) {
        const h = side < 0 ? i / 48 : 1 - i / 48, in_ = h > 0.2 && h < 0.8;
        const b = in_ ? Math.abs(Math.sin(((h - 0.2) / 0.6) * Math.PI * 4)) * 0.0065 * k : 0;
        g.lineTo(x + side * (r + b), y - h * 0.3 * k);
      }
    };
    wall(-1);
    wall(1);
    g.fill();
    g.stroke();
  }

  // Condensado escorrendo e vapor que escapa por cima.
  drip(it, x, y, dt) {
    const g = this.g, k = this.cam.scale;
    const p = this.pipes.find((q) => q.kind === 'reflux' && q.to === it.d.id);
    if (it.d.T > 25 && p && Math.abs(p.rate) > 1e-6) {
      if (this.moving) it.drop = ((it.drop || 0) + dt * 0.7) % 1;
      g.fillStyle = 'rgba(70,132,160,.9)';
      for (let i = 0; i < 6; i++) {
        const f = (i / 6 + (it.drop || 0)) % 1;
        g.beginPath();
        g.arc(x + (i % 2 ? 1 : -1) * 0.0036 * k, y - (1 - f) * 0.24 * k, 0.0018 * k, 0, 7);
        g.fill();
      }
    }
    this.vapor(it, x, y - 0.3 * k, dt);
  }

  puddle(it) {
    const mL = it.d.spill;
    if (mL < 0.05) return;
    const g = this.g, w = Math.min(Math.sqrt(mL) * 0.009, 0.14) * this.cam.scale;
    g.fillStyle = css(mix(it.stain, [120, 150, 160], 0.25), 0.8);
    g.beginPath();
    g.ellipse(this.sx(it.x), this.benchY + 3, w, 4.5, 0, 0, 7);
    g.fill();
  }

  shards(it) {
    const g = this.g, k = this.cam.scale, x = this.sx(it.x);
    const y = it.d.kind === 'condensador' ? this.benchY : this.sy((it.z ?? it.d.z) + PLATE);
    g.fillStyle = 'rgba(214,232,236,.85)';
    g.strokeStyle = '#86a3ab';
    g.lineWidth = 1.2;
    for (let i = 0; i < 9; i++) {
      const cx = x + (rnd(i + it.d.id * 13) * 2 - 1) * 0.05 * k, s = (0.006 + 0.012 * rnd(i + 50)) * k, a = rnd(i + 20) * 1.6;
      const floor = Math.abs(cx - x) < 0.045 * k ? y : this.benchY;
      g.beginPath();
      g.moveTo(cx - s, floor);
      g.lineTo(cx - s * 0.3 + s * a * 0.4, floor - s * (0.8 + a));
      g.lineTo(cx + s, floor - s * 0.2);
      g.lineTo(cx + s * 0.6, floor);
      g.closePath();
      g.fill();
      g.stroke();
    }
  }

  // Trajeto do tubo: sai de uma ponta, sobe acima das bocas e desce na outra.
  route(p) {
    const ends = [p.from, p.to].map((id) => this.items.get(id));
    if (!ends[0] || !ends[1]) return null;
    const dip = p.kind === 'siphon' ? [0.008, 0.008] : p.kind === 'bubbler' ? [null, 0.012] : [null, null];
    const pts = ends.map((it, i) => {
      const s = SHAPES[it.d.kind], mouth = this.base(it) + s.top;
      const side = Math.sign(ends[1 - i].x - it.x) || 1, shift = side * s.neck * 0.45;
      return { x: it.x + shift, low: dip[i] == null ? mouth - 0.012 : this.base(it) + dip[i], mouth, tip: dip[i], it };
    });
    return pts;
  }

  carries(p) { return p.what === 'liquido' && Math.abs(p.rate) > 1e-10; }
  tubeColor(p) {
    const from = this.items.get(p.rate >= 0 ? p.from : p.to);
    return from ? css(mix(from.stain, [90, 140, 160], 0.25).map((c) => Math.round(c / 8) * 8)) : '#eef4f4';
  }

  // Raio das curvas e altura do trecho de cima, em pixels.
  bend(a, b) {
    return {
      ax: this.sx(a.x), bx: this.sx(b.x), ay: this.sy(a.low), by: this.sy(b.low), top: this.sy(Math.max(a.mouth, b.mouth) + 0.045),
      r: Math.min(0.03 * this.cam.scale, Math.abs(this.sx(b.x) - this.sx(a.x)) / 2),
    };
  }

  tube(p) {
    const pts = p.kind !== 'reflux' && this.route(p);
    if (!pts) return;
    const g = this.g, q = this.bend(...pts), w = Math.max(5, 0.0075 * this.cam.scale);
    g.beginPath();
    g.moveTo(q.ax, q.ay);
    g.arcTo(q.ax, q.top, q.bx, q.top, q.r);
    g.arcTo(q.bx, q.top, q.bx, q.by, q.r);
    g.lineTo(q.bx, q.by);
    g.strokeStyle = '#7f979e'; g.lineWidth = w; g.stroke();
    g.strokeStyle = this.carries(p) ? this.tubeColor(p) : '#eef4f4'; g.lineWidth = w - 2.6; g.stroke();
    // Torneira no meio do trecho de cima: a haste mostra a abertura.
    const mx = (q.ax + q.bx) / 2, my = q.top;
    g.fillStyle = '#4a5a5f';
    g.beginPath(); g.arc(mx, my, w * 0.95, 0, 7); g.fill();
    g.strokeStyle = p.valve > 0 ? '#ffffff' : '#f2b8a8';
    g.lineWidth = 2.4;
    const t = (1 - p.valve) * Math.PI / 2;
    g.beginPath(); g.moveTo(mx - Math.cos(t) * w * 0.7, my - Math.sin(t) * w * 0.7); g.lineTo(mx + Math.cos(t) * w * 0.7, my + Math.sin(t) * w * 0.7); g.stroke();
  }

  // Pontos que andam no sentido do escoamento.
  flow(p, dt) {
    const pts = p.kind !== 'reflux' && this.route(p);
    if (!pts) return;
    const [a, b] = pts, liquid = this.carries(p), size = Math.abs(p.rate);
    if (p.kind === 'bubbler') b.it.tip = p.what === 'gas' && p.rate > 0 ? b.tip : undefined;
    const speed = p.what === 'nada' ? 0 : Math.min(size * (liquid ? 4e6 : 3e5), 60);
    if (speed < 0.4) return;
    const gap = 16, at = (this.flowing ??= {});
    if (this.moving) at[p.id] = ((at[p.id] || 0) + Math.sign(p.rate) * dt * (12 + speed) + gap) % gap;
    const q = this.bend(a, b), g = this.g, side = Math.sign(q.bx - q.ax) || 1;
    const up = q.ay - q.top, over = Math.abs(q.bx - q.ax), down = q.by - q.top, mid = up + over / 2;
    g.fillStyle = liquid ? 'rgba(255,255,255,.9)' : '#0b6470';
    for (let s = at[p.id] || 0; s < up + over + down; s += gap) {
      if (Math.abs(s - mid) < 10) continue; // a torneira
      let x, y;
      if (s < up) [x, y] = [q.ax, q.ay - s];
      else if (s < up + over) [x, y] = [q.ax + side * (s - up), q.top];
      else [x, y] = [q.bx, q.top + s - up - over];
      // Nas curvas, puxa o ponto para dentro do arco.
      for (const [cx, dir] of [[q.ax, side], [q.bx, -side]]) {
        const ox = cx + dir * q.r, oy = q.top + q.r;
        if ((x - ox) * dir < 0 && y < oy) {
          const n = Math.hypot(x - ox, y - oy);
          [x, y] = [ox + ((x - ox) * q.r) / n, oy + ((y - oy) * q.r) / n];
        }
      }
      g.beginPath(); g.arc(x, y, 1.8, 0, 7); g.fill();
    }
  }

  label(id, it) {
    if (it.d.kind === 'condensador') return;
    const g = this.g, x = this.sx(it.x), y = this.benchY + 14, on = id === this.selected;
    const room = this.cam.scale * 0.118;
    g.textAlign = 'center';
    g.textBaseline = 'top';
    g.font = '600 13px system-ui, "Segoe UI", Roboto, sans-serif';
    const name = room < 88 ? it.short : it.name;
    if (on) {
      const w = Math.max(g.measureText(name).width + 18, 44);
      g.fillStyle = '#d6eef0';
      g.beginPath(); g.roundRect(x - w / 2, y - 3, w, 21, 6); g.fill();
    }
    g.fillStyle = on ? '#0a3d45' : '#f0f5f5';
    g.fillText(name, x, y);
    g.font = '13px system-ui, "Segoe UI", Roboto, sans-serif';
    g.fillStyle = '#c3cfd1';
    const status = { vazio: 'vazio', seco: 'sem água', quebrado: 'quebrado', parado: 'parado' }[it.d.state];
    g.fillText(status || room < 58 && `${Math.round(it.d.T)}°` || `${it.d.T.toLocaleString('pt-BR', { minimumFractionDigits: 1, maximumFractionDigits: 1 })} °C`, x, y + 21);
  }
}
