// Motor: carrega o WebAssembly, faz o tempo passar e manda retratos. Roda numa Web Worker; se o navegador não
// permitir uma, roda na própria página. Por isso a função não pode usar nada de fora dela.
function engine(post) {
  const TICK = 1000 / 30;
  // Depois de uma pausa longa (aba escondida) o tempo perdido não é recuperado de uma vez.
  const MAX_GAP = 0.1;
  let x = null, speed = 1, running = false, last = 0, dead = false;
  let window_ = { real: 0, sim: 0, busy: 0 };
  const enc = new TextEncoder(), dec = new TextDecoder();

  const read = (len) => dec.decode(new Uint8Array(x.memory.buffer, x.lab_output(), len));
  const command = (line) => {
    const b = enc.encode(line);
    const at = x.lab_input(b.length);
    new Uint8Array(x.memory.buffer, at, b.length).set(b);
    return JSON.parse(read(x.lab_command()));
  };
  const snap = () => post({ type: 'snap', snap: JSON.parse(read(x.lab_snapshot())) });
  // Um erro interno deixa a memória do simulador num estado qualquer: só uma bancada nova resolve.
  const guard = (f) => {
    if (dead || !x) return;
    try { f(); } catch (e) { dead = true; post({ type: 'crash', message: String(e) }); }
  };

  setInterval(() => guard(() => {
    const now = performance.now();
    const gap = Math.min((now - last) / 1000, MAX_GAP);
    last = now;
    if (!running) return;
    x.lab_advance(gap * speed);
    snap();
    window_.real += gap;
    window_.sim += gap * speed;
    window_.busy += (performance.now() - now) / 1000;
    if (window_.real >= 1) {
      post({ type: 'load', busy: window_.busy / window_.real, late: window_.busy > window_.real });
      window_ = { real: 0, sim: 0, busy: 0 };
    }
  }), TICK);

  let module = null;
  const start = async (seed) => {
    x = null;
    const inst = await WebAssembly.instantiate(module, {});
    x = inst.exports;
    dead = false;
    const catalog = JSON.parse(read(x.lab_reset(seed)));
    last = performance.now();
    post({ type: 'ready', catalog });
  };

  return async (m) => {
    if (m.type === 'load') {
      try {
        module = await WebAssembly.compile(m.wasm);
        await start(m.seed);
      } catch (e) { post({ type: 'crash', message: String(e) }); }
    } else if (m.type === 'reset') {
      await start(m.seed);
    } else if (m.type === 'run') {
      running = m.running;
      speed = m.speed;
      window_ = { real: 0, sim: 0, busy: 0 };
    } else if (m.type === 'cmd') {
      // Os comandos de uma mensagem valem em ordem; o primeiro erro interrompe o resto.
      guard(() => {
        const out = [];
        for (const line of m.lines) {
          const r = command(line);
          out.push(r);
          if (!r.ok) break;
        }
        x.lab_advance(0); // mistura já, mesmo em pausa
        post({ type: 'reply', tag: m.tag, out });
        snap();
      });
    }
  };
}
