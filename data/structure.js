'use strict';

// Tables S1 and S4 and the u34_W800 / u34_Mo800 SCF inputs, release v1.1.0.
// One-based site, fractional coordinates, nearest local periodic image.
// The V images are relative to the same dopant as their bridging oxygens.
function makeStructure(data, isolate, vectors) {
  const cell = [[11.486, 0, 0], [0, 9.034, 0], [-5.791785939, 0, 9.056363268]];
  const sites = [
    [1, [0.121, 0.4875, 0.0125], [0, 0, 0]],
    [2, [0.121, 0.2625, 0.2625], [0, 0, 0]],
    [3, [0.379, 0.2375, 0.2375], [0, 0, 0]],
    [9, [0.195, 0.345, 0.145], [0, 0, 0]],
    [14, [0.121, 0.2625, 0.7625], [0, 0, -1]],
    [22, [0.195, 0.405, 0.895], [0, 0, -1]],
    [26, [0.121, 0.7625, 0.2625], [0, 0, 0]],
    [27, [0.379, 0.7375, 0.2375], [0, 0, 0]],
    [29, [0.05, 0.605, 0.1], [0, 0, 0]],
    [35, [0.305, 0.595, 0.105], [0, 0, 0]],
    [38, [0.121, 0.7625, 0.7625], [0, 0, -1]],
    [40, [0.379, 0.5125, 0.9875], [0, 0, -1]],
    [42, [0.05, 0.645, 0.85], [0, 0, -1]],
    [63, [0.879, 0.2375, 0.7375], [-1, 0, -1]],
    [68, [0.95, 0.395, 0.9], [-1, 0, -1]],
    [87, [0.879, 0.7375, 0.7375], [-1, 0, -1]],
    [88, [0.879, 0.5125, 0.9875], [-1, 0, -1]],
  ];
  const origin = sites[0][1];
  const atoms = new Map(sites.map(([id, f, n]) => {
    const xyz = cell.map((_, j) =>
      cell.reduce((s, row, k) => s + (f[k] + n[k] - origin[k]) * row[j], 0));
    return [id, {id, xyz, type: id === 1 ? 'M' : data.oxygen.includes(id) ? 'O' : 'V'}];
  }));
  const oxygens = data.oxygen.map(id => atoms.get(id));
  const neighbours = new Map(oxygens.map((o, i) => [o.id, data.pairs[i]]));
  const length = o => Math.hypot(...o.xyz);
  const sorted = [...oxygens].sort((a, b) => length(a) - length(b));
  const position = o => [9, 42].includes(o.id) ? 'Apical' : 'Equatorial';
  const pairText = o => neighbours.get(o.id).map(v => 'V' + v).join(', ');
  const el = id => document.getElementById(id);
  const canvas = el('crystal');
  const ctx = canvas.getContext('2d');
  const labels = el('atom-labels');
  const buttons = new Map();
  let group = new Set(data.groups['10'].sites);
  let included = new Set(data.oxygen);
  let hover = null;
  let drag = null;
  let width, height, frame;
  let basis, arrows = [];

  // Positions and Cartesian force vectors use exactly the same camera.
  function view(v) {
    return [0, 1, 2].map(j => v.reduce((s, x, i) => s + x * basis[i][j], 0));
  }

  // Orthonormal rotations preserve all bond lengths. Positive z faces the viewer.
  function rotate(a, b, angle) {
    const r = angle * Math.PI / 180;
    return [a * Math.cos(r) - b * Math.sin(r), a * Math.sin(r) + b * Math.cos(r)];
  }

  function turn([x, y, z], yaw, pitch, roll = 0) {
    [z, x] = rotate(z, x, yaw);
    [y, z] = rotate(y, z, pitch);
    [x, y] = rotate(x, y, roll);
    return [x, y, z];
  }

  function reset() {
    hover = null;
    basis = [[1,0,0], [0,1,0], [0,0,1]].map(v => turn(v, -4, 78, 21));
    draw();
  }

  function spin(dx, dy) {
    // Rotate about the screen axes, even after changing the viewing angle.
    basis = basis.map(v => turn(v, dx, dy));
    draw();
  }

  function project(atom, scale) {
    const [x, y, z] = view(atom.xyz);
    const radius = {M: 20, O: 12, V: 8.7}[atom.type];
    Object.assign(atom, {x: width / 2 + x * scale, y: height / 2 - y * scale,
      z: z * scale, r: radius * Math.max(.60, Math.min(1.12, scale / 36)) * (1 + z * 0.024)});
  }

  function line(a, b, colour, size) {
    ctx.beginPath();
    ctx.moveTo(a.x, a.y);
    ctx.lineTo(b.x, b.y);
    ctx.strokeStyle = colour;
    ctx.lineWidth = size;
    ctx.stroke();
  }

  function sphere(a, focus, pair) {
    const {x, y, r, id, type} = a;
    const tones = type === 'M' ? ['#fff3c7', '#d59534', '#885012'] :
      type === 'O' ? ['#ffdbca', '#e16642', '#932b1f'] :
      pair.includes(id) && group.has(id) ? ['#b4f5d4', '#148776', '#055549'] :
      ['#e2effb', '#6687a4', '#324b65'];
    const grad = ctx.createRadialGradient(x - .34*r, y - .4*r, .04*r, x, y, r);
    tones.forEach((c, i) => grad.addColorStop([0, .54, 1][i], c));
    ctx.globalAlpha = type === 'V' ? (!group.has(id) ? .16 :
      focus && !pair.includes(id) ? .39 : 1) : type === 'O' &&
      !included.has(id) && id !== focus ? .32 : 1;
    ctx.beginPath();
    ctx.arc(x, y, r, 0, 2 * Math.PI);
    ctx.fillStyle = grad;
    ctx.fill();
    if (id === focus || (pair.includes(id) && group.has(id))) {
      ctx.beginPath();
      ctx.arc(x, y, r + 3, 0, 2 * Math.PI);
      ctx.strokeStyle = '#087063';
      ctx.lineWidth = 1.65;
      ctx.stroke();
    }
    ctx.globalAlpha = 1;
  }

  // Find a nearby free label position, accounting for all projected sites.
  function place(a, w, h, boxes) {
    const angle = Math.atan2(a.y - height / 2, a.x - width / 2);
    let best, cost = Infinity;
    for (let step = 0; step < 5; step++) {
      for (let i = 0; i < 24; i++) {
        const t = angle + (i % 2 ? 1 : -1) * Math.ceil(i/2) * Math.PI / 12;
        const x = a.x + Math.cos(t) * (a.r + w/2 + 6 + 12*step);
        const y = a.y + Math.sin(t) * (a.r + h/2 + 6 + 12*step);
        if (x < w/2 + 2 || x > width - w/2 - 2 || y < h/2 + 2 || y > height - h/2 - 2) continue;
        let score = i + 9*step;
        for (const box of boxes) {
          if (Math.abs(x-box.x) < (w+box.w)/2 + 2 && Math.abs(y-box.y) < (h+box.h)/2 + 2) score += box.cost || 1000;
        }
        for (const p of atoms.values()) {
          if (Math.hypot(Math.max(0, Math.abs(p.x-x) - w/2),
                         Math.max(0, Math.abs(p.y-y) - h/2)) < p.r + 2) score += 90;
        }
        if (score < cost) { cost = score; best = {x, y, w, h}; }
        if (!cost) break;
      }
      if (cost < 25) break;
    }
    boxes.push(best);
    return best;
  }

  function leader(atom, point, colour) {
    const dx = point.x - atom.x, dy = point.y - atom.y;
    const t = (atom.r + 1) / Math.hypot(dx, dy);
    line({x: atom.x + dx*t, y: atom.y + dy*t}, point, colour, 1);
  }

  function draw() {
    cancelAnimationFrame(frame);
    frame = requestAnimationFrame(paint);
  }

  function paint() {
    if (!width || !height) return;
    ctx.clearRect(0, 0, width, height);
    const radius = Math.min(width, height) / 2 - 10;
    const scale = radius / (atoms.size > 17 ? 8.2 : arrowsEnabled() ? 4.85 : 3.95);
    for (const a of atoms.values()) project(a, scale);
    arrows = vectors?.layout(atoms, view, radius, scale) || [];
    const focus = hover || (included.size === 1 ? [...included][0] : null);
    const pair = neighbours.get(focus) || [];
    const centre = atoms.get(1);
    const layers = [];
    // Draw short segments at their own depths so rear bonds pass behind atoms.
    function bond(a, b, colour, size) {
      let p = a;
      for (let i = 1; i <= 18; i++) {
        const q = {x: a.x + (b.x-a.x)*i/18, y: a.y + (b.y-a.y)*i/18, z: a.z + (b.z-a.z)*i/18};
        const from = p;
        layers.push({z: (p.z + q.z)/2, draw: () => line(from, q, colour, size)});
        p = q;
      }
    }
    ctx.lineCap = 'round';
    for (const o of oxygens) {
      const lit = focus === o.id;
      bond(centre, o, lit ? '#087063' : included.has(o.id) ? '#879f9e' : '#dce5e3', lit ? 6 : 4);
      for (const id of neighbours.get(o.id)) {
        const picked = lit && group.has(id);
        bond(o, atoms.get(id), picked ? '#229782' : focus ? '#dce5e3' : '#bdcccf', picked ? 4 : 2.6);
      }
    }
    for (const a of atoms.values()) {
      layers.push({z: a.z + a.r, draw: () => sphere(a, focus, pair)});
    }
    layers.sort((a,b) => a.z - b.z).forEach(item => item.draw());
    const boxes = [];
    for (const arrow of arrows) {
      drawVector(ctx, arrow);
      for (const t of [.4, .7, 1]) {
        boxes.push({x:arrow.x + arrow.dx*t, y:arrow.y + arrow.dy*t, w:8, h:8, cost:65});
      }
    }
    ctx.font = 'bold 12px system-ui';
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';
    for (const o of oxygens) {
      const tag = buttons.get(o.id);
      const point = place(o, 40, 25, boxes);
      leader(o, point, '#536961');
      tag.style.left = point.x + 'px';
      tag.style.top = point.y + 'px';
      tag.classList.toggle('highlight', o.id === focus);
      tag.classList.toggle('dim', !included.has(o.id) && o.id !== focus);
    }
    const marked = arrows.find(a => a.marked)?.id;
    for (const id of new Set(marked ? [marked, ...pair] : pair)) {
      const a = atoms.get(id);
      const point = place(a, 32, 18, boxes);
      const colour = id === marked ? '#87145d' : group.has(id) ? '#065b50' : '#738581';
      leader(a, point, colour);
      ctx.fillStyle = '#f6faf8';
      ctx.fillRect(point.x - 16, point.y - 9, 32, 18);
      ctx.fillStyle = colour;
      ctx.fillText('V' + id, point.x, point.y);
    }
    info(focus);
  }

  function info(id) {
    const dest = el('site-info');
    let title, description;
    if (id) {
      const o = atoms.get(id);
      const suffix = id === 9 ? ' · shortest' : id === 42 ? ' · longest' : '';
      title = 'O' + id + ' · ' + length(o).toFixed(3) + ' Å · ' + position(o) + suffix;
      const pair = neighbours.get(id);
      description = 'Nearest V sites: ' + pairText(o);
      if (pair.includes(88)) description += group.has(88) ? ' (V88 is the dimer partner)' : ' (V88 excluded)';
      if (hover && !(included.size === 1 && included.has(id))) description += ' · Preview';
    } else {
      title = included.size === 6 ? 'Six oxygen neighbours' :
        included.size + ' of 6 bonds included';
      description = 'Select an O atom to see its distance and nearest V pair.';
    }
    if (dest.firstElementChild.textContent !== title || dest.lastElementChild.textContent !== description) {
      dest.firstElementChild.textContent = title;
      dest.lastElementChild.textContent = description;
    }
  }

  function arrowsEnabled() {
    return vectors && el('field').value !== 'off';
  }
  function pick(e) {
    const rect = canvas.getBoundingClientRect();
    const distance = a => Math.hypot(a.x - e.clientX + rect.left, a.y - e.clientY + rect.top);
    return [...atoms.values()].filter(a =>
      (a.type === 'O' || (a.type === 'V' && arrowsEnabled() && group.has(a.id))) &&
      distance(a) <= a.r + 5)
      .sort((a, b) => distance(a) - distance(b) || b.z - a.z)[0]?.id || null;
  }
  function preview(id) {
    canvas.style.cursor = id ? 'pointer' : 'grab';
    const oxygen = atoms.get(id)?.type === 'O' ? id : null;
    if (hover === oxygen) return;
    hover = oxygen;
    draw();
  }
  function select(id) {
    preview(null);
    if (atoms.get(id).type === 'V') vectors.inspect(id);
    else isolate(id);
  }

  const table = document.createElement('table');
  table.innerHTML = '<thead><tr><th scope="col">Site</th><th scope="col">Position</th>' +
    '<th scope="col">Distance (Å)</th><th scope="col">Nearest V pair</th></tr></thead>';
  const body = table.createTBody();
  el('site-table').append(table);
  for (const o of sorted) {
    const tag = document.createElement('button');
    tag.type = 'button';
    tag.textContent = 'O' + o.id;
    tag.setAttribute('aria-label', 'Select O' + o.id + ', ' + position(o) + ', ' +
      length(o).toFixed(3) + ' angstroms, adjacent to ' + pairText(o));
    tag.onclick = () => select(o.id);
    tag.onpointerenter = e => { if (e.pointerType === 'mouse') preview(o.id); };
    tag.onpointerleave = () => preview(null);
    tag.onfocus = () => preview(o.id);
    tag.onblur = () => preview(null);
    labels.append(tag);
    buttons.set(o.id, tag);
    const row = body.insertRow();
    const link = document.createElement('button');
    link.type = 'button';
    link.textContent = tag.textContent;
    link.onclick = () => {
      select(o.id);
      tag.focus({preventScroll: true});
      el('structure').scrollIntoView({block: 'start'});
    };
    row.insertCell().append(link);
    for (const item of [position(o), length(o).toFixed(6), pairText(o)]) row.insertCell().textContent = item;
  }

  canvas.onpointerdown = e => {
    if (!e.isPrimary || e.button !== 0) return;
    canvas.setPointerCapture(e.pointerId);
    drag = {x: e.clientX, y: e.clientY, id: pick(e), moved: false};
    canvas.style.cursor = 'grabbing';
  };
  canvas.onpointermove = e => {
    if (!e.isPrimary) return;
    if (!drag) { if (e.pointerType === 'mouse') preview(pick(e)); return; }
    const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
    if (!drag.moved && Math.hypot(dx, dy) < 4) return;
    drag.moved = true;
    hover = null;
    drag.x = e.clientX;
    drag.y = e.clientY;
    spin(dx * .65, dy * .65);
  };
  canvas.onpointerup = e => {
    if (!drag || !e.isPrimary) return;
    if (!drag.moved && drag.id) select(drag.id);
    drag = null;
    canvas.style.cursor = 'grab';
  };
  canvas.onlostpointercapture = () => { drag = null; canvas.style.cursor = 'grab'; };
  canvas.onpointerleave = () => { if (!drag) preview(null); };
  canvas.onkeydown = e => {
    if (e.key === 'Home') reset();
    else if (e.key === 'ArrowLeft') spin(-10, 0);
    else if (e.key === 'ArrowRight') spin(10, 0);
    else if (e.key === 'ArrowUp') spin(0, -10);
    else if (e.key === 'ArrowDown') spin(0, 10);
    else return;
    e.preventDefault();
  };
  el('home-view').onclick = reset;
  el('structure').hidden = false;
  const resize = new ResizeObserver(() => {
    width = canvas.clientWidth;
    height = canvas.clientHeight;
    const ratio = Math.min(window.devicePixelRatio || 1, 3);
    canvas.width = Math.round(width * ratio);
    canvas.height = Math.round(height * ratio);
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    draw();
  });
  resize.observe(canvas);
  reset();
  return {
    reset, draw,
    update(active, ids) {
      included = new Set([...active].map(i => data.oxygen[i % 6]));
      group = new Set(ids);
      if (vectors) {
        for (const [id, atom] of atoms) if (atom.extra && !group.has(id)) atoms.delete(id);
        for (const id of ids) {
          if (!atoms.has(id)) atoms.set(id, {id, type:'V', extra:true, xyz:vectors.positions[id].position});
        }
      }
      for (const [id, tag] of buttons) {
        const only = included.size === 1 && included.has(id);
        tag.setAttribute('aria-pressed', String(only));
        el('bonds').children[data.oxygen.indexOf(id)].firstElementChild.classList.toggle('isolated', only);
      }
      draw();
    }
  };
}
