'use strict';

const $ = id => document.getElementById(id);
const repo = 'https://github.com/k4yde/vo2-w-mo/blob/v1.1.0/data/';
const sections = [
  ['distortions', 'Local distortions', 'W − Mo force components',
   'The signs give the ordering along each distortion. The final three columns compare the full substitution forces relative to pristine VO₂.',
   'Forces and norms in eV/Å. U is the V 3d Hubbard parameter. See Table S5.',
   'S1-structure.md', 'replay.py'],
  ['level-shifts', 'Level shifts', 'Shifts of the dopant d levels',
   'Each row compares a shifted cell with its own unshifted reference. The two level changes use the valence-band maximum and the mean apical O 2p level as references.',
   'Applied shifts, ΔLᵥ, ΔLₚ and gaps in eV. Changes in breathing (B), equalization (E) and pair stretching (P) forces in eV/Å. See §S2.4.',
   'S2-classification.md', 'replay.py'],
  ['projectors', 'Projectors', 'Breathing force by projector',
   'The two projectors give opposite changes in total breathing force for each dopant. The residual changes have the same sign within each cell.',
   'Force changes in eV/Å. Residual = total − removed. Removed includes the explicit perturbation force and the change in V 3d Hubbard force. C+ denotes the positive-sign local operator. See §3.3 and §S4. The linked script checks the Mo rows.',
   'W800-tables.json', 'replay.py'],
  ['reconstruction', 'Reconstruction', 'Reconstructing the Mo response',
   'Compare the six 2p responses with all twelve 2p and 2s responses in Mo800. The uniform d-shift component is removed from the odd residual force and its reconstruction.',
   'Dimensionless ratios. Relative squared errors converted from fractions to percentages. See Table S6.1.',
   'S6-reconstruction.md', 'patterns.py'],
  ['exchange', 'Response exchange', 'Exchanging W and Mo responses',
   'The target sets the weights and projection. The responses column identifies which dopant supplies the twelve single-bond vectors. Compare rows with the same target and atom group.',
   'Projected responses. Ratios calculated from Cartesian components in eV/Å. See Fig. 5(f).',
   'final.csv', 'cross.py'],
  ['force-difference', 'W − Mo difference', 'Total W − Mo force difference',
   'The target here is the unprojected total force difference on ten V sites. The sum combines hopping and mean d-level estimates. The last three rows test the sensitivity to the force definition and to rescaling.',
   'W800 minus Mo800. The residual d-level estimate removes the Hubbard contribution including the direct shift force. Doubling the orbital-wise mean weights is a post hoc control. See §3.6 and Table S6.9.',
   'S4-replay.md', 'force_difference.py']
];

const names = ['W responses', 'Mo norms only', 'Mo directions only', 'Mo responses'];
const fixed = n => n.toFixed(3).replace('-', '−');
const signed = n => (n > 0 ? '+' : '') + fixed(n);
const number = n => n === null ? '—' : fixed(n);
const label = i => i < 6 ? '2p' : '2s';
let selected = 0;
let records;
let results;
let structure;
let vectors;
const active = new Set();

function table([columns, ...values], title) {
  const head = columns.map(c => '<th scope="col">' + c + '</th>').join('');
  const body = values.map(row => '<tr>' + row.map(c => '<td>' + c + '</td>').join('') + '</tr>').join('');
  return '<table aria-label="' + title + '"><thead><tr>' + head + '</tr></thead><tbody>' + body + '</tbody></table>';
}

function chooseTable() {
  const match = sections.findIndex(s => '#' + s[0] === location.hash);
  if (match < 0 && $('table-title').textContent) return;
  const idx = Math.max(0, match);
  const [key, , title, desc, units, source, script] = sections[idx];
  $('table-title').textContent = title;
  $('description').textContent = desc;
  $('units').textContent = units;
  $('values').innerHTML = table(records.tables[key], title);
  $('values').scrollLeft = 0;
  $('table-links').innerHTML = '<a class="download" href="' + key + '.csv" download>Download CSV ↓</a>' +
    '<a href="' + repo + source + '">Source data ↗</a><a href="' + repo + script + '">Analysis script ↗</a>';
  [...$('sections').children].forEach((link, i) => {
    if (i === idx) link.setAttribute('aria-current', 'true');
    else link.removeAttribute('aria-current');
  });
}

function setupTables() {
  sections.forEach(([key, title], i) => {
    const link = document.createElement('a');
    link.href = '#' + key;
    link.innerHTML = '<span>3.' + (i + 1) + '</span> ' + title;
    $('sections').append(link);
  });
  chooseTable();
  $('results').hidden = false;
  navigate();
}

function navigate() {
  if (['#weights', '#vectors', '#reproduce'].includes(location.hash)) {
    if (location.hash !== '#reproduce') $(location.hash.slice(1)).open = true;
    $(location.hash.slice(1)).scrollIntoView();
  } else if (!$('results').hidden &&
             (location.hash === '#results' || sections.some(s => '#' + s[0] === location.hash))) {
    chooseTable();
    $('results').scrollIntoView();
  }
}

// Each record holds two signed projections followed by the projected Cartesian
// vector in target-norm units. Sum the vectors before taking the norm.
function sumTerms(group, variant) {
  const values = new Float64Array(2 + 3 * group.sites.length);
  for (const i of active) {
    group.terms[i][variant].forEach((v, j) => { values[j] += v; });
  }
  const near = values[0], other = values[1], sum = near + other;
  const ratio = Math.hypot(...values.subarray(2));
  return {near, other, sum, ratio, cosine: ratio ? sum / ratio : null, xyz: values.subarray(2)};
}

function preset(test) {
  active.clear();
  for (let i = 0; i < 12; i++) if (test(i)) active.add(i);
  render();
}

function isolateOxygen(id) {
  const i = records.oxygen.indexOf(id);
  preset(j => j % 6 === i);
}

function setupControls() {
  records.oxygen.forEach((o, i) => {
    const col = document.createElement('div');
    const bond = document.createElement('button');
    bond.textContent = 'O' + o;
    bond.setAttribute('aria-label', 'Isolate O' + o + ', both orbitals');
    bond.onclick = () => isolateOxygen(o);
    col.append(bond);
    for (const k of [i, i + 6]) {
      const b = document.createElement('button');
      b.dataset.term = k;
      b.textContent = label(k);
      b.setAttribute('aria-label', 'O' + o + ' ' + label(k));
      b.onclick = () => {
        if (active.has(k)) active.delete(k);
        else active.add(k);
        render();
      };
      col.append(b);
    }
    $('bonds').append(col);
  });
  const sets = {both: () => true, p: i => i < 6, s: i => i >= 6, none: () => false};
  for (const button of $('presets').children) {
    button.onclick = () => preset(sets[button.dataset.preset]);
  }
  $('sites').onchange = render;
  $('reset').onclick = () => {
    structure?.reset();
    vectors?.reset();
    selected = 0;
    $('sites').value = '10';
    preset(sets.both);
  };
  names.forEach((name, i) => {
    const row = document.createElement('button');
    row.className = 'chartgrid row';
    row.innerHTML = '<span class="name">' + name + '</span><span class="track"></span>' +
      '<span class="net"></span><span class="norm"></span><span class="cos"></span>';
    row.onclick = () => { selected = i; render(); };
    $('rows').append(row);
  });
  $('save').onclick = download;
  $('reset').click();
}

function drawChart() {
  // Keep the target and the default range fixed, expanding only if necessary.
  const points = results.flatMap(r => [r.near, r.sum]);
  const lo = Math.min(0, Math.floor(Math.min(...points) * 2) / 2);
  const hi = Math.max(2.25, Math.ceil(Math.max(...points) * 2) / 2);
  const pos = x => 100 * (x - lo) / (hi - lo);
  let grid = '', ticks = '';
  for (let x = lo; x <= hi; x += .5) {
    const attrs = ' class="tick' + (x === 1 ? ' target' : '') + '" style="left:' + pos(x) + '%"';
    grid += '<i' + attrs + '></i>';
    ticks += '<span' + attrs + '>' + (x === 1 ? 'Target 1' : x) + '</span>';
  }
  $('scale').innerHTML = ticks;
  function arrow(start, end, type) {
    if (Math.abs(end - start) < 1e-9) return '';
    return '<i class="arrow ' + type + (end < start ? ' left' : '') +
      '" style="left:' + pos(Math.min(start, end)) + '%;width:' + Math.abs(pos(end) - pos(start)) + '%"></i>';
  }
  results.forEach(({near, other, sum, ratio, cosine}, i) => {
    const row = $('rows').children[i];
    row.setAttribute('aria-pressed', String(selected === i));
    row.setAttribute('aria-label', names[i] + ', pair ' + signed(near) + ', other ' + signed(other) +
      ', sum ' + fixed(sum) + ', norm ratio ' + fixed(ratio) + ', cosine ' + (cosine === null ? 'undefined' : fixed(cosine)));
    row.querySelector('.track').innerHTML = grid + arrow(0, near, 'near') + arrow(near, sum, 'other') +
      '<i class="join" style="left:' + pos(near) + '%"></i><i class="dot" style="left:' + pos(sum) + '%"></i>';
    row.querySelector('.net').textContent = fixed(sum);
    row.querySelector('.norm').textContent = fixed(ratio);
    row.querySelector('.cos').textContent = number(cosine);
  });
}

function render() {
  const group = records.groups[$('sites').value];
  results = names.map((_, i) => sumTerms(group, i));
  vectors?.update(group.sites, results.map(r => r.xyz), selected, names[selected], active);
  structure?.update(active, group.sites);
  drawChart();
  const r = results[selected];
  $('equation').innerHTML = '<strong>' + names[selected] + '</strong><span><b class="near">' +
    signed(r.near) + '</b> ' + (r.other < 0 ? '−' : '+') + ' <b class="other">' +
    fixed(Math.abs(r.other)) + '</b> = <b>' + fixed(r.sum) + '</b></span>';
  const delta = document.createElement('small');
  delta.textContent = selected ? 'Change from W   ' + signed(r.sum - results[0].sum)
    : 'Select a Mo row to compare with W';
  $('equation').append(delta);
  $('included').textContent = active.size === 12 ? 'All 12 terms' : active.size + ' / 12 · partial sum';
  for (const b of document.querySelectorAll('[data-term]')) {
    b.setAttribute('aria-pressed', String(active.has(Number(b.dataset.term))));
  }
  const byOrbital = [...active].every(i => i < 6);
  const current = active.size === 12 ? 'both' : !active.size ? 'none' :
    active.size === 6 && byOrbital ? 'p' : active.size === 6 && [...active].every(i => i >= 6) ? 's' : '';
  for (const b of $('presets').children) b.setAttribute('aria-pressed', String(b.dataset.preset === current));
  const rows = [['O site', 'Pair', 'Orbital', 'Weight', 'Pair term', 'Other term', 'Sum']];
  group.terms.forEach((term, i) => {
    if (!active.has(i)) return;
    const [a, b] = term[selected];
    rows.push(['O' + records.oxygen[i % 6], records.pairs[i % 6].map(v => 'V' + v).join(', '),
      label(i), fixed(records.weights[i]), signed(a), signed(b), signed(a + b)]);
  });
  $('terms').innerHTML = active.size ? table(rows, names[selected]) : 'Select at least one orbital to see contributions.';
}

function download() {
  const n = $('sites').value;
  const included = records.groups[n].terms.map((_, i) =>
    active.has(i) ? 'O' + records.oxygen[i % 6] + '_' + label(i) : '').filter(Boolean).join(' ');
  const rows = [['W_target_V_count', 'included_terms', 'responses', 'nearest_pair', 'other_V',
                 'signed_sum', 'norm_ratio', 'cosine']];
  results.forEach((r, i) => rows.push([n, included, records.cases[i], r.near, r.other, r.sum, r.ratio, r.cosine]));
  saveRows(rows, 'W800-V' + n + '-' + active.size + '-terms.csv');
}

function saveRows(rows, filename) {
  const csv = rows.map(row => row.join(',')).join('\r\n') + '\r\n';
  const url = URL.createObjectURL(new Blob([csv], {type: 'text/csv;charset=utf-8'}));
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 5000);
}

async function start() {
  const response = await fetch('records.json');
  if (!response.ok) throw Error('Data unavailable');
  records = await response.json();
  if (typeof makeVectors === 'function') {
    try {
      const field = await fetch('force-vectors.json');
      if (!field.ok) throw Error('Force vectors unavailable');
      vectors = makeVectors(await field.json(), records, () => structure?.draw());
    } catch (error) {
      $('model-help').prepend('Force arrows are unavailable. Reload to try again. ');
      console.error(error);
    }
  }
  if (typeof makeStructure === 'function') {
    structure = makeStructure(records, isolateOxygen, vectors);
  }
  setupControls();
  $('loading').hidden = true;
  document.querySelector('.experiment').hidden = false;
  setupTables();
}
window.addEventListener('hashchange', navigate);
for (const link of document.querySelectorAll('a[href="#weights"], a[href="#vectors"]')) {
  link.addEventListener('click', () => { $(link.hash.slice(1)).open = true; });
}
if (location.hash === '#weights') $('weights').open = true;
start().catch(() => {
  $('loading').hidden = false;
  $('loading').textContent = 'Could not load the interactive data. Reload this page or use the source files below.';
});
