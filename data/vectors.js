'use strict';

// Projected site vectors use the same atom and Cartesian order as records.json.
// Total forces instead use the T columns of S4.4, converted from Ry/bohr.
function makeVectors(source, records, redraw) {
  const field = $('field');
  const probe = $('probe');
  const sets = source.projectedTarget;
  for (const [n, group] of Object.entries(records.groups)) {
    if (sets[n].length !== 3 * group.sites.length ||
        group.sites.some(id => !source.sites[id])) throw Error('Inconsistent V records');
  }
  const digits = x => x.toFixed(5).replace('-', '−');
  const names = {target:'Direct calculation (W)', sum:'Single-bond reconstruction',
    W:'W800 total force', Mo:'Mo800 total force'};
  const styles = {target:'direct', sum:'reconstructed', W:'', Mo:''};
  const short = {target:'Direct', sum:'Sum', W:'W800', Mo:'Mo800'};
  const axes = ['F<sub>x</sub>', 'F<sub>y</sub>', 'F<sub>z</sub>'];
  let ids, fields, selected, variant, terms, modes;
  let forces = new Map();
  const chosen = () => Number(probe.value);
  function inspect(id) {
    if (!forces.has(id)) return;
    probe.value = id;
    const lines = forces.get(id).map(({kind,f}) =>
      '<tr class="' + styles[kind] + '"><th scope="row">' + short[kind] + '</th>' +
      [Math.hypot(...f), ...f].map(x => '<td>' + digits(x) + '</td>').join('') + '</tr>');
    $('components').innerHTML = '<table aria-label="V' + id + ' vectors in eV per angstrom"><thead><tr>' +
      ['V' + id, '|F|', ...axes].map(key => '<th scope="col">' + key + '</th>').join('') +
      '</tr></thead><tbody>' + lines.join('') + '</tbody></table>';
    for (const row of $('vector-table').querySelectorAll('tbody tr')) {
      row.classList.toggle('reading', row.cells[0].textContent === 'V' + id);
    }
    redraw();
  }

  function refresh() {
    const mode = field.value;
    const hidden = mode === 'off';
    for (const key of ['vector-card', 'arrow-note', 'vectors']) $(key).hidden = hidden;
    $('response-key').hidden = mode !== 'both';
    forces = new Map();
    if (hidden) { redraw(); return; }
    modes = mode === 'both' ? ['target','sum'] : [mode];
    const rows = [['Site', 'Field', ...axes, '|F|']];
    for (const [i, id] of ids.entries()) {
      forces.set(id, modes.map(kind => {
        const vector = kind === 'target' ? sets[ids.length] : fields[selected];
        const f = source.sites[id][kind] ?? Array.from(vector.slice(3*i, 3*i+3));
        rows.push(['V' + id, '<span class="' + styles[kind] + '">' + short[kind] + '</span>',
          ...f.map(digits), digits(Math.hypot(...f))]);
        return {kind, f};
      }));
    }
    const label = modes.includes('sum') ? variant + ' · ' + terms.length + ' / 12 terms' : names[mode];
    $('field-name').textContent = label;
    $('field-description').textContent = ({
      both: 'In the model, green shows the direct W response (Target 1). Select a row to change the single-bond responses in the purple sum. The W weights stay fixed. Both sets of arrows show projected changes in force.',
      target: 'Green shows the projected response to changing all six W–O bonds together. This is Target 1 in the chart. Rows and orbital filters leave this response unchanged.',
      sum: 'Purple shows the projected sum of the selected single-bond responses using W hopping weights. The chart gives its component along the direct W response.'
    })[mode] ?? 'Arrows show the total forces before relaxation in the ' + mode +
      '-doped cell. These stay fixed as you change the chart.';
    $('vector-caption').textContent = modes.map(kind => names[kind]).join(' and ') +
      (modes.includes('sum') ? ' · ' + label : '') + ' · ' + ids.length + ' V sites · eV/Å' +
      (modes.includes('sum') && terms.length ? ' · ' + terms.join(', ') : '');
    $('vector-table').innerHTML = table(rows, 'Forces in eV per angstrom');
    inspect(chosen());
  }
  function update(sites, xyz, rowIndex, name, active) {
    if (ids !== sites) {
      ids = sites;
      const previous = chosen();
      probe.replaceChildren(...ids.map(id => new Option('V' + id, id)));
      probe.value = ids.includes(previous) ? previous : ids[0];
    }
    // Each row was normalised by the entire projected W target.
    const norm = Math.hypot(...sets[ids.length]);
    fields = xyz.map(row => row.map(x => x * norm));
    selected = rowIndex;
    variant = name;
    terms = [...active].sort((a,b) => a-b).map(i => 'O' + records.oxygen[i % 6] + '_' + (i < 6 ? '2p' : '2s'));
    refresh();
  }
  function downloadVectors() {
    const data = [['field', 'V_count', 'response_row', 'included_terms', 'site',
      'Fx_eV_A', 'Fy_eV_A', 'Fz_eV_A', 'norm_eV_A']];
    for (const [id, vectors] of forces) {
      for (const {kind,f} of vectors) {
        const settings = kind === 'sum' ? [variant, terms.join(' ')] : ['', ''];
        data.push([names[kind], ids.length, ...settings, 'V' + id, ...f, Math.hypot(...f)]);
      }
    }
    saveRows(data, 'V' + ids.length + '-' + field.value + '-vectors.csv');
  }
  field.onchange = refresh;
  probe.onchange = () => inspect(chosen());
  $('save-vectors').onclick = downloadVectors;
  field.parentElement.hidden = false;

  // Orthographic arrows have the same 3D length factor at every V. Bound
  // each tip by a sphere so the scale does not change while rotating.
  function layout(atoms, view, radius, scale) {
    if (!forces.size) return [];
    const total = ['Mo','W'].includes(field.value);
    let unit = total ? 2 : .05;
    let factor = radius * .33 / unit;
    for (const [i, id] of ids.entries()) {
      const p = atoms.get(id).xyz.map(x => x * scale);
      const gap = radius**2 - p.reduce((s,x) => s + x*x, 0);
      // Keep the same ruler across rows and across the two total-force views.
      const candidates = total ? [source.sites[id].W, source.sites[id].Mo] :
        [sets[ids.length].slice(3*i,3*i+3), ...fields.map(row => row.subarray(3*i,3*i+3))];
      for (const f of candidates) {
        const ff = f.reduce((s,x) => s + x*x, 0);
        if (ff === 0) continue;
        const pf = f.reduce((s,x,j) => s + x*p[j], 0);
        factor = Math.min(factor, (Math.sqrt(pf*pf + gap*ff) - pf) / ff);
      }
    }
    if (unit * factor < 27) unit *= 2;
    $('scale-bar').style.width = unit * factor + 'px';
    $('scale-label').textContent = unit + ' eV/Å';
    const arrows = [];
    for (const [id,vectors] of forces) {
      const a = atoms.get(id);
      const pair = vectors.map(({kind,f}) => {
        const [dx,dy,dz] = view(f).map(x => x * factor);
        const endOn = Math.hypot(dx,dy) < 2.5 && Math.abs(dz) > 2.5;
        return {id, kind, paired:vectors.length === 2, x:a.x, y:a.y, dx, dy:-dy, dz, r:a.r, marked:id === chosen(), endOn};
      });
      if (pair.length === 2 && pair.every(a => a.endOn)) {
        pair[0].glyphOffset = -4;
        pair[1].glyphOffset = 4;
      }
      arrows.push(...pair);
    }
    return arrows.sort((a,b) => Number(a.marked) - Number(b.marked));
  }
  return {
    inspect, layout, update,
    positions: source.sites,
    reset() { field.value = 'both'; probe.value = 2; }
  };
}

function drawVector(ctx, arrow) {
  const {x,y,dx,dy,dz,marked,r} = arrow;
  const length = Math.hypot(dx, dy);
  const direct = arrow.kind === 'target';
  const colour = direct ? '#007359' : arrow.kind === 'sum' ? '#5632b8' : marked ? '#87145d' : '#4930a6';
  const overlay = arrow.paired && !direct;
  ctx.save();
  ctx.translate(x,y);
  if (marked && !overlay) {
    ctx.beginPath();
    ctx.arc(0,0, r + 4.5, 0, 2*Math.PI);
    ctx.strokeStyle = '#87145d';
    ctx.lineWidth = 2;
    ctx.stroke();
  }
  if (arrow.endOn) {
    ctx.beginPath();
    ctx.translate(arrow.glyphOffset || 0,0);
    ctx.arc(0,0,arrow.glyphOffset ? 3.6 : 4.8,0,2*Math.PI);
    ctx.fillStyle = 'white';
    ctx.fill();
    ctx.strokeStyle = colour;
    ctx.lineWidth = 1.5;
    ctx.stroke();
    ctx.beginPath();
    if (dz > 0) {
      ctx.arc(0,0,1.8,0,2*Math.PI);
      ctx.fillStyle = colour;
      ctx.fill();
    } else {
      ctx.moveTo(-2,-2); ctx.lineTo(2,2);
      ctx.moveTo(2,-2); ctx.lineTo(-2,2);
      ctx.stroke();
    }
  } else if (length > 0) {
    ctx.rotate(Math.atan2(dy,dx));
    if (direct) {
      // An open head remains visible around the filled tip at equal lengths.
      const h = Math.min(marked ? 9 : 7, length * .54);
      ctx.beginPath();
      ctx.moveTo(0,0); ctx.lineTo(length,0);
      ctx.moveTo(length-h, -h*.78); ctx.lineTo(length,0); ctx.lineTo(length-h,h*.78);
      ctx.lineJoin = 'round';
      ctx.lineWidth = Math.min(marked ? 5.4 : 4.6, length*.52);
      ctx.strokeStyle = '#ffffffeb';
      ctx.stroke();
      ctx.lineWidth *= .72;
      ctx.strokeStyle = colour;
      ctx.stroke();
      ctx.restore();
      return;
    }
    const head = Math.min(marked ? 10 : 8, length * .53) * (overlay ? .78 : 1);
    const half = Math.min(marked ? 1.9 : 1.4, head * .29) * (overlay ? .64 : 1);
    ctx.beginPath();
    ctx.moveTo(0, -half);
    ctx.lineTo(length-head, -half);
    ctx.lineTo(length-head, -head*.54);
    ctx.lineTo(length, 0);
    ctx.lineTo(length-head, head*.54);
    ctx.lineTo(length-head, half);
    ctx.lineTo(0, half);
    ctx.closePath();
    ctx.strokeStyle = '#ffffffeb';
    ctx.lineWidth = Math.min(overlay ? 1.1 : 2.5, length*.22);
    ctx.lineJoin = 'round';
    ctx.stroke();
    ctx.fillStyle = colour;
    ctx.fill();
  }
  ctx.restore();
}
