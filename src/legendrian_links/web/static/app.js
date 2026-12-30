// Scripts for every page of the web app: the search menus, marking disks and chords in the drawing, and the copy
// buttons. The pages work without them; they only make them quicker to use.
'use strict';

// --- Search menus: <span class="search" data-search="link|compare"><input></span> ---

function setUpSearch(box) {
  const input = box.querySelector('input');
  const mode = box.dataset.search;
  // The menu below replaces the browser's own list of names
  input.removeAttribute('list');
  const menu = document.createElement('ul');
  menu.className = 'search-menu';
  menu.id = `search-menu-${input.name}`;
  menu.setAttribute('role', 'listbox');
  menu.setAttribute('aria-label', 'Matching links');
  box.appendChild(menu);
  input.setAttribute('role', 'combobox');
  input.setAttribute('aria-autocomplete', 'list');
  input.setAttribute('aria-controls', menu.id);
  open(false);
  let items = [];
  let active = -1;
  let timer = null;
  let asked = 0;

  function open(show) {
    menu.hidden = !show;
    input.setAttribute('aria-expanded', show);
    if (!show) input.removeAttribute('aria-activedescendant');
  }

  function choose(item) {
    open(false);
    if (item.url && mode === 'link') {
      // In the browser version (browser/) the page around this one opens links
      if (window.openInApp) window.openInApp(item.url);
      else window.location.href = item.url;
      return;
    }
    input.value = item.value;
    input.dispatchEvent(new Event('change', {bubbles: true}));
  }

  function show(data) {
    menu.textContent = '';
    items = [];
    active = -1;
    input.removeAttribute('aria-activedescendant');
    const addHeading = (text) => {
      const li = document.createElement('li');
      li.className = 'heading';
      li.setAttribute('role', 'presentation');
      li.textContent = text;
      menu.appendChild(li);
    };
    const add = (heading, entries, build) => {
      if (!entries.length) return;
      addHeading(heading);
      for (const entry of entries) {
        const item = build(entry);
        const row = document.createElement('li');
        row.id = `${menu.id}-${items.length}`;
        row.setAttribute('role', 'option');
        row.setAttribute('aria-selected', 'false');
        row.innerHTML = item.html;
        row.addEventListener('mousedown', (event) => { event.preventDefault(); choose(item); });
        item.row = row;
        items.push(item);
        menu.appendChild(row);
      }
    };
    const escape = (text) => String(text).replace(/[&<>"]/g, (c) => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;'}[c]));
    // First, since a long list scrolls
    if (data.about) addHeading(data.about);
    add('Computed before', data.saved, (s) => ({
      url: s.url, value: s.query,
      html: `<span class="ready" title="Ready">●</span>${escape(s.label)} <span class="detail">${s.note ? `${escape(s.note)}, ` : ''}${escape(s.created)}, ${escape(s.seconds)} s</span>`,
    }));
    add('Links', data.links, (l) => ({
      value: l.name,
      html: `${escape(l.name)}${l.note ? ` <span class="detail">${escape(l.note.slice(0, 80))}</span>` : ''}`,
    }));
    if (!items.length && input.value.trim()) {
      addHeading('Nothing here matches.' + (mode === 'link' ? ' You can give the link as a plat or a grid diagram instead.' : ''));
    }
    open(menu.hasChildNodes());
  }

  function search() {
    const ask = ++asked;
    fetch('/api/search?q=' + encodeURIComponent(input.value))
      .then((response) => response.json())
      .then((data) => { if (ask === asked && document.activeElement === input) show(data); })
      .catch(() => open(false));
  }

  function highlight(n) {
    if (!items.length) return;
    if (active >= 0) items[active].row.setAttribute('aria-selected', 'false');
    active = (n + items.length) % items.length;
    items[active].row.setAttribute('aria-selected', 'true');
    input.setAttribute('aria-activedescendant', items[active].row.id);
    items[active].row.scrollIntoView({block: 'nearest'});
  }

  input.addEventListener('input', () => { clearTimeout(timer); timer = setTimeout(search, 150); });
  input.addEventListener('focus', search);
  input.addEventListener('blur', () => open(false));
  input.addEventListener('keydown', (event) => {
    if (menu.hidden) return;
    if (event.key === 'ArrowDown') { highlight(active + 1); event.preventDefault(); }
    else if (event.key === 'ArrowUp') { highlight(Math.max(active, 0) - 1); event.preventDefault(); }
    else if (event.key === 'Enter' && active >= 0) { choose(items[active]); event.preventDefault(); }
    else if (event.key === 'Escape') { open(false); event.preventDefault(); }
  });
}

document.querySelectorAll('.search[data-search]').forEach(setUpSearch);

// --- Picking augmentations: their rows and columns in the table of pairs, if the page has one, and their rows in the
// table of augmentations ---

// Marks elements as picked or not. A button tells screen readers too
function setOn(elements, on) {
  for (const element of elements) {
    element.classList.toggle('on', on);
    if (element.matches('button')) element.setAttribute('aria-pressed', on);
  }
}

setOn(document.querySelectorAll('button.disk-term, button.chord, button.aug'), false);

function pickAugmentation(button) {
  // Each DGA's section has its own tables, so a pick stays in its section
  const section = button.closest('section') || document;
  const aug = button.dataset.aug;
  const on = !button.classList.contains('on');
  setOn(section.querySelectorAll(`button.aug[data-aug="${aug}"]`), on);
  const picked = new Set(Array.from(section.querySelectorAll('table.augs button.aug.on, table.pairs button.aug.on'),
                                    (b) => b.dataset.aug));
  section.querySelectorAll('table.pairs td[data-i]').forEach((cell) => {
    const i = picked.has(cell.dataset.i);
    const j = picked.has(cell.dataset.j);
    cell.classList.toggle('picked', i !== j || (i && j && cell.dataset.i === cell.dataset.j));
    cell.classList.toggle('picked-both', i && j && cell.dataset.i !== cell.dataset.j);
  });
  section.querySelectorAll('tr.aug-row').forEach((row) => row.classList.toggle('picked', picked.has(row.dataset.aug)));
}

// --- The links to the sections open a table that is folded away, but not the grid and code above the drawing ---

document.querySelectorAll('.jump a').forEach((link) => link.addEventListener('click', () => {
  const folded = document.querySelector(link.getAttribute('href')).querySelector(
    'details:not([open], .grid-and-code)');
  if (folded) folded.open = true;
}));

// --- Pages that wait for computations: they ask how far each one is, and load again once all are done, unless someone
// is typing or has the form open. After a Stop, here or in another tab, they do not load again, which would start the
// computation once more ---

function pageInUse() {
  return Boolean(document.getElementById('form')?.open) || Array.from(document.querySelectorAll('form.pair input')).some(
    (input) => input === document.activeElement || input.value !== input.defaultValue);
}

// Waits for the computation that status tells about. Returns whether it was stopped
async function waitForComputation(status) {
  const {progress, refresh, label, whenStopped} = status.dataset;
  for (;;) {
    await new Promise((resolve) => { setTimeout(resolve, 1000 * refresh); });
    let answer = {computing: true};
    // A server that does not answer may be back at the next try
    try { answer = await (await fetch(progress)).json(); } catch { /* ask again */ }
    if (answer.computing) {
      if (answer.message) status.querySelector('.message').textContent = answer.message;
      continue;
    }
    status.closest('form')?.querySelector('button')?.remove();
    status.textContent = answer.stopped ? (whenStopped || 'Stopped. Choose another link or fewer invariants.') : `The result for ${label} is ready.`;
    return answer.stopped;
  }
}

async function followComputations(statuses) {
  const stopped = await Promise.all(statuses.map(waitForComputation));
  if (!statuses.length || stopped.includes(true) || document.querySelector('[data-stopped]')) return;
  if (!pageInUse()) {
    window.location.reload();
    return;
  }
  for (const status of statuses) {
    const link = document.createElement('a');
    link.href = window.location.href;
    link.textContent = 'Show it';
    status.append(' ', link);
  }
}

followComputations(Array.from(document.querySelectorAll('[data-progress]')));

// --- Marking disks and chords in the drawing ---

let backButton = null;

function showDrawing(from, marks) {
  // Bring the mark into view (the first copy that shows, when the drawing is wrapped into rows), with a button back
  // to where the tap was
  const shown = Array.from(marks).find((m) => m.closest('svg').getBoundingClientRect().width > 0);
  if (!shown) return;
  const mark = shown.getBoundingClientRect();
  const scroller = shown.closest('.drawing-box');
  if (scroller) {
    // A drawing at full size can be wider than its box
    const view = scroller.getBoundingClientRect();
    if (mark.left < view.left || mark.right > view.right) {
      scroller.scrollBy({left: (mark.left + mark.right - view.left - view.right) / 2, behavior: 'smooth'});
    }
  }
  if (mark.bottom > 0 && mark.top < window.innerHeight) return;
  shown.closest('svg').scrollIntoView({behavior: 'smooth', block: 'center'});
  if (!backButton) {
    backButton = document.createElement('button');
    backButton.type = 'button';
    backButton.id = 'to-table';
    backButton.textContent = 'Back to the table';
    document.body.appendChild(backButton);
  }
  backButton.hidden = false;
  backButton.onclick = () => { from.scrollIntoView({behavior: 'smooth', block: 'center'}); backButton.hidden = true; };
}

document.addEventListener('click', (event) => {
  const term = event.target.closest('button.disk-term');
  const chord = event.target.closest('button.chord');
  if (term) {
    // A disk has a copy in each row when the drawing is wrapped into rows
    const disks = document.querySelectorAll(`[data-mark="disk-${term.dataset.disk}"]`);
    if (!disks.length) return;
    const on = !term.classList.contains('on');
    setOn(document.querySelectorAll(`button.disk-term[data-disk="${term.dataset.disk}"]`), on);
    setOn(disks, on);
    if (on) showDrawing(term, disks);
  } else if (chord) {
    const marks = document.querySelectorAll(`[data-mark="chord-${chord.dataset.chord}"]`);
    if (!marks.length) return;
    const on = !chord.classList.contains('on');
    setOn([chord], on);
    setOn(marks, on);
    if (on) showDrawing(chord, marks);
  } else if (event.target.closest('button.aug')) {
    pickAugmentation(event.target.closest('button.aug'));
  } else if (event.target.closest('button.clear-marks')) {
    setOn(document.querySelectorAll('svg.plat .on, button.disk-term.on, button.chord.on, button.aug.on'), false);
    document.querySelectorAll('.picked, .picked-both').forEach((e) => e.classList.remove('picked', 'picked-both'));
  } else if (event.target.closest('button.copy')) {
    copy(event.target.closest('button.copy'));
  }
});

// --- Copy buttons: data-copy is the text to copy, data-copy-from the id of the element that holds it, and
// data-copy-address a path of the app to copy as a full address ---

// Tells screen readers what the note on a button says
const copyStatus = document.createElement('p');
copyStatus.className = 'visually-hidden';
copyStatus.setAttribute('role', 'status');
document.body.appendChild(copyStatus);
let noteTimer = null;

function showNote(button, note) {
  document.querySelectorAll('button.copy[data-note]').forEach((other) => { delete other.dataset.note; });
  if (note) button.dataset.note = note;
  copyStatus.textContent = note;
  clearTimeout(noteTimer);
  if (note) noteTimer = setTimeout(showNote, 1500, button, '');
}

function textToCopy({copy: text, copyFrom: id, copyAddress: path}) {
  if (id) return document.getElementById(id).textContent;
  if (!path) return text;
  // In the browser version (browser/) the address is that of the page around this one
  return window.addressInApp ? window.addressInApp(path) : window.location.origin + path;
}

async function copy(button) {
  const text = textToCopy(button.dataset);
  let copied = true;
  try {
    await navigator.clipboard.writeText(text);
  } catch {
    // Browsers have no clipboard on http pages from another computer, but still have this older way
    const area = document.createElement('textarea');
    area.className = 'visually-hidden';
    area.value = text;
    button.after(area);
    area.select();
    copied = document.execCommand('copy');
    area.remove();
    button.focus();
  }
  showNote(button, copied ? 'Copied' : 'Not copied');
}

// --- The size of the drawing, and keeping it in view ---

function getSetting(name) {
  try { return localStorage.getItem(name); } catch { return null; }
}

function saveSetting(name, value) {
  try { localStorage.setItem(name, value); } catch { /* it lasts for this page */ }
}

function savedDrawingSize() {
  // drawing-wrap and drawing-fit are two boxes that the menu replaced
  return getSetting('drawing-size') || (getSetting('drawing-wrap') === '1' && 'rows') ||
    (getSetting('drawing-fit') === '1' && 'fit') || null;
}

function setUpDrawing(drawing) {
  const box = drawing.querySelector('.drawing-box');
  const rows = drawing.querySelector('.drawing-rows');
  const svg = box.querySelector('svg.plat');
  const sizeMenu = document.getElementById('drawing-size');
  const keepBox = document.getElementById('keep-in-view');
  const bar = document.querySelector('.jump');
  const [, viewY, viewWidth, viewHeight] = svg.getAttribute('viewBox').split(/\s+/).map(Number);
  const [left, step, columns, shrink, grow] = ['left', 'increment', 'columns', 'shrink', 'grow']
    .map((name) => Number(svg.dataset[name]));
  const labels = svg.querySelector('g.y-labels');
  let chosen = savedDrawingSize();
  keepBox.checked = getSetting('drawing-keep') !== '0';

  function pinLabels() {
    // Move the strand numbers by as much as the drawing has scrolled, in the drawing's own units
    const width = svg.getBoundingClientRect().width;
    labels.setAttribute('transform', width ? `translate(${box.scrollLeft * viewWidth / width},0)` : '');
  }

  function fillRows(room) {
    // The columns that fit in a row after the strand numbers, in smaller print on a phone. The rows share the columns
    // evenly, so the last row is never a short stub
    const scale = room < 600 ? shrink : 1;
    const fits = Math.max(4, Math.floor((room / scale - left) / step));
    const perRow = Math.ceil(columns / Math.ceil(columns / fits));
    const parts = [];
    for (let start = 0; start < columns; start += perRow) {
      const end = Math.min(columns, start + perRow);
      // Each row starts one column-width before its first column, where its strand numbers go
      parts.push([start, step * start, end === columns ? viewWidth : left + step * end]);
    }
    const widest = Math.max(...parts.map(([, x0, x1]) => x1 - x0));
    rows.replaceChildren(...parts.map(([start, x0, x1]) => {
      const row = svg.cloneNode(true);
      row.querySelectorAll('[id]').forEach((e) => e.removeAttribute('id'));
      row.setAttribute('viewBox', `${x0} ${viewY} ${x1 - x0} ${viewHeight}`);
      row.setAttribute('width', x1 - x0);
      row.setAttribute('style', `width: ${(x1 - x0) * Math.min(1, room / widest)}px; height: auto`);
      const rowLabels = row.querySelector('g.y-labels');
      rowLabels.setAttribute('transform', `translate(${x0},0)`);
      if (start > 0) rowLabels.querySelector('.label-backdrop').setAttribute('width', left);
      return row;
    }));
  }

  function layout() {
    const room = drawing.clientWidth;
    // Without a choice: fit to the page while that stays readable, else rows
    const size = chosen || (room >= shrink * viewWidth ? 'fit' : 'rows');
    sizeMenu.value = size;
    const inRows = size === 'rows' && room < viewWidth;
    box.hidden = inRows;
    rows.hidden = !inRows;
    rows.replaceChildren();
    // The bar of links and the drawing together cover at most half the screen while the page scrolls. clientHeight,
    // unlike innerHeight, stays the same when a phone's browser hides its address bar
    const most = Math.floor(document.documentElement.clientHeight / 2) - bar.offsetHeight;
    if (inRows) {
      fillRows(room);
    } else {
      const fitted = Math.min(room, grow * viewWidth);
      let width = size === 'full' ? Math.max(viewWidth, fitted) : fitted;
      // A fitted drawing shrinks for that, as long as it stays readable
      const frame = Math.ceil(drawing.offsetHeight - svg.getBoundingClientRect().height);
      const lower = (most - frame) * viewWidth / viewHeight;
      if (keepBox.checked && size === 'fit' && lower >= shrink * viewWidth) width = Math.min(width, lower);
      svg.style.width = `${width}px`;
      pinLabels();
    }
    drawing.classList.toggle('kept', keepBox.checked && drawing.offsetHeight <= most);
    const covered = bar.offsetHeight + (drawing.classList.contains('kept') ? drawing.offsetHeight : 0);
    document.documentElement.style.setProperty('--bar', `${bar.offsetHeight}px`);
    document.documentElement.style.setProperty('--covered', `${covered}px`);
  }

  sizeMenu.addEventListener('change', () => {
    chosen = sizeMenu.value;
    saveSetting('drawing-size', chosen);
    layout();
  });
  keepBox.addEventListener('change', () => {
    saveSetting('drawing-keep', keepBox.checked ? '1' : '0');
    layout();
  });
  box.addEventListener('scroll', pinLabels);
  let timer = null;
  window.addEventListener('resize', () => { clearTimeout(timer); timer = setTimeout(layout, 150); });
  layout();
}

document.querySelectorAll('.drawing').forEach(setUpDrawing);
