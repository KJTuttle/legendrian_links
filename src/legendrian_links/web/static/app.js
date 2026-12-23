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
    if (mode === 'link') {
      // A link by name replaces any plat or grid typed in the form
      for (const name of ['n_strands', 'crossings', 'num_strands_per_handle', 'grid', 'grid_x', 'grid_o']) {
        const field = input.form && input.form.elements[name];
        if (field) field.value = '';
      }
    }
    input.dispatchEvent(new Event('change', {bubbles: true}));
  }

  function show(data) {
    menu.textContent = '';
    items = [];
    active = -1;
    input.removeAttribute('aria-activedescendant');
    const add = (heading, entries, build) => {
      if (!entries.length) return;
      const li = document.createElement('li');
      li.className = 'heading';
      li.setAttribute('role', 'presentation');
      li.textContent = heading;
      menu.appendChild(li);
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
    add('Computed before', data.saved, (s) => ({
      url: s.url, value: s.query,
      html: `<span class="ready" title="Ready">●</span>${escape(s.label)} <span class="detail">${escape(s.created)}, ${escape(s.seconds)} s</span>`,
    }));
    add('Links', data.links, (l) => ({
      value: l.name,
      html: `${escape(l.name)}${l.note ? ` <span class="detail">${escape(l.note.slice(0, 80))}</span>` : ''}`,
    }));
    open(items.length > 0);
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

// --- Picking augmentations: their rows and columns in the table of pairs, and their rows in the table of augmentations ---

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

// --- Marking disks and chords in the drawing ---

let backButton = null;

function showDrawing(from, marks) {
  // Bring the mark into view (the first copy that shows, when the drawing is wrapped into rows), with a button back
  // to where the tap was
  const shown = Array.from(marks).find((m) => m.closest('svg').getBoundingClientRect().width > 0);
  if (!shown) return;
  const box = shown.getBoundingClientRect();
  if (box.bottom > 0 && box.top < window.innerHeight) return;
  shown.closest('svg').scrollIntoView({behavior: 'smooth', block: 'center'});
  if (!backButton) {
    backButton = document.createElement('button');
    backButton.type = 'button';
    backButton.textContent = 'Back to the table';
    backButton.style.cssText = 'position:fixed;right:1rem;bottom:1rem;z-index:10';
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
    const button = event.target.closest('button.copy');
    const source = document.getElementById(button.dataset.copy);
    if (source && navigator.clipboard) {
      navigator.clipboard.writeText(source.textContent).then(() => {
        button.textContent = 'Copied';
        setTimeout(() => { button.textContent = 'Copy'; }, 1500);
      });
    }
  }
});

// --- Wide drawings: wrapped into rows or fit to the page width, as the two boxes above the drawing say, with the
// strand numbers kept in view while the drawing scrolls ---

function setUpDrawing(box) {
  const svg = box.querySelector('svg.plat');
  const rows = box.parentElement.querySelector('.drawing-rows');
  const wrapBox = document.getElementById('wrap-rows');
  const fitBox = document.getElementById('fit-width');
  if (!svg || !rows || !wrapBox || !fitBox) return;
  const pageStyle = svg.getAttribute('style') || '';
  const [, viewY, viewWidth, viewHeight] = svg.getAttribute('viewBox').split(/\s+/).map(Number);
  const left = Number(svg.dataset.left);
  const step = Number(svg.dataset.increment);
  const columns = Number(svg.dataset.columns);
  const labels = svg.querySelector('g.y-labels');
  // The choices stay for the next page
  wrapBox.checked = localStorage.getItem('drawing-wrap') === '1';
  fitBox.checked = localStorage.getItem('drawing-fit') === '1';

  function pinLabels() {
    // Move the strand numbers by as much as the drawing has scrolled, in the drawing's own units
    if (!labels) return;
    const width = svg.getBoundingClientRect().width;
    labels.setAttribute('transform', width ? `translate(${box.scrollLeft * viewWidth / width},0)` : '');
  }

  function layout() {
    const room = box.parentElement.clientWidth;
    rows.textContent = '';
    // Columns that fit in a row at the drawing's own size, after the strand numbers and the 1-handle boxes. The rows
    // share the columns evenly, so the last row is never a short stub
    const fits = Math.max(4, Math.floor((room - left - 30) / step));
    const perRow = Math.ceil(columns / Math.ceil(columns / fits));
    if (wrapBox.checked && fits < columns) {
      for (let start = 0; start < columns; start += perRow) {
        const end = Math.min(columns, start + perRow);
        // Each row starts one column-width before its first column, where its strand numbers go
        const x0 = step * start;
        const x1 = end === columns ? viewWidth : left + step * end;
        const row = svg.cloneNode(true);
        row.removeAttribute('style');
        row.querySelectorAll('[id]').forEach((e) => e.removeAttribute('id'));
        row.setAttribute('viewBox', `${x0} ${viewY} ${x1 - x0} ${viewHeight}`);
        row.setAttribute('width', x1 - x0);
        row.setAttribute('height', viewHeight);
        const rowLabels = row.querySelector('g.y-labels');
        if (rowLabels) {
          rowLabels.setAttribute('transform', `translate(${x0},0)`);
          const backdrop = rowLabels.querySelector('.label-backdrop');
          if (backdrop && start > 0) { backdrop.setAttribute('width', left); }
        }
        rows.appendChild(row);
      }
      box.hidden = true;
      rows.hidden = false;
    } else {
      box.hidden = false;
      rows.hidden = true;
      const tooWide = Number(svg.getAttribute('width')) > room;
      svg.setAttribute('style', fitBox.checked && tooWide ? 'width: 100%; height: auto' : pageStyle);
    }
    pinLabels();
  }

  wrapBox.addEventListener('change', () => { localStorage.setItem('drawing-wrap', wrapBox.checked ? '1' : '0'); layout(); });
  fitBox.addEventListener('change', () => { localStorage.setItem('drawing-fit', fitBox.checked ? '1' : '0'); layout(); });
  box.addEventListener('scroll', pinLabels);
  let timer = null;
  window.addEventListener('resize', () => { clearTimeout(timer); timer = setTimeout(layout, 150); });
  layout();
}

document.querySelectorAll('.drawing-box').forEach(setUpDrawing);
