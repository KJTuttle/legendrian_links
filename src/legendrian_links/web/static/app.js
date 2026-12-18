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
  menu.setAttribute('role', 'listbox');
  menu.hidden = true;
  box.appendChild(menu);
  let items = [];
  let active = -1;
  let timer = null;
  let asked = 0;

  function choose(item) {
    menu.hidden = true;
    if (item.url && mode === 'link') {
      window.location.href = item.url;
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
    const add = (heading, entries, build) => {
      if (!entries.length) return;
      const li = document.createElement('li');
      li.className = 'heading';
      li.textContent = heading;
      menu.appendChild(li);
      for (const entry of entries) {
        const item = build(entry);
        const row = document.createElement('li');
        row.setAttribute('role', 'option');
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
    menu.hidden = items.length === 0;
  }

  function search() {
    const ask = ++asked;
    fetch('/api/search?q=' + encodeURIComponent(input.value))
      .then((response) => response.json())
      .then((data) => { if (ask === asked && document.activeElement === input) show(data); })
      .catch(() => { menu.hidden = true; });
  }

  function highlight(n) {
    if (!items.length) return;
    if (active >= 0) items[active].row.classList.remove('active');
    active = (n + items.length) % items.length;
    items[active].row.classList.add('active');
    items[active].row.scrollIntoView({block: 'nearest'});
  }

  input.addEventListener('input', () => { clearTimeout(timer); timer = setTimeout(search, 150); });
  input.addEventListener('focus', search);
  input.addEventListener('blur', () => { menu.hidden = true; });
  input.addEventListener('keydown', (event) => {
    if (menu.hidden) return;
    if (event.key === 'ArrowDown') { highlight(active + 1); event.preventDefault(); }
    else if (event.key === 'ArrowUp') { highlight(active - 1); event.preventDefault(); }
    else if (event.key === 'Enter' && active >= 0) { choose(items[active]); event.preventDefault(); }
    else if (event.key === 'Escape') { menu.hidden = true; }
  });
}

document.querySelectorAll('.search[data-search]').forEach(setUpSearch);

// --- Picking augmentations: their rows and columns in the table of pairs, and their rows in the table of augmentations ---

function pickAugmentation(button) {
  // Each DGA's section has its own tables, so a pick stays in its section
  const section = button.closest('section') || document;
  const aug = button.dataset.aug;
  const on = !button.classList.contains('on');
  section.querySelectorAll(`button.aug[data-aug="${aug}"]`).forEach((b) => b.classList.toggle('on', on));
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

function showDrawing(from) {
  // Bring the drawing into view, with a button back to where the tap was
  const drawing = document.querySelector('svg.plat');
  if (!drawing) return;
  const box = drawing.getBoundingClientRect();
  if (box.bottom > 0 && box.top < window.innerHeight) return;
  drawing.scrollIntoView({behavior: 'smooth', block: 'center'});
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
    const disk = document.getElementById('disk-' + term.dataset.disk);
    if (!disk) return;
    const on = !term.classList.contains('on');
    document.querySelectorAll(`button.disk-term[data-disk="${term.dataset.disk}"]`).forEach((b) => b.classList.toggle('on', on));
    disk.classList.toggle('on', on);
    if (on) showDrawing(term);
  } else if (chord) {
    const mark = document.getElementById('chord-' + chord.dataset.chord);
    if (!mark) return;
    const on = !chord.classList.contains('on');
    chord.classList.toggle('on', on);
    mark.classList.toggle('on', on);
    if (on) showDrawing(chord);
  } else if (event.target.closest('button.aug')) {
    pickAugmentation(event.target.closest('button.aug'));
  } else if (event.target.closest('button.clear-marks')) {
    document.querySelectorAll('svg.plat .on, button.disk-term.on, button.chord.on, button.aug.on')
      .forEach((e) => e.classList.remove('on'));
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
