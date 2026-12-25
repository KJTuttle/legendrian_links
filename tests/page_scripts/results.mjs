// The page of a result: tapping a term shades its disk, and tapping a chord or an augmentation marks it.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {openPage} from './dom.mjs';

const {elements, script} = JSON.parse(readFileSync(0, 'utf8'));
// The drawing keeps its size, and nothing is computed: the parts of the script for those have no elements to work on
const still = elements.map((element) => {
  const {class: classes = '', 'data-search': search, 'data-progress': progress, ...rest} = element.attributes;
  return {...element, attributes: {...rest, class: classes.replace(/^drawing$/, '')}};
});
const page = openPage(still, 'http://localhost/', {});
page.run(script);
const on = (selector) => page.document.querySelectorAll(selector).filter((element) => element.classes.has('on'));
const tap = (target) => page.document.fire('click', {target});

const terms = page.document.querySelectorAll('button.disk-term');
assert.ok(terms.length > 3);
for (const term of terms) {
  tap(term);
  assert.deepEqual(on('[data-mark]').map((mark) => mark.dataset.mark), [`disk-${term.dataset.disk}`]);
  assert.ok(term.classes.has('on'));
  assert.equal(term.getAttribute('aria-pressed'), 'true');
  tap(term);
  assert.deepEqual(on('[data-mark], button'), []);
}
const chords = page.document.querySelectorAll('button.chord');
assert.ok(chords.length > 3);
for (const chord of chords) {
  tap(chord);
  assert.deepEqual(on('[data-mark]').map((mark) => mark.dataset.mark), [`chord-${chord.dataset.chord}`]);
  tap(chord);
}
tap(terms[0]);
tap(chords[0]);
tap(page.document.querySelector('button.clear-marks'));
assert.deepEqual(on('[data-mark], button'), []);

// Two augmentations mark their rows and columns in the table of pairs, and more strongly where they meet
const cells = page.document.querySelectorAll('table.pairs td[data-i]');
const button = (aug) => page.document.querySelector(`button.aug[data-aug="${aug}"]`);
assert.ok(cells.length >= 9);
tap(button('0'));
tap(button('2'));
for (const cell of cells) {
  const [i, j] = [cell.dataset.i, cell.dataset.j].map((aug) => aug === '0' || aug === '2');
  const same = cell.dataset.i === cell.dataset.j;
  assert.equal(cell.classes.has('picked-both'), i && j && !same);
  assert.equal(cell.classes.has('picked'), i !== j || (i && same));
}
