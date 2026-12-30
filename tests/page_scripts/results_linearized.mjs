// The page of a result without the table of pairs: tapping the number of an augmentation marks its row.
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

const rows = page.document.querySelectorAll('tr.aug-row');
const buttons = page.document.querySelectorAll('button.aug');
assert.equal(page.document.querySelectorAll('table.pairs').length, 0);
assert.ok(rows.length >= 3);
assert.equal(buttons.length, rows.length);

const tap = (selector) => page.document.fire('click', {target: page.document.querySelector(selector)});
const tapNumber = (aug) => tap(`button.aug[data-aug="${aug}"]`);
function assertMarked(...augs) {
  const marked = (elements, name) => elements.filter((element) => element.classes.has(name)).map((e) => e.dataset.aug);
  assert.deepEqual(marked(rows, 'picked'), augs);
  assert.deepEqual(marked(buttons, 'on'), augs);
  assert.deepEqual(buttons.filter((b) => b.getAttribute('aria-pressed') === 'true').map((b) => b.dataset.aug), augs);
}

assertMarked();
tapNumber('1');
assertMarked('1');
tapNumber('2');
assertMarked('1', '2');
tapNumber('1');
assertMarked('2');
tapNumber('2');
assertMarked();
tapNumber('0');
tapNumber('2');
assertMarked('0', '2');
tap('button.clear-marks');
assertMarked();
