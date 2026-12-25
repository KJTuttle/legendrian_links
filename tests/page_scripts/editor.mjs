// The plat editor: taps between two strands and on crossings, the address, undo, and what is refused.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {Element, openPage} from './dom.mjs';

const {elements, scripts, plat} = JSON.parse(readFileSync(0, 'utf8'));
const page = openPage(elements, 'http://localhost/editor');
const front = page.document.getElementById('front');
// Points of the page are points of the drawing
front.createSVGPoint = () => ({matrixTransform() { return this; }});
front.getScreenCTM = () => ({inverse() {}});
page.run(scripts.at(-1));

const PIXELS = 36;  // between strands and between crossings, after a margin of 18
const address = () => Object.fromEntries(new URL(page.location.href).searchParams);
const crossings = () => address().crossings;
const error = page.document.getElementById('editor-error');
const tapBetween = (strand, place) => front.fire('click', {
  target: front, clientX: 18 + PIXELS * (place + 1), clientY: 18 + PIXELS * (strand + 0.5),
});
const tapCrossing = (k) => front.fire('click', {target: new Element('rect', {class: 'crossing-hit', 'data-k': String(k)})});
const press = (id) => page.document.getElementById(id).fire('click');
const write = (id, text) => { const box = page.document.getElementById(id); box.value = text; box.fire('change'); };

assert.equal(address().n_strands, String(plat.n_strands));
if (plat.n_strands === 1) {
  // No two strands to cross
  tapBetween(0, 0);
  assert.equal(crossings(), undefined);
  assert.equal(error.hidden, false);
} else {
  assert.equal(crossings(), '1,0,2');  // from left to right
  // The crossings are drawn in that order, each between its two strands
  const drawn = [...front.innerHTML.matchAll(/class="crossing-hit" data-k="(\d)" x="([\d.]+)" y="([\d.]+)"/g)];
  assert.deepEqual(drawn.map(([, k, x, y]) => [k, Math.floor((x - 18) / PIXELS) - 1, Math.round((y - 14) / PIXELS)].join()),
                   ['0,0,1', '1,1,0', '2,2,2']);
  tapBetween(0, 0);
  assert.equal(crossings(), '0,1,0,2');
  tapBetween(2, 4);
  assert.equal(crossings(), '0,1,0,2,2');
  tapBetween(1, 2);
  assert.equal(crossings(), '0,1,1,0,2,2');
  tapCrossing(3);
  assert.equal(crossings(), '0,1,1,2,2');
  press('undo');
  press('undo');
  assert.equal(crossings(), '0,1,0,2,2');
  press('redo');
  assert.equal(crossings(), '0,1,1,0,2,2');
  assert.equal(new URL(page.document.getElementById('open-form').href, 'http://localhost').searchParams.get('crossings'),
               '0,1,1,0,2,2');
  assert.equal(page.document.getElementById('crossings').value, '0,1,1,0,2,2');

  write('crossings', '1 0 2');
  assert.equal(crossings(), '1,0,2');
  // A new 1-handle goes above the plat, so its crossings move down
  write('handles', '2');
  assert.deepEqual(address(), {...address(), n_strands: '6', crossings: '3,2,4', num_strands_per_handle: '2'});
  assert.equal(error.hidden, true);
  write('crossings', '5');  // 6 strands have the crossings 0 to 4
  assert.equal(crossings(), '3,2,4');
  assert.equal(error.hidden, false);
}
