// Opens a page that save_steps, save_rulings or save_linearized_homology writes, read from the input as {elements, scripts},
// and runs its script. Has what the checks of these pages need to read the drawn paths.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {Element, openPage} from './dom.mjs';

// What these pages need beyond the stand-in for the web app
const plainSetAttribute = Element.prototype.setAttribute;
Object.assign(Element.prototype, {
  setAttribute(name, value) {
    plainSetAttribute.call(this, name, value);
    if (name === 'class') this.classes = new Set(String(value).split(' '));
    if (name === 'hidden') this.hidden = true;
    if (name.startsWith('data-')) this.dataset[name.slice(5)] = String(value);
  },
  append(...children) {
    for (const child of children) {
      if (child instanceof Element) this.appendChild(child);
      else this.textContent += child;
    }
  },
  replaceChildren(...children) {
    [...this.children].forEach((child) => child.remove());
    this.append(...children);
  },
  scrollIntoView() {},
  focus() {},
  clientWidth: 5000,
});
Object.defineProperty(Element.prototype, 'parentNode', {get() { return this.parent; }});

// stageWidth is the room for the pictures, if it is given, and views what a page of linearized homology has to show
export const {elements, scripts, stageWidth, views} = JSON.parse(readFileSync(0, 'utf8'));
export let tick = null;    // what Play repeats
const page = openPage(elements, 'http://localhost/', {setInterval: (work) => { tick = work; return 1; }, clearInterval() { tick = null; }});
export const {document, window} = page;
// No element with an id is ever replaced, and the search of the stand-in goes through the whole page
const known = new Map();
const search = document.getElementById;
document.getElementById = (id) => known.get(id) ?? known.set(id, search(id)).get(id);
export const byId = document.getElementById;
document.createElementNS = (_, tag) => new Element(tag);
byId('data').textContent = scripts[0];
for (const input of document.querySelectorAll('input')) input.checked = 'checked' in input.attributes;
for (const select of document.querySelectorAll('select')) select.value = select.querySelector('option').attributes.value;
if (stageWidth) byId('stage').clientWidth = stageWidth;
page.run(scripts[1]);
export const data = JSON.parse(scripts[0]);

export function set(id, value) {
  byId(id)[typeof value === 'boolean' ? 'checked' : 'value'] = value;
  byId('settings').fire('input', {target: byId(id)});
}

// The pieces of a drawn path, as short straight lines [from, to]. M starts a new piece
export function piecesOf(path) {
  const pieces = [];
  let here = null;
  for (const [, command, rest] of path.matchAll(/([MLHhQC])([^MLHhQC]*)/g)) {
    const numbers = rest.trim().split(/[\s,]+/).map(Number);
    assert(numbers.every(Number.isFinite), path);
    if (command === 'M') {
      here = numbers;
      continue;
    }
    const pairs = {H: () => [numbers[0], here[1]], h: () => [here[0] + numbers[0], here[1]]}[command]?.() ?? numbers;
    const control = [here];
    for (let i = 0; i < pairs.length; i += 2) control.push(pairs.slice(i, i + 2));
    const steps = control.length === 2 ? 1 : 16;
    for (let i = 1; i <= steps; i++) {
      let row = control;
      while (row.length > 1) row = row.slice(1).map((p, k) => [0, 1].map((j) => row[k][j] + (p[j] - row[k][j]) * i / steps));
      pieces.push([here, row[0]]);
      here = row[0];
    }
  }
  return pieces;
}

function distance([[a, b], [c, d]], [x, y]) {
  const [u, v] = [c - a, d - b];
  const t = Math.max(0, Math.min(1, ((x - a) * u + (y - b) * v) / (u * u + v * v || 1)));
  return Math.hypot(a + t * u - x, b + t * v - y);
}

export const near = (pieces, point, limit) => pieces.some((piece) => distance(piece, point) < limit);

// At a crossing, the strand that passes over is drawn and the other one has a gap
export function checkCrossing(strands, over, under, point) {
  assert(near(strands[over].line, point, 1), `the strand ${over} is not drawn at ${point}`);
  assert(!near(strands[under].line, point, 3), `the strand ${under} has no gap at ${point}`);
  assert(near(strands[under].whole, point, 1), `the strand ${under} does not go through ${point}`);
  assert(near(strands[under].line, point, 14), `the gap of the strand ${under} at ${point} is too wide`);
}
