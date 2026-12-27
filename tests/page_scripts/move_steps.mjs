// The page that save_steps in move_steps.py writes: its buttons, its settings, and the gaps at the crossings, which are
// read from the drawn paths and compared with the words and the grids.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {Element, openPage} from './dom.mjs';

// What this page needs beyond the stand-in for the web app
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
});

const {elements, scripts} = JSON.parse(readFileSync(0, 'utf8'));
let tick = null;    // what Play repeats
const page = openPage(elements, 'http://localhost/', {setInterval: (work) => { tick = work; return 1; }, clearInterval() { tick = null; }});
const {document} = page;
// No element with an id is ever replaced, and the search of the stand-in goes through the whole page
const known = new Map();
const search = document.getElementById;
document.getElementById = (id) => known.get(id) ?? known.set(id, search(id)).get(id);
const byId = document.getElementById;
document.createElementNS = (_, tag) => new Element(tag);
byId('data').textContent = scripts[0];
for (const input of document.querySelectorAll('input')) input.checked = 'checked' in input.attributes;
for (const select of document.querySelectorAll('select')) select.value = select.querySelector('option').attributes.value;
page.run(scripts[1]);

const data = JSON.parse(scripts[0]);
const isGrid = data.sections[0].pictures[0].picture.kind === 'grid';

function set(id, value) {
  byId(id)[typeof value === 'boolean' ? 'checked' : 'value'] = value;
  byId('settings').fire('input', {target: byId(id)});
}

// The pieces of a drawn path, as short straight lines [from, to]. M starts a new piece
function piecesOf(path) {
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

const near = (pieces, point, limit) => pieces.some((piece) => distance(piece, point) < limit);

// At a crossing, the strand that passes over is drawn and the other one has a gap
function checkCrossing(strands, over, under, point) {
  assert(near(strands[over].line, point, 1), `the strand ${over} is not drawn at ${point}`);
  assert(!near(strands[under].line, point, 3), `the strand ${under} has no gap at ${point}`);
  assert(near(strands[under].whole, point, 1), `the strand ${under} does not go through ${point}`);
  assert(near(strands[under].line, point, 14), `the gap of the strand ${under} at ${point} is too wide`);
}

function drawnStrands(svg) {
  const part = (group, name) => piecesOf(group.querySelector(`.${name}`).attributes.d);
  return svg.querySelectorAll('.strand').map((group) => (
    {key: group.dataset.key, group, line: part(group, 'line'), whole: part(group, 'touch')}));
}

// The upper strand of sigma_i goes down in front of the other one
function checkBraid(svg, {strands: n, word}) {
  const strands = drawnStrands(svg);
  assert.equal(strands.length, n);
  const order = strands.map((_, number) => number);
  word.forEach((letter, j) => {
    const i = Math.abs(letter) - 1;
    const [down, up] = [order[i], order[i + 1]];
    const point = [34 + 30 * (j + 0.5), 30 + 26 * (i + 0.5)];
    checkCrossing(strands, ...(letter > 0 ? [down, up] : [up, down]), point);
    [order[i], order[i + 1]] = [up, down];
  });
  // Each strand ends at its place, and its name stands there
  order.forEach((number, place) => {
    const [, end] = strands[number].whole.at(-1);
    assert(Math.hypot(end[0] - (34 + 30 * word.length + 10), end[1] - (30 + 26 * place)) < 0.1);
  });
}

// Vertical edges pass over horizontal ones, in the grid and in the front
function checkGrid(svg, {X, O, columns, rows}, place, front) {
  const strands = Object.fromEntries(drawnStrands(svg).map((strand) => [strand.key, strand]));
  const n = X.length;
  assert.equal(Object.keys(strands).length, 2 * n);
  for (let c = 1; c <= n; c++) {
    for (let r = 1; r <= n; r++) {
      const inside = (value, a, b) => Math.min(a, b) < value && value < Math.max(a, b);
      if (!inside(r, X[c - 1], O[c - 1]) || !inside(c, X.indexOf(r) + 1, O.indexOf(r) + 1)) continue;
      checkCrossing(strands, `column ${columns[c - 1]}`, `row ${rows[r - 1]}`, place(c, r));
    }
    checkCorners(strands, {X, O, columns, rows}, c, place, front);
  }
}

// The two corners in a column. In the grid the edges meet there. In the front only NW and SE corners are sharp, which are
// the cusps, and the others are bent
function checkCorners(strands, {X, O, columns, rows}, c, place, front) {
  const vertical = strands[`column ${columns[c - 1]}`].whole;
  for (const [here, other, point] of [[X, O, vertical[0][0]], [O, X, vertical.at(-1)[1]]]) {
    const row = here[c - 1];
    const goesEast = other.indexOf(row) + 1 > c;
    const goesSouth = other[c - 1] < row;
    const corner = place(c, row);
    const away = Math.hypot(point[0] - corner[0], point[1] - corner[1]);
    if (!front || goesEast === goesSouth) assert(away < 0.1, `the corner in column ${c} and row ${row} is not sharp`);
    else assert(away > 2 && away < 12, `the corner in column ${c} and row ${row} is not bent`);
    const horizontal = strands[`row ${rows[row - 1]}`].whole;
    const end = here === X ? horizontal.at(-1)[1] : horizontal[0][0];
    assert(Math.hypot(end[0] - point[0], end[1] - point[1]) < 0.1, `the edges in column ${c} and row ${row} do not meet`);
  }
}

// Pictures are drawn at full size, but smaller in the plan and for the goal beside the text
const SMALL = {goal: 0.5, plan: 0.62};

const gridPlace = (n, part = 1) => (c, r) => [24 + 26 * part * (c - 0.5), 4 + 26 * part * (n - r + 0.5)];

// x = column + row and z = column - row, with rows from the top. On the page z goes up, from the top of the picture
function frontPlace({X, O}) {
  const height = (c, r) => (X.length - r) - (c - 1);
  const top = Math.min(...X.flatMap((_, i) => [height(i + 1, X[i]), height(i + 1, O[i])]));
  return (c, r) => [19 * (c + X.length - r), 11 * (height(c, r) - top + 1)];
}

// The pictures in the figures of one class, or in the plan
function drawingsIn(selector) {
  return byId('stage').querySelectorAll(selector).flatMap((part) => part.querySelectorAll('svg'));
}

// The plan has the four grids, with an arrow for each section between them. In small grids only the ends are compared
function checkPlan({index, pictures}) {
  const {routes} = data.sections[index];
  const drawn = drawingsIn('.plan');
  assert.equal(drawn.length, 4);
  pictures.forEach((picture, i) => checkSmallGrid(drawn[i], picture, SMALL.plan));
  const words = byId('stage').querySelectorAll('.route').map((route) => route.querySelectorAll('span').map((span) => span.textContent));
  const wantedWords = routes.map(([name, keeps]) => {
    const {steps} = data.sections.find((section) => section.name === name);
    return steps.length ? [name, `${steps.length} step${steps.length === 1 ? '' : 's'}`, keeps] : [name, 'no step, the same grid'];
  });
  assert.deepEqual(words.map(([name, , ...rest]) => [name, ...rest]), [wantedWords[0], wantedWords[2], wantedWords[1]]);
}

function checkSmallGrid(svg, {X, O, columns}, part) {
  const strands = Object.fromEntries(drawnStrands(svg).map((strand) => [strand.key, strand]));
  assert.equal(Object.keys(strands).length, 2 * X.length);
  const place = gridPlace(X.length, part);
  X.forEach((x, c) => {
    const {whole} = strands[`column ${columns[c]}`];
    for (const [end, row] of [[whole[0][0], x], [whole.at(-1)[1], O[c]]]) {
      const [left, top] = place(c + 1, row);
      assert(Math.hypot(end[0] - left, end[1] - top) < 0.1, `column ${c + 1} does not end in row ${row}`);
    }
  });
}

// The grid that the steps of a section lead to is beside the text of each one
function checkGoal({index, step}) {
  const {goal} = data.sections[index];
  const drawn = drawingsIn('.goal');
  assert.equal(drawn.length, step && goal ? 1 : 0);
  if (drawn.length) checkSmallGrid(drawn[0], goal.picture, SMALL.goal);
}

function checkPictures(pictures, front) {
  const drawn = drawingsIn('.pictures');
  assert.equal(drawn.length, pictures.length);
  pictures.forEach((picture, i) => {
    if (!isGrid) checkBraid(drawn[i], picture);
    else checkGrid(drawn[i], picture, front ? frontPlace(picture) : gridPlace(picture.X.length), front);
  });
}

function wanted(main) {
  return data.sections.flatMap((section, index) => {
    const steps = main && section.main.length ? section.main : section.steps;
    if (!steps.length) return [{index, pictures: section.pictures.map(({picture}) => picture)}];
    return steps.map((step) => ({index, step, pictures: [step.before, step.after]}));
  });
}

function checkItem(item, number, total) {
  assert.equal(byId('count').textContent, item.step ? `Step ${number} of ${total}` : `${total} step${total === 1 ? '' : 's'}`);
  const paragraphs = byId('stage').querySelectorAll('p').map((p) => p.textContent);
  if (item.step) {
    assert.equal(byId('stage').querySelector('h3').textContent, `${number}. ${item.step.title}`);
    for (const line of item.step.text) assert(paragraphs.includes(line));
    assert.equal(byId('stage').querySelectorAll('.warning').length, item.step.warning ? 1 : 0);
  } else {
    for (const line of data.sections[item.index].text) assert(paragraphs.includes(line));
  }
}

// Goes through all steps with the button
function checkSteps(main) {
  const items = wanted(main);
  const total = items.filter((item) => item.step).length;
  let number = 0;
  byId('list').fire('click', {target: byId('list').querySelector('button')});
  items.forEach((item, i) => {
    number += item.step ? 1 : 0;
    checkItem(item, number, total);
    checkGoal(item);
    if (data.sections[item.index].routes.length) checkPlan(item);
    else checkPictures(item.pictures, false);
    if (i === items.length - 1) assert.equal(byId('next').attributes['aria-disabled'], 'true');
    byId('next').fire('click');
  });
}

function checkPlay() {
  byId('list').fire('click', {target: byId('list').querySelector('button')});
  byId('play').fire('click');
  assert.equal(byId('play').textContent, 'Pause');
  let ticks = 0;
  for (; tick && ticks < 1000; ticks += 1) tick();
  assert.equal(ticks, wanted(false).length - 1);
  assert.equal(byId('play').textContent, 'Play');
}

function checkFollowing() {
  const strands = byId('stage').querySelectorAll('.strand');
  const followed = () => byId('stage').querySelectorAll('.followed').map((group) => group.dataset.key);
  byId('stage').fire('click', {target: strands[0]});
  const key = strands[0].dataset.key;
  assert.deepEqual(new Set(followed()), new Set([key]));
  byId('back').fire('click');
  byId('next').fire('click');
  assert.deepEqual(new Set(followed()), new Set([key]));
  byId('stage').fire('keydown', {target: byId('stage').querySelectorAll('.followed')[0], key: 'Enter'});
  assert.deepEqual(followed(), []);
}

// The colours of the strands of a knot start again in each picture, and those of components do not
function checkHint() {
  const hint = byId('hint').textContent;
  const isLink = !isGrid && new Set(data.sections[0].pictures[0].picture.components).size > 1;
  assert.equal(hint.includes('so a strand can change its colour after a slide or a turn'), !isGrid && !isLink);
  assert.equal(hint.includes('a component keeps its letter and its colour'), isLink);
}

function checkSettings(hasSteps) {
  const shown = (id) => !byId(id).hidden;
  assert.deepEqual(['view', 'numbers', 'arrows', 'colours'].map((name) => shown(`${name}-setting`)), [isGrid, isGrid, isGrid, !isGrid]);
  assert.equal(shown('goal-setting'), isGrid && hasSteps);
  assert.equal(shown('detail-setting'), data.sections.some((section) => section.main.length > 0));
  assert.equal(shown('layout-setting'), hasSteps);
  assert.equal(shown('controls'), hasSteps);
}

assert.equal(byId('title').textContent, data.title);
assert.equal(byId('answer').textContent, data.answer);
const hasSteps = data.sections.some((section) => section.steps.length);
checkSettings(hasSteps);
checkHint();
checkSteps(false);
checkFollowing();
if (hasSteps) checkPlay();
set('goal', false);
assert.equal(drawingsIn('.goal').length, 0);
set('goal', true);
if (!byId('detail-setting').hidden) {
  set('detail', 'main');
  checkSteps(true);
  set('detail', 'small');
}
set('layout', 'all');
assert.equal(byId('stage').querySelectorAll('article').length, wanted(false).length);
if (isGrid) {
  set('view', 'front');
  assert(byId('numbers-setting').hidden);
  set('arrows', true);
  const items = wanted(false).filter((item) => !data.sections[item.index].routes.length);
  checkPictures(items.flatMap((item) => item.pictures), true);
  // With all steps on the page, the goal comes once in each section
  assert.equal(drawingsIn('.goal').length, data.sections.filter((section) => section.goal).length);
}
