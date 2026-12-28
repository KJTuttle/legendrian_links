// The page that save_linearized_homology in linearized_pages.py writes. views has the complex of each view of each
// augmentation, as arrows [x, y, coefficient], computed by the test and not by the page. The arrows are read from the
// drawn paths and compared with them.
import assert from 'node:assert/strict';
import {byId, checkCrossing, data, document, near, piecesOf, set, stageWidth, views, window} from './saved_page.mjs';

const {strands: n, places, degrees, groups} = data;
const stage = byId('stage');
const all = (selector) => stage.querySelectorAll(selector);
const augmentations = groups.flatMap((group) => group.augmentations.map((one) => ({...one, group})));
const chords = degrees.map((_, i) => i + 1);
const signed = (number) => String(number).replace('-', '−');
const isClose = (a, b, limit = 0.1) => Math.abs(a - b) < limit;
const key = ([x, y]) => `${x} ${y}`;
const numbersOf = (part, ...names) => names.map((name) => Number(part.attributes[name]));
const endsOf = (part) => [Number(part.dataset.from), Number(part.dataset.to)];


// ---- the front ----

const [WIDTH, STEP, CUSP, LEFT, TOP] = [44, 38, 32, 56, 16];    // at full size
const y = (place) => TOP + STEP * place;
const center = (j) => [LEFT + WIDTH * (j + 0.5), y(places[j] + 0.5)];

// The number of a chord in a picture, which is not the text in the box with its value
const numberIn = (mark) => [...mark.children].find(({tag}) => tag === 'text');

// The numbers of the crossings from the left, and then of the right cusps from the top, beside the drawn strands. The
// values of the augmentation are below their crossings
function checkFront(values) {
  const svg = byId('front').querySelector('svg');
  assert.equal(svg.querySelectorAll('.line').length, n);
  const lines = svg.querySelectorAll('.line').map(({attributes}) => ({line: piecesOf(attributes.d)}));
  const order = lines.map((_, number) => number);
  places.forEach((place, j) => {
    const [down, up] = [order[place], order[place + 1]];
    checkCrossing({down: {...lines[down], whole: lines[down].line}, up: {...lines[up], whole: [[center(j), center(j)]]}},
                  'down', 'up', center(j));
    [order[place], order[place + 1]] = [up, down];
  });
  const marks = svg.querySelectorAll('.chord');
  assert.deepEqual(marks.map((mark) => [Number(mark.dataset.chord), Number(numberIn(mark).textContent)]),
                   chords.map((chord) => [chord, chord]));
  marks.forEach((mark, i) => {
    const [cx, cy] = numbersOf(mark.querySelector('.ring'), 'cx', 'cy');
    assert.deepEqual([cx], numbersOf(numberIn(mark), 'x'));
    const value = mark.querySelector('.value text');
    assert.equal(value?.textContent, values.has(i + 1) ? signed(values.get(i + 1)) : undefined);
    if (i < places.length) {
      assert(isClose(cx, center(i)[0]) && cy < center(i)[1] && cy > center(i)[1] - STEP, `the number of crossing ${i + 1}`);
      if (value) assert(isClose(numbersOf(value, 'x')[0], cx) && numbersOf(value, 'y')[0] > center(i)[1]);
      return;
    }
    // The k-th cusp from the top is where the strands at the places 2k and 2k + 1 end
    const k = i - places.length;
    const tip = [LEFT + WIDTH * places.length + CUSP, y(2 * k + 0.5)];
    for (const number of [order[2 * k], order[2 * k + 1]]) assert(near(lines[number].line, tip, 0.5));
    assert(isClose(cy, tip[1]) && cx > tip[0] && cx < tip[0] + 24, `the number of cusp ${k + 1}`);
  });
}


// ---- the complexes ----

const boxOf = (rect) => {
  const [x, top, width, height] = numbersOf(rect, 'x', 'y', 'width', 'height');
  return {left: x, right: x + width, top, bottom: top + height};
};
const isBeside = (a, b) => a.right <= b.left || b.right <= a.left || a.bottom <= b.top || b.bottom <= a.top;
const isAway = ({left, right, top, bottom}, [x, height, r]) => (
  Math.hypot(Math.max(left - x, 0, x - right), Math.max(top - height, 0, height - bottom)) >= r);

// Where each chord is in a picture: a column for each degree, the highest at the left, in it by numbers
function circles(svg) {
  const places = new Map(svg.querySelectorAll('.chord').map((mark) => {
    assert.equal(Number(numberIn(mark).textContent), Number(mark.dataset.chord));
    return [Number(mark.dataset.chord), numbersOf(mark.querySelector('.ring'), 'cx', 'cy', 'r')];
  }));
  const headings = svg.querySelectorAll('.degree');
  const highest = Math.max(...degrees);
  assert.deepEqual(headings.map((heading) => heading.textContent),
                   Array.from({length: highest - Math.min(...degrees) + 1}, (_, k) => `degree ${signed(highest - k)}`));
  const columns = headings.map((heading) => numbersOf(heading, 'x')[0]);
  columns.slice(1).forEach((x, k) => assert(x > columns[k] + 60));
  for (const [chord, [cx]] of places) assert.equal(cx, columns[highest - degrees[chord - 1]], `the column of chord ${chord}`);
  const sorted = [...places].sort(([one], [other]) => one - other);
  sorted.forEach(([chord, [cx, cy, r]], i) => sorted.slice(i + 1).forEach(([other, [x, height]]) => {
    if (cx === x) assert(height - cy > 2 * r, `the chords ${chord} and ${other}`);
  }));
  return places;
}

// The coefficient that the picture gives for an arrow: 1 if it is solid, and otherwise what is written on it, or null if
// that is left out
function drawnCoefficient(group, words) {
  if (!group.classes.has('dashed')) return 1;
  return words === undefined ? null : Number(words.replaceAll('−', '-').replace('new ', '').split('→').at(-1));
}

function checkArrow(group, places) {
  const [from, to] = endsOf(group).map((chord) => places.get(chord));
  const shaft = piecesOf(group.querySelector('.shaft').attributes.d);
  const tip = piecesOf(group.querySelector('.head').attributes.d.replace('Z', ''))[0][0];
  // From the right of its first circle to the left of its second one, with the same slope all the way
  assert(isClose(shaft[0][0][0], from[0] + from[2], 2) && isClose(shaft[0][0][1], from[1]), 'the start of an arrow');
  assert(isClose(tip[0], to[0] - to[2], 3) && isClose(tip[1], to[1]), 'the tip of an arrow');
  const [end] = shaft.at(-1).slice(1);
  assert(Math.hypot(end[0] - tip[0], end[1] - tip[1]) < 9);
}

function checkPicture(made, index, view) {
  const {steps} = augmentations[index];
  const wanted = new Map(views[index][view].map((arrow) => [key(arrow), arrow[2]]));
  const before = new Map((view ? views[index][view - 1] : []).map((arrow) => [key(arrow), arrow[2]]));
  const isStep = view > 0 && view <= steps.length;
  const [a, b, unit] = isStep ? steps[view - 1].pair : [];
  const svg = made.querySelector('.complex svg');
  const places = circles(svg);
  const gone = new Set(steps.slice(0, isStep ? view - 1 : view).flatMap(({pair}) => pair.slice(0, 2)));
  assert.deepEqual([...places.keys()], chords.filter((chord) => !gone.has(chord)));
  assert.deepEqual(svg.querySelectorAll('.pale').map((mark) => Number(mark.dataset.chord)), isStep ? [a, b].sort((x, z) => x - z) : []);

  const numbers = svg.querySelectorAll('.number');
  const words = new Map(numbers.map((number) => [key(endsOf(number)), number.querySelector('text').textContent]));
  assert.equal(words.size, numbers.length);
  const arrows = svg.querySelectorAll('.arrow');
  const drawn = arrows.map((group) => key(endsOf(group)));
  assert.equal(new Set(drawn).size, drawn.length, 'an arrow is drawn twice');
  let missing = 0;
  const complex = new Map();
  arrows.forEach((group, i) => {
    checkArrow(group, places);
    const [x, z] = endsOf(group);
    assert.equal(degrees[x - 1], degrees[z - 1] + 1);
    const word = words.get(drawn[i]);
    const c = drawnCoefficient(group, word);
    if (group.classes.has('vanished')) {
      assert(isStep && before.has(drawn[i]) && !wanted.has(drawn[i]) && ![x, z].some((chord) => chord === a || chord === b));
      assert(!group.classes.has('dashed') && [undefined, '×'].includes(word));
      missing += word === undefined;
      return;
    }
    if (c === null) missing += 1;
    if (group.classes.has('pair')) {
      assert.deepEqual([x, z], [a, b]);
      assert(c === unit || c === null);
      return;
    }
    complex.set(drawn[i], c);
    const old = before.get(drawn[i]) ?? 0;
    const isChanged = isStep && old !== wanted.get(drawn[i]);
    assert.equal(group.classes.has('new'), isChanged && old === 0);
    assert.equal(group.classes.has('changed'), isChanged && old !== 0);
    if (isChanged && word === undefined && c === 1) missing += 1;
    if (isChanged && word !== undefined) {
      assert.equal(word, old === 0 ? `new${c === 1 ? '' : ` ${signed(c)}`}` : `${signed(old)}→${signed(wanted.get(drawn[i]))}`);
    }
  });
  // The arrows are those of the complex, and each one has its coefficient or is one of those that are left out
  assert.deepEqual([...complex.keys()].sort(), [...wanted.keys()].sort());
  for (const [arrow, c] of complex) assert(c === null ? wanted.get(arrow) !== 1 : c === wanted.get(arrow), `the arrow ${arrow}`);
  if (isStep) {
    assert.equal(arrows.filter((group) => group.classes.has('pair')).length, 1);
    const vanished = [...before.keys()].filter((arrow) => !wanted.has(arrow) && !arrow.split(' ').map(Number).some((x) => x === a || x === b));
    assert.deepEqual(arrows.filter((group) => group.classes.has('vanished')).map((group) => key(endsOf(group))).sort(), vanished.sort());
  }
  assert.equal(numbers.every((number) => drawn.includes(key(endsOf(number)))), true);
  const note = made.querySelector('.missing');
  assert.equal(note === null, missing === 0);
  if (note) assert(note.textContent.startsWith(missing === 1 ? 'One number has' : `${missing} numbers have`));

  // What is written covers no other number, no chord and no heading, and fits into its box
  const boxes = numbers.map((number) => boxOf(number.querySelector('rect')));
  boxes.forEach((box, i) => {
    assert(box.right - box.left >= 7 * numbers[i].querySelector('text').textContent.length);
    boxes.slice(i + 1).forEach((other) => assert(isBeside(box, other), 'two numbers cover each other'));
    for (const circle of places.values()) assert(isAway(box, circle), 'a number covers a chord');
    assert(box.top > 17);
    // It is on its own arrow
    const own = arrows[drawn.indexOf(key(endsOf(numbers[i])))];
    const line = ['.shaft', '.head'].flatMap((part) => piecesOf(own.querySelector(part).attributes.d.replace('Z', '')));
    assert(near(line, [(box.left + box.right) / 2, (box.top + box.bottom) / 2], 0.5), 'a number is beside its arrow');
  });
  const [width, height] = numbersOf(svg, 'width', 'height');
  for (const [cx, cy, r] of places.values()) assert(cx - r > 0 && cx + r < width && cy - r > 17 && cy + r < height);
  return {places, missing};
}

const rowsOf = (made) => made.querySelectorAll('tbody tr');
const cellsOf = (row) => row.querySelectorAll('td');

function checkTable(made, index, view) {
  const {first, steps, left, cycles} = augmentations[index];
  const complex = new Map(views[index][view].map((arrow) => [key(arrow), arrow[2]]));
  const rows = rowsOf(made);
  if (view === steps.length + 1) {
    assert.deepEqual(rows.map((row) => cellsOf(row)[0].querySelector('button').textContent), left.map(String));
    rows.forEach((row, i) => {
      assert.equal(cellsOf(row)[1].textContent, signed(degrees[left[i] - 1]));
      // The sum that is written, read again
      const text = cellsOf(row)[2].textContent.replaceAll('−', '-').replaceAll(' ', '');
      const sum = [...text.matchAll(/([+-]?)(?:(\d+)·)?(\d+)/g)].map(([, sign, size, x]) => [Number(x), Number(`${sign}${size ?? 1}`)]);
      assert.equal(sum[0][0], left[i]);
      assert.deepEqual(sum.sort(([x], [z]) => x - z), cycles[i]);
    });
    return;
  }
  const ends = rows.map((row) => cellsOf(row)[0].querySelectorAll('button').map((button) => button.textContent).join(' '));
  ends.forEach((name, i) => assert.equal(name, key(endsOf(rows[i]))));
  assert.equal(new Set(ends).size, ends.length);
  const coefficient = new Map(rows.map((row, i) => [ends[i], cellsOf(row)[1].textContent]));
  for (const [arrow, c] of complex) assert.equal(coefficient.get(arrow), signed(c));
  if (view === 0) {
    assert.equal(rows.length, first.length);
    first.forEach(({arrow, terms, more}) => {
      const cells = cellsOf(rows[ends.indexOf(key(arrow))]);
      assert.equal(cells[1].textContent, arrow[2] === 0 ? '0, no arrow' : signed(arrow[2]));
      const lines = cells[2].querySelectorAll('div').map((line) => line.textContent);
      assert(terms.length <= 12);
      assert.deepEqual(lines, more ? [...terms, `and ${more} more term${more === 1 ? '' : 's'}`] : terms);
    });
    return;
  }
  const before = new Map(views[index][view - 1].map((arrow) => [key(arrow), arrow[2]]));
  const pair = steps[view - 1].pair;
  rows.forEach((row, i) => {
    const what = cellsOf(row)[2].textContent;
    const [old, c] = [before.get(ends[i]) ?? 0, complex.get(ends[i])];
    if (ends[i] === key(pair)) assert.deepEqual([what, coefficient.get(ends[i])], ['cancels', signed(pair[2])]);
    else if (c === undefined) assert.deepEqual([what, coefficient.get(ends[i])], [`vanishes, was ${signed(old)}`, '0']);
    else assert.equal(what, old === c ? 'stays' : old === 0 ? 'new' : `changes from ${signed(old)}`);
  });
  const vanished = steps[view - 1].changes.filter(({arrow}) => arrow[3] === 0).length;
  assert.equal(rows.length, complex.size + vanished + 1);
}

const titleOf = (index, view) => {
  const {steps} = augmentations[index];
  if (view === 0) return 'The first complex';
  if (view > steps.length) return 'What is left';
  return `Step ${view} of ${steps.length}: ${steps[view - 1].pair[0]} and ${steps[view - 1].pair[1]} cancel`;
};

function checkView(made, index, view) {
  const {steps, homology} = augmentations[index];
  assert.equal(made.querySelector('h2').textContent, titleOf(index, view));
  const texts = made.querySelectorAll('p').map((line) => line.textContent);
  if (view === 0) assert.equal(texts[0].startsWith('The linearized differential is 0'), !steps.length);
  if (view > 0 && view <= steps.length) {
    assert.equal(texts[0], steps[view - 1].text);
    assert.deepEqual(made.querySelectorAll('.changes li').map((line) => line.textContent), steps[view - 1].changes.map(({text}) => text));
  }
  if (view > steps.length) {
    assert.equal(texts[0], homology);
    assert(texts.some((text) => text.startsWith('Which chords are left depends on the order of cancelling.')));
    assert(texts.some((text) => text.includes('It need not be a cycle by itself.')));
    assert.equal(all('.arrow').length === 0 || all('article').length > 1, true);
  }
  checkTable(made, index, view);
  return checkPicture(made, index, view);
}

// Every chord keeps its place in all views
function checkPlaces(some) {
  const first = some[0].places;
  for (const {places} of some) for (const [chord, place] of places) assert.deepEqual(place, first.get(chord));
}


// ---- moving ----

const lastView = (index) => augmentations[index].steps.length + 1;
const press = (name, more = {}) => document.fire('keydown', {key: name, target: document.body, ...more});

function checkIsShown(index, view) {
  assert.equal(all('article').length, 1);
  assert.equal(all('h2')[0].textContent, titleOf(index, view));
  assert.equal(byId('count').textContent, `${titleOf(index, view)} (${view + 1} of ${lastView(index) + 1})`);
  assert.deepEqual([byId('back'), byId('next')].map((button) => button.attributes['aria-disabled']),
                   [String(view === 0), String(view === lastView(index))]);
  const buttons = byId('list').querySelectorAll('button');
  assert.deepEqual(buttons.map((button) => 'aria-current' in button.attributes), augmentations.map((_, i) => i === index));
  const {name, values, group} = augmentations[index];
  assert(byId('chosen').textContent.includes(values.length ? name : 'all values 0'));
  assert(byId('chosen').textContent.endsWith(`P(q) = ${group.polynomial}`));
}

function checkMoving() {
  const buttons = byId('list').querySelectorAll('button');
  assert.deepEqual(buttons.map((button) => button.textContent), augmentations.map(({name, values}) => (values.length ? name : 'all values 0')));
  assert.deepEqual(byId('list').querySelectorAll('h2').map((line) => line.textContent), groups.map(({heading}) => heading));
  assert.deepEqual(byId('polynomials').querySelectorAll('li').map((line) => line.textContent), groups.map(({heading}) => heading));
  // In the list each heading comes before its augmentations
  assert.deepEqual([...byId('list').children].map(({tag}) => tag), groups.flatMap((group) => ['h2', ...group.augmentations.map(() => 'button')]));
  augmentations.forEach(({values}, index) => {
    byId('list').fire('click', {target: buttons[index]});
    checkFront(new Map(values));
    const seen = [];
    for (let view = 0; view <= lastView(index); view++) {
      checkIsShown(index, view);
      seen.push(checkView(all('article')[0], index, view));
      if (view % 2) press('ArrowRight');
      else byId('next').fire('click');
    }
    checkPlaces(seen);
    checkIsShown(index, lastView(index));
  });
  const [index, last] = [augmentations.length - 1, lastView(augmentations.length - 1)];
  press('ArrowLeft', {altKey: true});
  press('ArrowLeft', {target: byId('size')});
  checkIsShown(index, last);
  press('ArrowLeft');
  checkIsShown(index, last - 1);
  // Back to an earlier view: it is the same as before
  checkView(all('article')[0], index, last - 1);
  for (let i = 0; i <= last; i++) byId('back').fire('click');
  checkIsShown(index, 0);
  checkView(all('article')[0], index, 0);
  byId('list').fire('click', {target: buttons[0]});
  checkIsShown(0, 0);
}


// ---- following a chord ----

function checkIsFollowed(chord) {
  const main = byId('main');
  const picks = main.querySelectorAll('.pick');
  for (const pick of picks) {
    const isIt = Number(pick.dataset.chord) === chord;
    assert.deepEqual([pick.classes.has('followed'), pick.attributes['aria-pressed']], [isIt, String(isIt)]);
  }
  assert.equal(stage.classes.has('following'), chord !== null);
  for (const part of all('.arrow, .number, tbody tr')) assert.equal(part.classes.has('mine'), endsOf(part).includes(chord));
}

function checkFollowing() {
  const main = byId('main');
  const inFront = () => byId('front').querySelectorAll('.chord');
  const click = (target) => main.fire('click', {target});
  checkIsFollowed(null);
  for (const chord of chords.filter((_, i) => i < 4 || i === chords.length - 1)) {
    click(inFront()[chord - 1]);
    checkIsFollowed(chord);
    byId('next').fire('click');
    checkIsFollowed(chord);
    byId('back').fire('click');
    click(all('.complex .chord')[chord - 1]);
    checkIsFollowed(null);
  }
  const button = all('td button').at(-1);
  if (button) {
    click(button);
    checkIsFollowed(Number(button.dataset.chord));
    // The table does this by itself, with a click
    main.fire('keydown', {target: button, key: 'Enter'});
    checkIsFollowed(Number(button.dataset.chord));
    click(button);
  }
  for (const picks of [inFront(), all('.complex .chord')]) {
    assert.deepEqual(picks.map((part) => part.attributes.tabindex), picks.map((_, i) => (i ? '-1' : '0')));
    main.fire('keydown', {target: picks[0], key: 'ArrowUp'});
    assert.equal(picks.at(-1).attributes.tabindex, '0');
    for (const name of ['Enter', ' ']) {
      main.fire('keydown', {target: picks.at(-1), key: name});
      checkIsFollowed(name === 'Enter' ? Number(picks.at(-1).dataset.chord) : null);
    }
  }
}


// ---- the settings ----

function checkSettings() {
  const last = lastView(0);
  set('coefficients', false);
  assert(all('.number').every((number) => ['new', 'changed', '×'].includes(number.querySelector('text').textContent)));
  const dashed = all('.arrow').filter((group) => group.classes.has('dashed')).length;
  assert.equal(dashed, views[0][0].filter(([, , c]) => c !== 1).length);
  byId('next').fire('click');
  assert(all('.number').every((number) => ['new', 'changed', '×'].includes(number.querySelector('text').textContent)));
  byId('back').fire('click');
  set('coefficients', true);
  for (const size of ['50', '200', '100']) {
    set('size', size);
    assert.equal(byId('size-value').textContent, `${size} %`);
    checkView(all('article')[0], 0, 0);
  }
  set('layout', 'all');
  assert.equal(all('article').length, last + 1);
  checkPlaces(all('article').map((made, view) => checkView(made, 0, view)));
  byId('next').fire('click');
  assert.equal(byId('count').textContent, `${titleOf(0, 1)} (2 of ${last + 1})`);
  assert.equal(all('article').length, last + 1);
  set('layout', 'one');
  checkIsShown(0, 1);
}

// The size that is chosen for the reader: from 60 to 100 in steps of 5, and the largest one at which both pictures fit
function checkFitting() {
  const widthNow = () => Math.max(...byId('main').querySelectorAll('.scroll svg').map((svg) => numbersOf(svg, 'width')[0])) + 6;
  for (const room of [stageWidth, 5000, 900, 500, 300, 5000]) {
    stage.clientWidth = room;
    window.fire('resize');
    const size = Number(byId('size').value);
    assert([60, 65, 70, 75, 80, 85, 90, 95, 100].includes(size));
    assert(size === 60 || widthNow() <= room, `${widthNow()} is too wide at ${size} %`);
    if (room === 5000) assert.equal(size, 100);
    assert.equal(byId('size-value').textContent, `${size} %`);
  }
}

function checkNoAugmentation() {
  for (const id of ['list', 'controls', 'chosen', 'polynomials', 'meaning', 'coefficients-setting', 'layout-setting']) assert(byId(id).hidden, id);
  assert.equal(all('article').length, 0);
  checkFront(new Map());
  press('ArrowRight');
  assert.equal(all('article').length, 0);
  byId('main').fire('click', {target: byId('front').querySelectorAll('.chord')[0]});
  assert(byId('front').querySelectorAll('.chord')[0].classes.has('followed'));
}

const lines = (id) => byId(id).querySelectorAll('p').map((line) => line.textContent);
assert.equal(byId('title').textContent, data.title);
assert.deepEqual([lines('definitions'), lines('summary')], [data.definitions, data.summary]);
assert.equal(byId('meaning').textContent, data.meaning ?? '');
assert.equal(views.length, augmentations.length);
checkFitting();
if (augmentations.length) {
  checkMoving();
  checkFollowing();
  checkSettings();
} else checkNoAugmentation();
