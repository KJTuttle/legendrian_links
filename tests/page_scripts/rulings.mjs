// The page that save_rulings in ruling_pages.py writes. The regions of the eyes are read from the drawn paths and
// compared with the eyes in the data and with the drawn strands.
import assert from 'node:assert/strict';
import {byId, checkCrossing, data, document, piecesOf, set, stageWidth, window} from './saved_page.mjs';

const {strands: n, places, rulings} = data;
const stage = byId('stage');
const all = (selector) => stage.querySelectorAll(selector);

// Where things are at full size
const [WIDTH, STEP, CUSP, LEFT, TOP] = [44, 38, 32, 56, 16];
const y = (place) => TOP + STEP * place;
const center = (j) => [LEFT + WIDTH * (j + 0.5), y(places[j] + 0.5)];
const RIGHT = LEFT + WIDTH * places.length;
const tip = (place) => y(place - place % 2 + 0.5);
const isClose = (a, b, limit = 0.1) => Math.abs(a - b) < limit;

// The heights at which a drawn path meets a vertical line that goes through none of its corners
function heights(pieces, x) {
  return pieces.filter(([[a], [b]]) => (a - x) * (b - x) < 0)
    .map(([[a, c], [b, d]]) => c + (d - c) * (x - a) / (b - a)).sort((one, other) => one - other);
}

const eyeName = (eye) => String.fromCharCode(64 + eye);
const eyeOf = (part) => Number(part.dataset.key.split(' ')[1]);

// The strands of the front. Returns the height of the strand that goes down at each crossing, and of the one that goes up
function checkStrands(svg) {
  const lines = svg.querySelectorAll('.line').map(({attributes}) => ({line: piecesOf(attributes.d)}));
  assert.equal(lines.length, n);
  const order = lines.map((_, number) => number);
  const curves = places.map((place, j) => {
    const [down, up] = [order[place], order[place + 1]];
    const [x, middle] = center(j);
    // The one that goes down to the right is drawn at the crossing. The other one has a gap, and is its mirror image
    const goesDown = (at) => heights(lines[down].line, at)[0];
    const goesUp = (at) => 2 * middle - goesDown(at);
    const whole = [-2.5, -1.5, -0.5, 0.5, 1.5].map((k) => [[x + k, goesUp(x + k)], [x + k + 1, goesUp(x + k + 1)]]);
    checkCrossing({down: lines[down], up: {...lines[up], whole}}, 'down', 'up', [x, middle]);
    for (const at of [x - 0.45 * WIDTH, x - 0.3 * WIDTH, x + 0.3 * WIDTH, x + 0.45 * WIDTH]) {
      assert(isClose(heights(lines[up].line, at)[0], goesUp(at), 0.3), `the lower strand is not where it should be at ${at}`);
    }
    [order[place], order[place + 1]] = [up, down];
    // The strands beside the crossing stay in their places
    order.forEach((number, here) => {
      if (here !== place && here !== place + 1) assert(isClose(heights(lines[number].line, x + 1)[0], y(here)));
    });
    return {down: goesDown, up: goesUp};
  });
  lines.forEach(({line}, place) => assert(isClose(line[0][0][0], LEFT - CUSP) && isClose(line[0][0][1], tip(place))));
  order.forEach((number, place) => {
    const [, end] = lines[number].line.at(-1);
    assert(isClose(end[0], RIGHT + CUSP) && isClose(end[1], tip(place)));
  });
  return {curves, lines, order};
}

// The heights of the two edges of an eye in the column of crossing j, at x
function wantedHeights(ruling, eye, j, x, curves) {
  const isSwitch = ruling.switches.includes(j + 1);
  return [0, 1].map((k) => {
    const at = ruling.eyes[j].flatMap((other, place) => (other === eye ? [place] : []))[k];
    const side = at - places[j];
    if (side !== 0 && side !== 1) return y(at);
    // Along the strand, or back on the other one after a switch
    const isBack = isSwitch && x > center(j)[0];
    return (side === 0) !== isBack ? curves[j].down(x) : curves[j].up(x);
  });
}

function checkEyes(svg, ruling, {curves, lines, order}) {
  const eyes = svg.querySelectorAll('.eye');
  assert.deepEqual(eyes.map(eyeOf), Array.from({length: n / 2}, (_, k) => k + 1));
  for (const group of eyes) {
    const eye = eyeOf(group);
    assert.equal(group.attributes.style, `--colour: var(--c${(eye - 1) % 8})`);
    const edge = piecesOf(group.querySelector('.region').attributes.d.replace('Z', ''));
    // It is closed, from the left cusp to the right one
    assert(isClose(edge[0][0][0], LEFT - CUSP) && isClose(edge[0][0][1], y(2 * (eye - 1) + 0.5)));
    assert.deepEqual(edge[0][0], edge.at(-1)[1]);
    edge.slice(1).forEach(([from], i) => assert.deepEqual(from, edge[i][1]));
    const lastPlace = ruling.eyes.at(-1).indexOf(eye);
    assert(edge.some(([, to]) => isClose(to[0], RIGHT + CUSP) && isClose(to[1], tip(lastPlace))), `eye ${eye} does not close`);
    // Between two crossings, the edges are at the two places of the eye
    ruling.eyes.forEach((row, j) => {
      const wanted = row.flatMap((other, place) => (other === eye ? [y(place)] : []));
      const found = heights(edge, LEFT + WIDTH * j + (j ? -0.01 : 0.01));
      assert(found.length === 2 && found.every((height, k) => isClose(height, wanted[k])), `eye ${eye} after crossing ${j}`);
    });
    places.forEach((_, j) => {
      for (const part of [0.03, 0.13, 0.27, 0.41, 0.49, 0.51, 0.63, 0.77, 0.91]) {
        const x = LEFT + WIDTH * (j + part);
        const [found, wanted] = [heights(edge, x), wantedHeights(ruling, eye, j, x, curves)];
        // The curves are read as short straight lines, so there is a small difference
        assert(found.length === 2 && found.every((height, k) => isClose(height, wanted[k], 0.3)),
               `eye ${eye} at crossing ${j + 1}: ${found} and not ${wanted}`);
      }
    });
    // In the cusps the edges are the strands
    const [first, last] = [ruling.eyes[0].indexOf(eye), lastPlace];
    for (const [x, some] of [[LEFT - 0.4 * CUSP, [first, first + 1]], [RIGHT + 0.6 * CUSP, [order[last], order[last + 1]]]]) {
      const wanted = some.map((number) => heights(lines[number].line, x)[0]);
      heights(edge, x).forEach((height, k) => assert(isClose(height, wanted[k], 0.3), `eye ${eye} in a cusp`));
    }
  }
}

// Each switch has a ring, and two corners that meet at the crossing and turn back there, in the colours of their eyes
function checkSwitches(svg, ruling) {
  const rings = svg.querySelectorAll('.ring').map(({attributes: {cx, cy}}) => [cx, cy]);
  const wanted = ruling.switches.map((number) => center(number - 1));
  assert.equal(rings.length, wanted.length);
  rings.forEach(([cx, cy], i) => assert(isClose(cx, wanted[i][0]) && isClose(cy, wanted[i][1])));
  const corners = svg.querySelectorAll('.corner');
  assert.equal(corners.length, 2 * ruling.switches.length);
  corners.forEach(({attributes}, i) => {
    const j = ruling.switches[Math.floor(i / 2)] - 1;
    const side = i % 2;
    const [x, middle] = center(j);
    const pieces = piecesOf(attributes.d);
    const [start, end] = [pieces[0][0], pieces.at(-1)[1]];
    assert(isClose(start[1], end[1]) && start[0] < x - 5 && end[0] > x + 5, `a corner at crossing ${j + 1} does not turn back`);
    const near = pieces.flat().filter(([a]) => isClose(a, x));
    // The line is as thick as its tip is away from the crossing, for strands of this slope
    const away = attributes['stroke-width'] / 2 * Math.hypot(1, 2 * STEP / WIDTH);
    assert(near.length && near.every(([, b]) => isClose(b, middle + (side ? away : -away))), `the tip at crossing ${j + 1}`);
    assert(side ? start[1] > near[0][1] : start[1] < near[0][1]);
    assert.equal(attributes.style, `--colour: var(--c${(ruling.eyes[j][places[j] + side] - 1) % 8})`);
  });
}

function checkNumbers(svg, isShown = true) {
  const numbers = svg.querySelectorAll('.crossing');
  assert.equal(numbers.length, isShown ? places.length : 0);
  numbers.forEach((group, j) => {
    assert.equal(String(group.querySelector('text').textContent), String(j + 1));
    const {cx, cy} = group.querySelector('circle').attributes;
    assert(isClose(cx, center(j)[0]) && cy < center(j)[1] && cy > center(j)[1] - STEP);
  });
}

// How the two eyes lie, by the definition
function position(eyes, i) {
  const [p, q] = [i, i + 1].map((here) => eyes.flatMap((eye, place) => (eye === eyes[here] ? [place] : [])));
  if (p[1] < q[0] || q[1] < p[0]) return 'disjoint';
  return (p[0] < q[0] && q[1] < p[1]) || (q[0] < p[0] && p[1] < q[1]) ? 'nested' : 'interlaced';
}

function checkTable(made, ruling) {
  const rows = made.querySelectorAll('tbody tr');
  assert.equal(rows.length, places.length);
  rows.forEach((row, j) => {
    const [number, degree, eyes, how, what] = row.querySelectorAll('td');
    const wanted = position(ruling.eyes[j], places[j]);
    assert.equal(number.querySelector('button').textContent, String(j + 1));
    assert.equal(degree.textContent, String(data.degrees[j]).replace('-', '−'));
    assert.equal(eyes.textContent, ruling.eyes[j].slice(places[j], places[j] + 2).map(eyeName).join(', '));
    assert.equal(how.textContent, wanted);
    const isGraded = data.rho === 0 ? data.degrees[j] === 0 : data.degrees[j] % data.rho === 0;
    const isSwitch = ruling.switches.includes(j + 1);
    assert.equal(what.textContent.startsWith('Switch: '), isSwitch);
    assert.equal(what.textContent.startsWith('The eyes pass.'), !isSwitch);
    assert.equal(what.textContent.includes('No switch is possible'), !isSwitch && !(isGraded && wanted !== 'interlaced'));
    assert.equal(what.textContent.includes('the eyes are interlaced'), !isSwitch && wanted === 'interlaced');
    assert.equal(what.textContent.includes('the degree is not'), !isSwitch && !isGraded);
    assert.equal(what.textContent.includes('would be allowed'), !isSwitch && isGraded && wanted !== 'interlaced');
  });
}

function checkTerm(made, {switches, power, term}) {
  const words = made.querySelector('.term').textContent;
  assert.equal(power, switches.length - n / 2 + data.components);
  const plural = (number, one, many) => `${number} ${number === 1 ? one : many}`;
  assert.equal(words, `${plural(switches.length, 'switch', 'switches')} − ${plural(n / 2, 'right cusp', 'right cusps')} + `
    + `${plural(data.components, 'component', 'components')} = ${String(power).replace('-', '−')}, so the term in the ruling `
    + `polynomial is ${term}.`);
}

function checkRuling(made, ruling, index) {
  assert.equal(made.querySelector('h2').textContent, `Ruling ${index + 1}`);
  const {switches} = ruling;
  assert.equal(made.querySelector('p').textContent, ['This ruling has no switches.', `One switch, at crossing ${switches[0]}.`][
    switches.length] ?? `Switches at crossings ${switches.slice(0, -1).join(', ')} and ${switches.at(-1)}.`);
  const svg = made.querySelector('svg');
  const front = checkStrands(svg);
  checkEyes(svg, ruling, front);
  checkSwitches(svg, ruling);
  checkNumbers(svg);
  // The strands are on top of the eyes and of the lines at the switches
  const parts = [...svg.all()];
  const at = (selector) => svg.querySelectorAll(selector).map((part) => parts.indexOf(part));
  assert(Math.max(...at('.region'), ...at('.corner')) < Math.min(...at('.line')));
  assert.deepEqual(made.querySelectorAll('.legend button').map(eyeOf), Array.from({length: n / 2}, (_, k) => k + 1));
  checkTerm(made, ruling);
  if (places.length) checkTable(made, ruling);
}

const count = () => byId('count').textContent;
const wantedCount = (index) => `Ruling ${index + 1} ${data.isComplete ? `of ${rulings.length}`
  : `of the ${rulings.length} shown here, out of ${data.number}`}`;

function checkIsShown(index) {
  assert.equal(all('article').length, 1);
  assert.equal(all('h2')[0].textContent, `Ruling ${index + 1}`);
  assert.equal(count(), wantedCount(index));
  assert.deepEqual(byId('list').querySelectorAll('button').map((button) => 'aria-current' in button.attributes),
                   rulings.map((_, i) => i === index));
}

function checkMoving() {
  const last = rulings.length - 1;
  const key = (name, more = {}) => document.fire('keydown', {key: name, target: document.body, ...more});
  rulings.forEach((ruling, index) => {
    checkIsShown(index);
    checkRuling(all('article')[0], ruling, index);
    byId('next').fire('click');
  });
  assert.equal(byId('next').attributes['aria-disabled'], 'true');
  checkIsShown(last);
  key('ArrowLeft');
  checkIsShown(Math.max(last - 1, 0));
  key('ArrowRight');
  checkIsShown(last);
  key('ArrowLeft', {altKey: true});
  key('ArrowLeft', {target: byId('size')});
  checkIsShown(last);
  byId('back').fire('click');
  checkIsShown(Math.max(last - 1, 0));
  const buttons = byId('list').querySelectorAll('button');
  assert.equal(buttons.length, rulings.length);
  buttons.forEach((button, i) => {
    const [number, switches, term] = button.querySelectorAll('span').map((span) => span.textContent);
    assert.deepEqual([number, term], [String(i + 1), rulings[i].term]);
    assert.deepEqual((switches.match(/\d+/g) || []).map(Number), rulings[i].switches);
  });
  byId('list').fire('click', {target: buttons[last]});
  checkIsShown(last);
  byId('list').fire('click', {target: buttons[0]});
  checkIsShown(0);
}

// An eye or a crossing that is chosen is marked in the picture, the legend and the table, and on the other pages too
function checkFollowing() {
  const followed = () => all('.followed').map((part) => part.dataset.key);
  const chosen = () => all('.chosen').map((part) => part.dataset.key);
  stage.fire('click', {target: all('.eye')[0]});
  assert.deepEqual(followed(), ['eye 1', 'eye 1']);
  byId('next').fire('click');
  byId('back').fire('click');
  assert.deepEqual(followed(), ['eye 1', 'eye 1']);
  stage.fire('click', {target: all('.eye')[0]});
  assert.deepEqual(followed(), []);
  stage.fire('click', {target: all('.legend button').at(-1)});
  assert.deepEqual(followed(), [`eye ${n / 2}`, `eye ${n / 2}`]);
  stage.fire('click', {target: all('.legend button').at(-1)});
  assert.deepEqual(followed(), []);
  // By keyboard: Enter on the first eye, and down through the picture
  const picks = all('svg .pick');
  assert.deepEqual(picks.map((part) => part.attributes.tabindex), picks.map((_, i) => (i ? '-1' : '0')));
  stage.fire('keydown', {target: picks[0], key: 'Enter'});
  assert.deepEqual(followed(), ['eye 1', 'eye 1']);
  stage.fire('keydown', {target: picks[0], key: 'ArrowUp'});
  assert.equal(picks.at(-1).attributes.tabindex, '0');
  // The buttons in the legend and in the table do this by themselves, with a click
  stage.fire('keydown', {target: all('.legend button')[0], key: 'Enter'});
  assert.deepEqual(followed(), ['eye 1', 'eye 1']);
  stage.fire('click', {target: all('.legend button')[0]});
  if (!places.length) return;
  const last = `crossing 0 ${places.length}`;
  stage.fire('click', {target: all('td button').at(-1)});
  assert.deepEqual([followed(), chosen()], [[last, last], [last, last]]);
  assert.equal(all('td button').at(-1).attributes['aria-pressed'], 'true');
  stage.fire('click', {target: all('.crossing').at(-1)});
  assert.deepEqual([followed(), chosen()], [[], []]);
  stage.fire('click', {target: all('.crossing')[0]});
  assert(all('tbody tr')[0].classes.has('followed'));
  // Without the numbers, the column of the crossing is still marked
  set('numbers', false);
  assert.deepEqual(chosen(), ['crossing 0 1']);
  set('numbers', true);
  stage.fire('click', {target: all('.crossing')[0]});
}

function checkSettings() {
  set('numbers', false);
  checkNumbers(all('svg')[0], false);
  set('numbers', true);
  set('shading', false);
  assert(stage.classes.has('plain') && all('.eye').length === n / 2);
  set('shading', true);
  assert(!stage.classes.has('plain'));
  const width = Number(all('svg')[0].attributes.width);
  set('size', '200');
  // Twice as large, but for the margins
  assert(isClose(Number(all('svg')[0].attributes.width), width + 2 * CUSP + WIDTH * places.length));
  set('size', '100');
  set('layout', 'all');
  assert.equal(all('article').length, rulings.length);
  all('article').forEach((made, index) => checkRuling(made, rulings[index], index));
  byId('next').fire('click');
  assert.equal(count(), wantedCount(Math.min(1, rulings.length - 1)));
  set('layout', 'one');
}

// The size that is chosen for the reader: from 60 to 100 in steps of 5, and the largest one at which the front fits
function checkFitted(room) {
  const size = Number(byId('size').value);
  const widthAt = (percent) => 48 + percent / 100 * (2 * CUSP + WIDTH * places.length) + 6;
  assert([60, 65, 70, 75, 80, 85, 90, 95, 100].includes(size), `size ${size}`);
  assert(size === 60 || widthAt(size) <= room, `the front is too wide at ${size} %`);
  assert(size === 100 || widthAt(size + 5) > room, `the front could be larger than ${size} %`);
  assert(all('svg').every((svg) => isClose(Number(svg.attributes.width) + 6, widthAt(size))));
  assert.equal(byId('size-value').textContent, `${size} %`);
}

function checkFitting() {
  checkFitted(stageWidth);
  const layouts = rulings.length ? ['all', 'one'] : ['one'];
  for (const layout of layouts) {
    set('layout', layout);
    for (const room of [5000, 1000, 700, 500, 300, stageWidth]) {
      stage.clientWidth = room;
      window.fire('resize');
      checkFitted(room);
    }
  }
  // Another setting does not count as moving the slider
  set('numbers', false);
  set('numbers', true);
  stage.clientWidth = 640;
  window.fire('resize');
  checkFitted(640);
  // Once the reader moves it, it stays, in another window and with another layout and ruling
  for (const size of ['145', '100']) {
    set('size', size);
    stage.clientWidth = 300;
    window.fire('resize');
    byId('next').fire('click');
    byId('back').fire('click');
    for (const layout of layouts) set('layout', layout);
    assert.deepEqual([byId('size').value, byId('size-value').textContent], [size, `${size} %`]);
  }
}

function checkNoRuling() {
  for (const id of ['list', 'controls', 'shading-setting', 'layout-setting']) assert(byId(id).hidden, id);
  assert.equal(all('article').length, 1);
  assert.deepEqual(['.eye', '.ring', '.corner', 'table', '.legend'].map((part) => all(part).length), [0, 0, 0, 0, 0]);
  checkStrands(all('svg')[0]);
  checkNumbers(all('svg')[0]);
  document.fire('keydown', {key: 'ArrowRight', target: document.body});
  assert.equal(all('article').length, 1);
}

assert.equal(byId('title').textContent, data.title);
assert.equal(byId('definition').textContent, data.definition);
assert.deepEqual(byId('summary').querySelectorAll('p').map((line) => line.textContent), data.summary);
assert(byId('number').textContent.startsWith(data.numberText));
assert.equal(byId('number').textContent.includes(data.noRuling ?? '?'), rulings.length === 0);
assert.equal(byId('number').classes.has('warning'), !data.isComplete);
assert.equal(byId('numbers-setting').hidden, places.length === 0);
checkFitting();
if (rulings.length) {
  checkMoving();
  checkFollowing();
  checkSettings();
} else checkNoRuling();
