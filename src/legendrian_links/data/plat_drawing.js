// The part of the scripts that the pages of save_steps and of save_rulings have in common: making elements, strands, the
// numbers of crossings, and plats and braids. pages.py puts each part into the templates move_steps.html and rulings.html.
// They define byId, and the settings and styles that belong to the classes used here.

// @@ELEMENTS@@
function element(tag, attributes = {}, ...children) {
  const made = document.createElement(tag);
  for (const [name, value] of Object.entries(attributes)) made.setAttribute(name, value);
  made.append(...children);
  return made;
}

function drawing(tag, attributes = {}, ...children) {
  const made = document.createElementNS(byId('drawing').namespaceURI, tag);
  for (const [name, value] of Object.entries(attributes)) made.setAttribute(name, value);
  made.append(...children);
  return made;
}

const signed = (number) => String(number).replace('-', '−');
const counted = (number, noun) => `${number} ${noun}${number === 1 ? '' : 's'}`;
const rounded = (point) => point.map((number) => Math.round(number * 100) / 100).join(' ');

// @@STRANDS@@
// One element for a strand of a braid or an edge of a grid. line is its path, with gaps where it passes under, and whole
// is the path without gaps
function strand({key, label, line, whole, marked = false, colour = null, more = []}) {
  const group = drawing('g', {
    class: marked ? 'pick strand marked' : 'pick strand', 'data-key': key, tabindex: -1, role: 'button', 'aria-label': label,
  });
  if (colour !== null) group.setAttribute('style', `--colour: var(--c${colour % N_COLOURS})`);
  const tooltip = drawing('title');
  tooltip.textContent = label;
  group.append(tooltip, drawing('path', {class: 'halo', d: whole}), drawing('path', {class: 'touch', d: whole}));
  group.append(drawing('path', {class: 'line', d: line}), ...more);
  return group;
}

function text(content, x, y, attributes = {}) {
  const made = drawing('text', {x, y, 'text-anchor': 'middle', ...attributes});
  made.textContent = content;
  return made;
}

// The numbers 1, 2, ... of the crossings at these points. right and down lead from a crossing to its number. The numbers
// go in front of the strands, and the circle that fills behind a chosen number goes under them, so that it hides nothing
function crossingNumbers(points, section, [right, down]) {
  const places = points.map(([x, y], i) => ({cx: x + right, cy: y + down, r: 9, key: `crossing ${section} ${i + 1}`}));
  const behind = places.map(({key, ...circle}) => drawing('circle', {class: 'under-number', 'data-key': key, ...circle}));
  const above = places.map(({key, ...circle}, i) => {
    const label = `Crossing ${i + 1}`;
    const tooltip = drawing('title');
    tooltip.textContent = label;
    return drawing('g', {class: 'pick crossing', 'data-key': key, tabindex: -1, role: 'button', 'aria-label': label},
                   tooltip, drawing('circle', circle), text(i + 1, circle.cx, circle.cy + 4));
  });
  return {behind, above};
}

// The strands come after the marks, so that they lie on them. The first one can be reached with the Tab key
function frame(width, height, label, behind, strands, above = []) {
  strands[0]?.setAttribute('tabindex', 0);
  const size = {width, height, viewBox: `0 0 ${width} ${height}`};
  return drawing('svg', {...size, role: 'group', 'aria-label': label}, ...behind, ...strands, ...above);
}

// @@CROSSINGS@@
const CUT = 0.16;    // the gap of the lower strand at a crossing goes from 0.5 - CUT to 0.5 + CUT on its curve

const between = (a, b, t) => a + (b - a) * t;

// The control points of the piece from s to t of a cubic curve
function curvePiece(points, s, t) {
  const value = (...parameters) => parameters.reduce(
    (row, u) => row.slice(1).map((point, i) => point.map((_, k) => between(row[i][k], point[k], u))), points)[0];
  return [value(s, s, s), value(s, s, t), value(s, t, t), value(t, t, t)];
}

function crossingCurve(x, width, from, to, isOver) {
  const points = [[x, from], [x + width / 2, from], [x + width / 2, to], [x + width, to]];
  const curve = (piece) => `C${piece.slice(1).map(rounded).join(' ')}`;
  if (isOver) return curve(points);
  const [first, last] = [curvePiece(points, 0, 0.5 - CUT), curvePiece(points, 0.5 + CUT, 1)];
  return `${curve(first)}M${rounded(last[0])}${curve(last)}`;
}

// The path of each strand, by its place at the left edge. begin and end are what comes before and after the crossings, for
// each place. Every strand goes under nowhere if withGaps is false
function strandPaths(braid, {left, width, y, begin, end}, withGaps) {
  const order = Array.from({length: braid.strands}, (_, place) => place);
  const paths = order.map(begin);
  braid.crossings.forEach(([upper, lower, over], j) => {
    const x = left + j * width;
    const place = Math.abs(braid.word[j]) - 1;
    order.forEach((number, here) => {
      if (here !== place && here !== place + 1) paths[number] += `H${x + width}`;
    });
    for (const [number, from, to] of [[upper - 1, place, place + 1], [lower - 1, place + 1, place]]) {
      paths[number] += crossingCurve(x, width, y(from), y(to), !withGaps || number === over - 1);
      order[to] = number;
    }
  });
  order.forEach((number, place) => { paths[number] += end(place); });
  return {paths, order};
}
