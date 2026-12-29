// Runs the script of a saved HTML page, does what a reader would do, and prints the page as it then stands, ready for
// WeasyPrint, which runs no scripts and styles neither drawings nor controls as a browser does.
//     node saved_page.mjs PAGE ACTIONS WIDTH
// ACTIONS is a JSON list: "selector" clicks, ["selector", value] sets a menu, a slider or a tick box.
import {readFileSync} from 'node:fs';
import {createRequire} from 'node:module';

const require = createRequire(`${process.env.JSDOM_FOLDER ?? process.cwd()}/`);
const {JSDOM} = require('jsdom');
const [page, actions, width] = process.argv.slice(2);

let VALUES = {};

// The colours of the light theme, in place of the CSS variables
function plainStyle(css) {
  const values = VALUES = Object.fromEntries([...css.matchAll(/:root\s*{([^}]*)}/g)].slice(0, 1)
    .flatMap(([, block]) => [...block.matchAll(/(--[\w-]+):\s*([^;]+);/g)].map(([, name, value]) => [name, value.trim()])));
  let text = css.replace(/@media (?:screen and \(prefers-color-scheme: dark\)|\(prefers-color-scheme: dark\)|print|\(max-width: \d+px\)) {(?:[^{}]*{[^{}]*})*[^{}]*}/g, '');
  while (/var\(--/.test(text)) {
    const before = text;
    text = text.replace(/var\((--[\w-]+)(?:,[^()]*)?\)/g, (whole, name) => values[name] ?? whole);
    if (text === before) break;
  }
  return text;
}

const html = readFileSync(page, 'utf8').replace(/<style>([\s\S]*?)<\/style>/g, (_, css) => `<style>${plainStyle(css)}</style>`);
const {window} = new JSDOM(html, {
  runScripts: 'dangerously',
  beforeParse(w) {
    Object.defineProperty(w.HTMLElement.prototype, 'clientWidth', {get: () => Number(width)});
    w.Element.prototype.scrollIntoView = () => {};
    w.matchMedia = () => ({matches: false, addEventListener() {}});
  },
});
const {document} = window;
for (const action of JSON.parse(actions)) {
  const [selector, value] = [action].flat();
  const element = document.querySelector(selector);
  if (!element) throw new Error(`nothing on the page is ${selector}`);
  if (value === undefined) {
    element.dispatchEvent(new window.MouseEvent('click', {bubbles: true}));
  } else {
    if (typeof value === 'boolean') element.checked = value; else element.value = value;
    for (const type of ['input', 'change']) element.dispatchEvent(new window.Event(type, {bubbles: true}));
  }
}

// The value of a variable that a rule sets on the element or above it, such as the colour of a strand
function variable(element, name) {
  for (let at = element; at; at = at.parentElement) {
    const value = window.getComputedStyle(at).getPropertyValue(name).trim();
    if (value) return value;
  }
  return 'none';
}

const resolved = (element, value) => {
  let text = value;
  for (let i = 0; i < 5 && text.includes('var('); i++) text = text.replace(/var\((--[\w-]+)\)/g, (_, name) => VALUES[name] ?? variable(element, name));
  return text;
};

const SVG_STYLE = ['fill', 'stroke', 'stroke-width', 'stroke-dasharray', 'stroke-linecap', 'stroke-linejoin', 'opacity',
  'fill-opacity', 'stroke-opacity', 'font-size', 'font-weight', 'font-style', 'font-family', 'text-anchor',
  'dominant-baseline', 'visibility'];
// jsdom does not know that an attribute such as fill="none" styles a drawing, so a value that is only the default gives
// way to the attribute of an element above
const INITIAL = {fill: 'rgb(0, 0, 0)', stroke: 'none', 'stroke-width': '1px', 'text-anchor': 'start', 'font-size': 'medium'};
const fromAttribute = (element, name, value) => element.hasAttribute(name)
  || (element.closest(`svg [${name}]`) !== null && (value === INITIAL[name] || !(name in INITIAL)));
const drawn = [...document.querySelectorAll('svg *')].map((element) => {
  const style = window.getComputedStyle(element);
  const found = SVG_STYLE.filter((name) => style.getPropertyValue(name) && !fromAttribute(element, name, style.getPropertyValue(name)) && !(name === 'visibility' && style.visibility === 'visible'))
    .map((name) => `${name}: ${resolved(element, style.getPropertyValue(name))}`);
  if (style.display === 'none') found.push('display: none');
  return [element, found.join('; ')];
});
for (const [element, style] of drawn) if (style) element.setAttribute('style', style);
for (const element of document.querySelectorAll('[style*="var("]')) element.setAttribute('style', resolved(element, element.getAttribute('style')));
for (const patch of document.querySelectorAll('.legend .patch')) patch.setAttribute('style', `background: ${resolved(patch, 'var(--colour)')}`);
// Controls as plain boxes that look like those of a browser
const box = (kind, text) => Object.assign(document.createElement('span'), {className: `shown-${kind}`, textContent: text});
for (const select of document.querySelectorAll('select')) select.replaceWith(box('menu', `${select.selectedOptions[0]?.textContent ?? ''}  ▾`));
for (const input of document.querySelectorAll('input')) {
  if (input.type === 'checkbox') input.replaceWith(box(input.checked ? 'ticked' : 'open', input.checked ? '✓' : ''));
  if (input.type === 'range') {
    const slider = box('slider', '');
    slider.innerHTML = `<span style="margin-left: ${Math.round(100 * (input.value - input.min) / (input.max - input.min))}px"></span>`;
    input.replaceWith(slider);
  }
}
for (const element of document.querySelectorAll('script, noscript, [hidden]')) element.remove();
process.stdout.write(`<!doctype html>\n${document.documentElement.outerHTML}`);
