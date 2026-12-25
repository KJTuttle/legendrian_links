// The small part of a browser's page that the scripts of the web app need, for tests/test_page_scripts.py. A page is a
// list of elements {tag, attributes, parent, text} in the order of the page, as that file reads them from the HTML.
import vm from 'node:vm';

const compound = /([a-z][\w-]*)|\.([\w-]+)|#([\w-]+)|\[([\w-]+)(?:="([^"]*)")?\]|:not\(([^)]*)\)/gi;
const camel = (name) => name.replace(/-(\w)/g, (_, letter) => letter.toUpperCase());

function matches(element, selector) {
  return selector.split(',').some((alternative) => {
    const parts = alternative.trim().split(/\s+/);
    if (!matchesOne(element, parts.pop())) return false;
    for (let above = element.parent; parts.length && above; above = above.parent) {
      if (matchesOne(above, parts.at(-1))) parts.pop();
    }
    return !parts.length;
  });
}

function matchesOne(element, part) {
  for (const [, tag, className, id, attribute, value, not] of part.matchAll(compound)) {
    if (tag && element.tag !== tag) return false;
    if (className && !element.classes.has(className)) return false;
    if (id && element.attributes.id !== id) return false;
    if (attribute && !(attribute in element.attributes)) return false;
    if (value !== undefined && element.attributes[attribute] !== value) return false;
    if (not && matchesOne(element, not)) return false;
  }
  return true;
}

class Events {
  listeners = [];
  addEventListener(type, listener) { this.listeners.push([type, listener]); }
  // Returns the promises of the listeners
  fire(type, event = {}) {
    return this.listeners.filter(([t]) => t === type).map(([, listener]) => listener({type, preventDefault() {}, ...event}));
  }
}

export class Element extends Events {
  constructor(tag, attributes = {}, text = '') {
    super();
    Object.assign(this, {tag, attributes: {...attributes}, textContent: text, parent: null, children: []});
    this.classes = new Set((attributes.class || '').split(/\s+/).filter(Boolean));
    this.dataset = {};
    for (const [name, value] of Object.entries(attributes)) {
      if (name.startsWith('data-')) this.dataset[camel(name.slice(5))] = value;
    }
    this.hidden = 'hidden' in attributes;
    this.disabled = 'disabled' in attributes;
    this.value = attributes.value || '';
    this.style = {setProperty() {}};
    this.classList = {
      contains: (name) => this.classes.has(name),
      remove: (...names) => names.forEach((name) => this.classes.delete(name)),
      toggle: (name, on = !this.classes.has(name)) => (on ? this.classes.add(name) : this.classes.delete(name)),
    };
  }
  setAttribute(name, value) { this.attributes[name] = String(value); }
  getAttribute(name) { return this.attributes[name] ?? null; }
  removeAttribute(name) { delete this.attributes[name]; }
  matches(selector) { return matches(this, selector); }
  closest(selector) {
    let element = this;
    while (element && !matches(element, selector)) element = element.parent;
    return element;
  }
  * all() { for (const child of this.children) { yield child; yield* child.all(); } }
  querySelectorAll(selector) { return [...this.all()].filter((element) => matches(element, selector)); }
  querySelector(selector) { return this.querySelectorAll(selector)[0] ?? null; }
  appendChild(child) { child.remove(); child.parent = this; this.children.push(child); return child; }
  remove() {
    if (this.parent) this.parent.children = this.parent.children.filter((child) => child !== this);
    this.parent = null;
  }
  before(element) { element.parent = this.parent; this.parent.children.splice(this.parent.children.indexOf(this), 0, element); }
  replaceWith(element) { this.before(element); this.remove(); }
  getBoundingClientRect() { return {left: 0, right: 100, top: 0, bottom: 100, width: 100, height: 100}; }
}

// The page with its scripts not run yet. run(code) runs one as the browser does; more is put among the global names
export function openPage(elements, address, more = {}) {
  const root = new Element('root');
  const made = elements.map(({tag, attributes, text}) => new Element(tag, attributes, text));
  made.forEach((element, i) => (elements[i].parent === null ? root : made[elements[i].parent]).appendChild(element));
  const document = Object.assign(new Events(), {
    body: root.querySelector('body'),
    documentElement: root.querySelector('html'),
    getElementById: (id) => root.querySelector(`#${id}`),
    querySelector: (selector) => root.querySelector(selector),
    querySelectorAll: (selector) => root.querySelectorAll(selector),
    createElement: (tag) => new Element(tag),
  });
  const window = new Events();
  let url = new URL(address);
  const location = {
    get href() { return url.href; },
    get origin() { return url.origin; },
    get pathname() { return url.pathname; },
    get search() { return url.search; },
    get hash() { return url.hash; },
    set hash(hash) { url = new URL(hash.startsWith('#') ? hash : `#${hash}`, url); window.fire('hashchange'); },
  };
  const history = {replaceState(state, title, next) { url = new URL(next, url); }};
  const context = vm.createContext(Object.assign(window, {
    window, document, location, history, console, URLSearchParams, Blob, performance, innerHeight: 1000,
    // Nothing waits: the scripts use timers only to put work off
    setTimeout: () => 1, clearTimeout() {}, setInterval: () => 1, clearInterval() {}, ...more,
  }));
  return {window, document, location, run: (code) => vm.runInContext(code, context)};
}

// Lets the promises that are ready run
export const settle = () => new Promise((resolve) => { setImmediate(resolve); });
