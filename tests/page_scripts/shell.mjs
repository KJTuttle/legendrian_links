// The page around the browser version (browser/index.html), with a worker that answers when the test says so.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {Element, openPage, settle} from './dom.mjs';

const {elements, scripts} = JSON.parse(readFileSync(0, 'utf8'));

async function start() {
  const workers = [];
  const files = [];
  class Worker {
    asked = [];
    constructor() { workers.push(this); }
    postMessage(request) { this.asked.push(request); }
    terminate() { this.asked = []; }
    // The worker answers in the order it was asked
    async answer() {
      const {id, url} = this.asked.shift();
      const file = url.startsWith('/export.');
      this.onmessage({data: {id, status: 200, type: 'text', filename: file ? url : '', text: `page of ${url}`, seconds: 1}});
      await settle();
    }
  }
  Element.prototype.click = function click() {
    if (this.download) files.push(this.download);
    else this.fire('click');
  };
  const page = openPage(elements, 'http://localhost/site/#/?link=A', {
    Worker, URL: Object.assign(class extends URL {}, {createObjectURL: () => 'blob:', revokeObjectURL() {}}),
  });
  page.run(scripts.at(-1));
  workers.at(-1).onmessage({data: {ready: true}});
  await workers.at(-1).answer();
  const shows = (link) => {
    assert.equal(page.document.querySelector('iframe').srcdoc, `page of /?link=${link}`);
    assert.equal(page.location.hash, `#/?link=${link}`);
  };
  shows('A');
  return {...page, workers, files, shows, stop: page.document.getElementById('stop'), open: page.window.shell.open};
}

// A page asked for before an export still shows
let page = await start();
page.open('/?link=B');
page.open('/export.csv?link=A');
assert.equal(page.stop.disabled, false);
await page.workers[0].answer();
page.shows('B');
assert.equal(page.stop.disabled, true);
await page.workers[0].answer();
page.shows('B');
assert.deepEqual(page.files, ['/export.csv?link=A']);

// So does one asked for after it
page = await start();
page.open('/export.csv?link=A');
page.open('/?link=B');
await page.workers[0].answer();
await page.workers[0].answer();
page.shows('B');
assert.deepEqual(page.files, ['/export.csv?link=A']);

// Two exports in a row are both saved
page = await start();
page.open('/export.csv?link=A');
page.open('/export.json?link=A');
await page.workers[0].answer();
await page.workers[0].answer();
page.shows('A');
assert.deepEqual(page.files, ['/export.csv?link=A', '/export.json?link=A']);

// Of two pages the one asked for last shows
page = await start();
page.open('/?link=B');
page.open('/?link=C');
await page.workers[0].answer();
assert.equal(page.document.querySelector('iframe').srcdoc, 'page of /?link=A');
await page.workers[0].answer();
page.shows('C');

// Stop ends the worker and goes back to the page that shows
page = await start();
page.open('/?link=B');
page.stop.click();
assert.equal(page.workers.length, 2);
page.shows('A');
