// A page that waits for a search between two knots: it asks how far the search is. It loads again when the search is
// done, and not after a Stop.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {openPage, settle} from './dom.mjs';

const {elements, script, progress, stopped} = JSON.parse(readFileSync(0, 'utf8'));

async function wait(answers) {
  const asked = [];
  let loads = 0;
  const page = openPage(elements, 'http://localhost/moves', {
    setTimeout: (then) => { setImmediate(then); return 1; },
    fetch: async (url) => { asked.push(url); return {json: async () => answers[asked.length - 1]}; },
  });
  page.location.reload = () => { loads += 1; };
  page.run(script);
  for (let i = 0; i < 20; i += 1) await settle();
  assert.deepEqual(asked, answers.map(() => progress));
  const status = page.document.querySelector('[data-progress]');
  return {loads, text: status.textContent, button: page.document.querySelector('form.computing button')};
}

const running = {computing: true, stopped: false, message: 'Still running'};
assert.deepEqual(await wait([running, running, {computing: false, stopped: true}]),
                 {loads: 0, text: stopped, button: null});
const done = await wait([running, {computing: false, stopped: false}]);
assert.equal(done.loads, 1);
