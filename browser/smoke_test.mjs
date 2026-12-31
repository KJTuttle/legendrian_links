// Checks a built site outside a browser: starts its Pyodide in Node, as worker.js does, and asks the app for pages.
//   $ node browser/smoke_test.mjs _site
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import path from 'node:path';
import {pathToFileURL} from 'node:url';

const site = path.resolve(process.argv[2]);
const read = (name) => readFileSync(path.join(site, name));

const {loadPyodide} = await import(pathToFileURL(path.join(site, 'pyodide', 'pyodide.mjs')));
const python = await loadPyodide({indexURL: path.join(site, 'pyodide') + path.sep});
const {bundle, bytes} = JSON.parse(read('build.json'));
const data = read(bundle);
assert.equal(data.length, bytes);
python.unpackArchive(new Uint8Array(data), 'zip', {extractDir: '/app'});
python.runPython(read('start.py').toString());
const handle = python.globals.get('handle');

function ask(url, wanted = 200) {
  const began = performance.now();
  const [status, type, filename, text] = handle(url).toJs();
  console.log(`${status} ${url} (${((performance.now() - began) / 1000).toFixed(2)} s)`);
  assert.equal(status, wanted, text.slice(0, 2000));
  return {type, filename, text};
}

const trefoil = 'link=m3_1&auto_dgas=lch&rulings=true';
const summary = JSON.parse(ask(`/export.json?${trefoil}`).text);
assert.equal(summary.dgas[0].n_augs, 5);
assert.deepEqual(summary.dgas[0].lin_polys, ['q + 2']);
assert.deepEqual(summary.dgas[0].homotopy_classes, [{polynomial: 'q + 2', n_augs: 5, n_classes: 5}]);
assert.equal(summary.rulings.find((row) => row.rho === 0).polynomial, '2 + z^2');
assert.deepEqual(summary.transverse_pushoff, {
  as_drawn: {self_linking: 1, n_strands: 3, word: [1, 2, 1, 2]}, reversed: {self_linking: 1, n_strands: 2, word: [1, 1, 1]}, reason: null});

const page = ask(`/?${trefoil}`);
assert.equal(page.type, 'text/html');
assert.ok(page.text.includes('class="class-counts'));
assert.ok(page.text.includes('window.parent.shell'));
assert.ok(page.text.includes('data-copy-address="/?link=m3_1'));
assert.ok(ask('/').text.includes('m10_132_nv'));
ask('/?link=m3_1&surgery_ch=true&surgery_max_weight=6&sh=true&sh_max_weight=5');
ask('/?n_strands=4&crossings=1,1,1&num_strands_per_handle=2,2&auto_dgas=lch');
// What Stop shows when there is no page to go back to
assert.ok(!ask('/form?link=m10_132_nv&auto_dgas=lch').text.includes('id="diagram"'));
ask('/editor?link=m3_1');
ask('/compare?a=m3_1&b=m10_132_nv');
ask(`/similar?${trefoil}`);
const pair = 'a=m3_1&b=m3_1%26reverse_front%3Dtrue';
const moves = ask(`/moves?${pair}`);
assert.ok(moves.text.includes('<b>These are the same Legendrian knot</b>'));
assert.ok(moves.text.includes('window.parent.shell'));
const steps = ask(`/steps?${pair}`);
assert.deepEqual([steps.type, steps.filename], ['text/html', '']);
assert.ok(steps.text.startsWith('<!DOCTYPE html>') && !steps.text.includes('window.parent.shell'));
const saved = ask(`/export.steps?${pair}`);
assert.ok(saved.filename.endsWith('.html'));
assert.equal(saved.text, steps.text);
// Two links, whose moves end after component 0 of the second one is reversed
const links = 'a=n_strands%3D4%26crossings%3D1,1&b=n_strands%3D6%26crossings%3D1,0,3,2,3,2,1';
const linkMoves = ask(`/moves?${links}`);
assert.ok(linkMoves.text.includes('<b>These are the same Legendrian link</b> after component 0 of the second one'));
const linkSteps = ask(`/steps?${links}`);
assert.deepEqual([linkSteps.type, linkSteps.filename], ['text/html', '']);
assert.ok(linkSteps.text.startsWith('<!DOCTYPE html>') && !linkSteps.text.includes('window.parent.shell'));
// This lists augmentations with NumPy, whose index type has 32 bits here
assert.ok(ask('/moves?a=L6a1_1&b=L6a1_2').text.includes('their linearized polynomials over Z/2 differ'));
for (const [kind, query] of [['rulings', 'link=m3_1&rulings=true&ruling_rho=0'], ['linearized', 'link=m3_1&coeff_mod=3']]) {
  const shown = ask(`/${kind}?${query}`);
  assert.deepEqual([shown.type, shown.filename], ['text/html', '']);
  assert.ok(shown.text.startsWith('<!DOCTYPE html>') && !shown.text.includes('window.parent.shell'));
  const file = ask(`/export.${kind}?${query}`);
  assert.ok(file.filename.endsWith('.html'));
  assert.equal(file.text, shown.text);
}
assert.ok(ask('/linearized?link=m3_1&coeff_mod=0', 400).text.includes('window.parent.shell'));
// The test of a pushoff is a page of the app, and only the steps behind a "yes" are a complete page
const stabilized = 'n_strands=4&crossings=0,1&orientation_flips=true';
assert.ok(ask('/stabilization?link=m3_1').text.includes('<b>No.</b>'));
const answer = ask(`/stabilization?${stabilized}`);
assert.ok(answer.text.includes('<b>Yes.</b>') && answer.text.includes('window.parent.shell'));
const stabilization = ask(`/stabilization_steps?${stabilized}`);
assert.deepEqual([stabilization.type, stabilization.filename], ['text/html', '']);
assert.ok(stabilization.text.startsWith('<!DOCTYPE html>') && !stabilization.text.includes('window.parent.shell'));
const stabilizationFile = ask(`/export.stabilization_steps?${stabilized}`);
assert.ok(stabilizationFile.filename.endsWith('.html'));
assert.equal(stabilizationFile.text, stabilization.text);
assert.ok(ask('/stabilization?link=m3_1&n_copy=2', 400).text.includes('window.parent.shell'));
// The comparison of two pushoffs is a page of the app, and only the steps behind its answer are a complete page
const pushoffs = 'a=m3_1&b=n_strands%3D4%26crossings%3D0,1,1,1';
assert.ok(ask(`/compare?${pushoffs}`).text.includes('href="/transverse?a=m3_1&amp;b='));
const comparison = ask(`/transverse?${pushoffs}`);
assert.ok(comparison.text.includes('<b>Same.</b>') && comparison.text.includes('window.parent.shell'));
assert.ok(ask(`/transverse?${pushoffs}%26orientation_flips%3Dtrue`).text.includes('<b>Different.</b>'));
const comparisonSteps = ask(`/transverse_steps?${pushoffs}`);
assert.deepEqual([comparisonSteps.type, comparisonSteps.filename], ['text/html', '']);
assert.ok(comparisonSteps.text.startsWith('<!DOCTYPE html>') && !comparisonSteps.text.includes('window.parent.shell'));
const comparisonFile = ask(`/export.transverse_steps?${pushoffs}`);
assert.ok(comparisonFile.filename.endsWith('.html'));
assert.equal(comparisonFile.text, comparisonSteps.text);
assert.ok(ask('/transverse?a=m3_1&b=m3_1%26n_copy%3D2', 400).text.includes('window.parent.shell'));
assert.equal(ask('/draw.svg?link=m3_1').type, 'image/svg+xml');
assert.ok(ask(`/export.tex?${trefoil}`).filename.endsWith('.tex'));
ask('/api/search?q=m3');
assert.ok(ask('/?link=Hopf+link').text.includes('L2a1_1</h1>'));
assert.ok(ask('/?link=3_1', 400).text.includes('the mirror of'));
ask('/?link=not-a-link', 400);
console.log('All pages answered as expected');
