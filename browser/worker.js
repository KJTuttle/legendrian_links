// Runs the Legendrian links web app in Pyodide (Python in the browser), in a web worker so the page stays responsive.
//   in:  {id, url}                              a URL of the app, such as /?link=m3_1
//   out: {id, status, type, filename, text, seconds}   the app's answer
//        {progress, part}                       while loading
//        {ready: seconds}                       once Python has started
//        {failed: message}                      Python could not start, or stopped for good
import {loadPyodide} from './pyodide/pyodide.mjs';

const HERE = new URL('.', import.meta.url).href;

async function get(name, options) {
  const response = await fetch(HERE + name, options);
  if (!response.ok) throw new Error(`${name} did not load (HTTP ${response.status})`);
  return response;
}

async function downloadBundle() {
  // build.json is asked for afresh, and the bundle's name changes with its contents, so an old copy is never used
  const {bundle, bytes} = await (await get('build.json', {cache: 'no-cache'})).json();
  const reader = (await get(bundle)).body.getReader();
  const chunks = [];
  let received = 0;
  for (;;) {
    const {done, value} = await reader.read();
    if (done) return new Blob(chunks).arrayBuffer();
    chunks.push(value);
    received += value.length;
    postMessage({progress: `Downloading: ${(received / 1e6).toFixed(1)} of ${(bytes / 1e6).toFixed(1)} MB`,
                 part: received / bytes});
  }
}

async function start() {
  const began = performance.now();
  const [python, bundle] = await Promise.all([loadPyodide({indexURL: HERE + 'pyodide/'}), downloadBundle()]);
  postMessage({progress: 'Starting Python', part: 1});
  python.unpackArchive(bundle, 'zip', {extractDir: '/app'});
  python.runPython(await (await get('start.py', {cache: 'no-cache'})).text());
  postMessage({ready: (performance.now() - began) / 1000});
  return python.globals.get('handle');
}

const handler = start();
handler.catch((error) => postMessage({failed: String(error.message || error)}));

onmessage = async ({data: {id, url}}) => {
  const handle = await handler;
  const began = performance.now();
  try {
    const answer = handle(url);
    const [status, type, filename, text] = answer.toJs();
    answer.destroy();
    postMessage({id, status, type, filename, text, seconds: (performance.now() - began) / 1000});
  } catch (error) {
    // The app turns its own errors into pages, so this is Python itself stopping, usually for want of memory
    postMessage({failed: String(error.message || error)});
  }
};
