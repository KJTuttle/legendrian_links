// Put into every page of the web app by app_bridge.py: sends the page's links, forms, searches and drawings to the
// Python that runs in the page around it (index.html), since there is no server to answer them.
'use strict';
(() => {
  const shell = window.parent.shell;
  window.openInApp = shell.open;
  window.addressInApp = shell.address;

  // The plat editor writes its plat into the address
  history.replaceState = (state, title, url) => shell.setAddress(url);

  const serverFetch = window.fetch;
  window.fetch = async (url, options) => {
    if (!String(url).startsWith('/')) return serverFetch(url, options);
    const answer = await shell.ask(String(url));
    return new Response(answer.text, {status: answer.status, headers: {'Content-Type': answer.type}});
  };

  async function draw(image, url) {
    const answer = await shell.ask(url);
    if (answer.status === 200) image.setAttribute('src', 'data:image/svg+xml,' + encodeURIComponent(answer.text));
  }
  const src = Object.getOwnPropertyDescriptor(HTMLImageElement.prototype, 'src');
  Object.defineProperty(HTMLImageElement.prototype, 'src', {
    get: src.get,
    set(url) { if (String(url).startsWith('/')) draw(this, url); else src.set.call(this, url); },
  });
  document.addEventListener('DOMContentLoaded', () => {
    for (const image of document.querySelectorAll('img[data-draw]')) draw(image, image.dataset.draw);
  });

  document.addEventListener('click', (event) => {
    const link = event.target.closest('a[href]');
    const href = link && link.getAttribute('href');
    if (!href || event.defaultPrevented) return;
    if (href.startsWith('/')) {
      event.preventDefault();
      shell.open(href);
    } else if (href.startsWith('#')) {
      event.preventDefault();
      const target = document.getElementById(href.slice(1));
      if (target) target.scrollIntoView({behavior: 'smooth'});
    } else {
      link.target = '_blank';
    }
  });

  // On window, so the page's own submit handlers, which leave out empty fields, run first
  window.addEventListener('submit', (event) => {
    event.preventDefault();
    const fields = new URLSearchParams(new FormData(event.target));
    shell.open(`${event.target.getAttribute('action')}?${fields}`);
  });
})();
