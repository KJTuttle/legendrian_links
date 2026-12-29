"""Builds the browser version of the web app: a static site that runs the app in the visitor's browser with Pyodide,
with no server. From the root of the project:

    $ python3.14 browser/build.py _site
    $ python3 -m http.server --directory _site

It needs the Python version Pyodide has (3.14), since it compiles the packages so that they load faster, and nothing
installed. The site holds index.html and worker.js, Pyodide itself, licenses.txt, one bundle with this package and the
packages it needs, and the live pages of docs/in_action.md. Every download has a fixed version and is checked against a
fixed SHA hash.

.github/workflows/browser.yml runs this and publishes the site with GitHub Pages."""
from __future__ import annotations

import argparse
import base64
import compileall
import hashlib
import io
import json
import py_compile
import shutil
import sys
import tarfile
import tempfile
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

PYODIDE_VERSION = '314.0.8'
PYODIDE_SHA512 = '74Wq1kXOC+CCEzAfxuRAO701nAcCMLjf8NrwvWpu8S41dVMXwXmLQ05dYB+F4e46AdnGo0oq7YHSVUpHsoarLQ=='
PYODIDE_CORE_URL = f'https://registry.npmjs.org/pyodide/-/pyodide-{PYODIDE_VERSION}.tgz'
PYODIDE_FILES = ('pyodide.mjs', 'pyodide.asm.mjs', 'pyodide.asm.wasm', 'python_stdlib.zip', 'pyodide-lock.json')

# Packages from Pyodide's own distribution. Its lock file, which PYODIDE_SHA512 covers, has their versions and hashes.
PYODIDE_PACKAGES = ('numpy', 'sympy', 'mpmath', 'jinja2', 'markupsafe', 'click')
PYODIDE_PACKAGES_URL = f'https://cdn.jsdelivr.net/pyodide/v{PYODIDE_VERSION}/full/'

# Packages Pyodide does not distribute, from PyPI: file name and SHA-256
PYPI_WHEELS = {
    'flask-3.1.3-py3-none-any.whl': 'f4bcbefc124291925f1a26446da31a5178f9483862233b23c0c96a20701f670c',
    'werkzeug-3.1.9-py3-none-any.whl': '6392e50c78460ba618e5b21f08a71f59c99ce99cdc6cf6e3dd7e6ccca8754fab',
    'itsdangerous-2.2.0-py3-none-any.whl': 'c6242fc49e35958c8b15141343aa660db5fc54d4f13a1db01a3f5891b98700ef',
    'blinker-1.9.0-py3-none-any.whl': 'ba0efaa9080b619ff2f3459d1d500c57bddea4a6b424b60a91141db6fd2f08bc',
}

# Left out of the bundle to keep the download small: tests, and what only C or Fortran compilers and type checkers read
SKIPPED_FOLDERS = {'tests', 'benchmarks', 'f2py', '__pycache__'}
SKIPPED_SUFFIXES = {'.pyi', '.pxd', '.pyx', '.c', '.h', '.a'}

OTHER_LICENSES = """\
Pyodide: Mozilla Public License 2.0, https://www.mozilla.org/MPL/2.0/. Source: https://github.com/pyodide/pyodide
Python: Python Software Foundation License, https://docs.python.org/3/license.html"""


def download(url: str) -> bytes:
    """The contents of url."""
    print(f'Downloading {url}')
    with urllib.request.urlopen(url, timeout=120) as response:
        return response.read()


def check_hash(name: str, found: str, expected: str) -> None:
    """Stop the build if a download is not the file it should be."""
    if found != expected:
        raise SystemExit(f'{name} has hash {found}, not {expected}')


def pypi_url(wheel: str) -> str:
    """Where PyPI keeps a pure Python wheel, by its file name."""
    project = wheel.split('-')[0]
    return f'https://files.pythonhosted.org/packages/py3/{project[0]}/{project}/{wheel}'


def fetch_pyodide(folder: Path) -> dict[str, dict[str, str]]:
    """Put Pyodide's core files in folder. Returns the packages of its lock file."""
    data = download(PYODIDE_CORE_URL)
    check_hash('pyodide', base64.b64encode(hashlib.sha512(data).digest()).decode(), PYODIDE_SHA512)
    folder.mkdir(parents=True)
    with tarfile.open(fileobj=io.BytesIO(data)) as archive:
        for name in PYODIDE_FILES:
            member = archive.extractfile(f'package/{name}')
            if member is None:
                raise SystemExit(f'{name} is not in the pyodide package')
            (folder / name).write_bytes(member.read())
    lock = json.loads((folder / 'pyodide-lock.json').read_text())
    python = '.'.join(lock['info']['python'].split('.')[:2])
    if python != f'{sys.version_info.major}.{sys.version_info.minor}':
        raise SystemExit(f'Pyodide {PYODIDE_VERSION} runs Python {python}, so build with Python {python}')
    return lock['packages']


def fetch_packages(packages: dict[str, dict[str, str]], folder: Path) -> None:
    """Download the wheels, check them and unpack them into folder. packages: from fetch_pyodide."""
    wheels = [(PYODIDE_PACKAGES_URL + packages[name]['file_name'], packages[name]['sha256'])
              for name in PYODIDE_PACKAGES]
    wheels += [(pypi_url(name), sha256) for name, sha256 in PYPI_WHEELS.items()]
    for url, sha256 in wheels:
        data = download(url)
        check_hash(url, hashlib.sha256(data).hexdigest(), sha256)
        with zipfile.ZipFile(io.BytesIO(data)) as wheel:
            wheel.extractall(folder)


def collect_licenses(folder: Path) -> str:
    """The licenses of this project and of everything the site ships, as one text."""
    parts = [f"Legendrian links\n\n{(ROOT / 'LICENSE').read_text()}", OTHER_LICENSES]
    for info in sorted(folder.glob('*.dist-info')):
        texts = [path.read_text(errors='replace') for path in sorted(info.rglob('*'))
                 if path.is_file() and path.name.upper().startswith(('LICENSE', 'LICENCE', 'COPYING', 'NOTICE'))]
        if not texts:
            raise SystemExit(f'No license file in {info.name}')
        parts.append('\n\n'.join([info.name.removesuffix('.dist-info'), *texts]))
    return f"\n\n{'=' * 80}\n\n".join(parts)


def bundle_packages(folder: Path) -> bytes:
    """A zip of the packages in folder, compiled. Only this project keeps its source, which the web app reads to tell
    versions of the code apart."""
    # Unchecked: Python loads the compiled file without looking for the source
    compileall.compile_dir(folder, quiet=1, legacy=True, stripdir=folder,
                           invalidation_mode=py_compile.PycInvalidationMode.UNCHECKED_HASH)
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, 'w', zipfile.ZIP_DEFLATED, compresslevel=9) as bundle:
        for path in sorted(folder.rglob('*')):
            name = path.relative_to(folder)
            if (path.is_dir() or path.suffix in SKIPPED_SUFFIXES or SKIPPED_FOLDERS.intersection(name.parts)
                    or (path.suffix == '.py' and name.parts[0] != 'legendrian_links')):
                continue
            # A fixed date, so the same files always give the same bundle
            info = zipfile.ZipInfo(name.as_posix(), (1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            bundle.writestr(info, path.read_bytes())
    return buffer.getvalue()


def build(site: Path) -> None:
    """Build the whole site in the folder site, which must not exist yet."""
    packages = fetch_pyodide(site / 'pyodide')
    for name in ('index.html', 'worker.js', 'start.py'):
        shutil.copy(HERE / name, site)
    # The live pages of docs/in_action.md
    shutil.copytree(ROOT / 'docs' / 'in_action', site / 'in_action', ignore=shutil.ignore_patterns('*.png'))
    with tempfile.TemporaryDirectory() as temporary:
        folder = Path(temporary)
        fetch_packages(packages, folder)
        (site / 'licenses.txt').write_text(collect_licenses(folder))
        # The screenshots are for the documentation
        shutil.copytree(ROOT / 'src' / 'legendrian_links', folder / 'legendrian_links',
                        ignore=shutil.ignore_patterns('__pycache__', '*.png'))
        for name in ('app_bridge.py', 'bridge.js'):
            shutil.copy(HERE / name, folder)
        data = bundle_packages(folder)
    name = f'bundle-{hashlib.sha256(data).hexdigest()[:12]}.zip'
    (site / name).write_bytes(data)
    (site / 'build.json').write_text(json.dumps({'bundle': name, 'bytes': len(data)}))
    total = sum(path.stat().st_size for path in site.rglob('*') if path.is_file())
    print(f'Built {site}: {total / 1e6:.1f} MB, of which the bundle is {len(data) / 1e6:.1f} MB')


def main() -> None:
    parser = argparse.ArgumentParser(description='Build the browser version of the web app.')
    parser.add_argument('site', type=Path, help='the folder to build, which must not exist yet')
    site = parser.parse_args().site
    if site.exists():
        parser.error(f'{site} exists already')
    build(site)


if __name__ == '__main__':
    main()
