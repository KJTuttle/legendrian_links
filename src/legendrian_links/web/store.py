"""Saved results of the web app, in an SQLite file: each finished computation is kept with its page, a JSON summary
of its invariants, a label such as 'm3_1 · LCH mod 3 · rulings' and the URL that asks for it. The page shows a saved
result at once, the link search lists saved results first, and the compare and same-invariants pages read the
summaries.

Results are keyed by request_key, which includes a fingerprint of the code (see code_fingerprint), so a result saved
by other code is never shown. Past max_bytes the least recently used results are removed.

The answers of the search for moves between two knots or links (moves.py) and of the comparison of two transverse
pushoffs (pushoff_pairs.py), and the pages and answers about one plat (plat_pages.py), are in a table of their own, so
no list or count of results has them. They share the size limit with the results.

The file is LEGENDRIAN_WEB_STORE (default results.sqlite3 in the user's cache folder; 'off' keeps nothing), and its
size limit LEGENDRIAN_WEB_STORE_MB (default 500)."""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import sqlite3
import threading
import time
from collections.abc import Callable, Iterator
from contextlib import contextmanager, suppress
from dataclasses import dataclass
from functools import wraps
from pathlib import Path
from typing import Any

from legendrian_links import utils

LOG = utils.get_logger(__name__)

STORE_ENV = 'LEGENDRIAN_WEB_STORE'
STORE_MB_ENV = 'LEGENDRIAN_WEB_STORE_MB'
DEFAULT_STORE_MB = 500
STORE_OFF_WORDS = ('off', 'none', 'false', '0')
# The tables that share the size limit
TABLES = ('results', 'pairs')

SCHEMA = """
CREATE TABLE IF NOT EXISTS results (
    key TEXT PRIMARY KEY,
    label TEXT NOT NULL,
    query TEXT NOT NULL,
    html BLOB NOT NULL,
    data BLOB NOT NULL,
    classical TEXT NOT NULL,
    search_text TEXT NOT NULL,
    seconds REAL NOT NULL,
    created REAL NOT NULL,
    last_used REAL NOT NULL,
    size INTEGER NOT NULL,
    code TEXT NOT NULL DEFAULT ''
);
CREATE INDEX IF NOT EXISTS results_classical ON results (classical);
CREATE INDEX IF NOT EXISTS results_last_used ON results (last_used);
CREATE TABLE IF NOT EXISTS pairs (
    key TEXT PRIMARY KEY,
    data BLOB NOT NULL,
    page BLOB NOT NULL,
    seconds REAL NOT NULL,
    created REAL NOT NULL,
    last_used REAL NOT NULL,
    size INTEGER NOT NULL
);
"""


PACKAGE_ROOT = Path(__file__).resolve().parent.parent
# The files besides the code and the templates of the web app that the pages of move_steps.py, ruling_pages.py and
# linearized_pages.py are made of
PAGE_FILES = ('data/linearized.html', 'data/move_steps.html', 'data/plat_drawing.js', 'data/rulings.html')


def code_fingerprint(root: Path = PACKAGE_ROOT) -> str:
    """A hash of the package's Python files, the web app's templates and PAGE_FILES: it changes whenever the code that
    computes or draws a page changes. root is the folder of the package."""
    digest = hashlib.sha256()
    for path in sorted([*root.rglob('*.py'), *(root / 'web' / 'static').glob('*.html'),
                        *(root / name for name in PAGE_FILES)]):
        digest.update(str(path.relative_to(root)).encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()[:16]


def default_store_path() -> Path | None:
    """The store file from LEGENDRIAN_WEB_STORE, or results.sqlite3 in the cache folder; None when it is 'off'."""
    text = os.environ.get(STORE_ENV, '').strip()
    if text.lower() in STORE_OFF_WORDS:
        return None
    if text:
        path = Path(text).expanduser()
        return path / 'results.sqlite3' if path.is_dir() or not path.suffix else path
    cache = Path(os.environ.get('XDG_CACHE_HOME') or Path.home() / '.cache')
    return cache / 'legendrian_links' / 'results.sqlite3'


def default_store_bytes() -> int:
    """The store's size limit from LEGENDRIAN_WEB_STORE_MB, in bytes."""
    text = os.environ.get(STORE_MB_ENV, '').strip()
    try:
        return int(float(text) * 1024 * 1024) if text else DEFAULT_STORE_MB * 1024 * 1024
    except ValueError:
        LOG.warning(f"{STORE_MB_ENV}={text!r} is not a number; using {DEFAULT_STORE_MB} MB")
        return DEFAULT_STORE_MB * 1024 * 1024


@dataclass
class SavedResult:
    """One saved computation. html and data are filled in only by ResultStore.get."""
    key: str
    label: str
    query: str
    seconds: float
    created: float
    size: int
    html: str = ''
    data: dict[str, Any] | None = None


@dataclass
class SavedPair:
    """One saved answer about two knots or links: data as app.py saves it, and the page of steps, or '' if there is
    none. Or one saved page about a plat (plat_pages.py), with empty data, or the answer of the test of its pushoff as
    data, with the page of its steps or ''."""
    data: dict[str, Any]
    page: str
    seconds: float
    created: float


def _pack(text: str) -> bytes:
    return gzip.compress(text.encode(), compresslevel=6)


def _unpack(blob: bytes) -> str:
    return gzip.decompress(blob).decode()


def _nothing_saved_on_error[**P, T](nothing: Callable[[], Any]) -> Callable[[Callable[P, T]], Callable[P, T]]:
    """For a method of ResultStore: when SQLite cannot use the file (full disk, removed or read-only folder, damaged
    file), log it and return nothing(), as if no result were saved. The page then computes the result."""
    def decorate(method: Callable[P, T]) -> Callable[P, T]:
        @wraps(method)
        def call(*args: P.args, **kwargs: P.kwargs) -> T:
            try:
                return method(*args, **kwargs)
            except sqlite3.Error as e:
                LOG.warning(f"The file with the saved results cannot be used ({e})")
                return nothing()  # type: ignore[no-any-return]
        return call
    return decorate


class ResultStore:
    """Saved results in an SQLite file at path; with path None nothing is kept (every lookup misses). Safe to use
    from several threads and processes: each call opens its own connection. When the file cannot be used, calls
    behave as if nothing were saved."""

    def __init__(self, path: str | Path | None, max_bytes: int = DEFAULT_STORE_MB * 1024 * 1024) -> None:
        self.path = Path(path) if path is not None else None
        self.max_bytes = max_bytes
        self._lock = threading.Lock()
        if self.path is not None:
            try:
                self.path.parent.mkdir(parents=True, exist_ok=True)
                with self._connect() as db:
                    db.executescript(SCHEMA)
                    columns = {row[1] for row in db.execute('PRAGMA table_info(results)')}
                    if 'code' not in columns:
                        # A store made before results recorded the code that computed them
                        db.execute("ALTER TABLE results ADD COLUMN code TEXT NOT NULL DEFAULT ''")
            except (OSError, sqlite3.Error) as e:
                LOG.warning(f"Cannot use {self.path} for saved results ({e}); results will not be saved")
                self.path = None

    @property
    def enabled(self) -> bool:
        """Whether results are saved."""
        return self.path is not None

    @contextmanager
    def _connect(self) -> Iterator[sqlite3.Connection]:
        assert self.path is not None
        db = sqlite3.connect(self.path, timeout=30)
        try:
            db.execute('PRAGMA journal_mode=WAL')
            with db:
                yield db
        finally:
            db.close()

    @_nothing_saved_on_error(lambda: None)
    def put(self, key: str, label: str, query: str, html: str, data: dict[str, Any], classical: str,
            search_text: str, seconds: float, code: str = '') -> None:
        """Save a result, replacing any under the same key, then remove the oldest results past max_bytes. code is
        the fingerprint of the code that computed it, so lists can leave out results of other code."""
        if self.path is None:
            return
        html_blob, data_blob = _pack(html), _pack(json.dumps(data))
        size = len(html_blob) + len(data_blob)
        now = time.time()
        with self._lock, self._connect() as db:
            db.execute(
                'INSERT OR REPLACE INTO results (key, label, query, html, data, classical, search_text, seconds, '
                'created, last_used, size, code) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)',
                (key, label, query, html_blob, data_blob, classical, search_text.lower(), seconds, now, now, size,
                 code))
            self._evict(db)

    def _evict(self, db: sqlite3.Connection) -> None:
        """Remove the least recently used entries of both tables until the total size is at most max_bytes."""
        total = sum(db.execute(f'SELECT COALESCE(SUM(size), 0) FROM {table}').fetchone()[0] for table in TABLES)
        if total <= self.max_bytes:
            return
        entries = ' UNION ALL '.join(f"SELECT '{table}', key, size, last_used FROM {table}" for table in TABLES)
        for table, key, size, _ in db.execute(f'{entries} ORDER BY last_used').fetchall():
            if total <= self.max_bytes:
                break
            db.execute(f'DELETE FROM {table} WHERE key = ?', (key,))
            total -= size

    @_nothing_saved_on_error(lambda: None)
    def put_pair(self, key: str, data: dict[str, Any], page: str, seconds: float) -> None:
        """Save an answer about two knots or links, or a page or an answer about a plat, replacing any under the same
        key, then remove the oldest entries past max_bytes."""
        if self.path is None:
            return
        data_blob, page_blob = _pack(json.dumps(data)), _pack(page)
        now = time.time()
        with self._lock, self._connect() as db:
            db.execute(
                'INSERT OR REPLACE INTO pairs (key, data, page, seconds, created, last_used, size) '
                'VALUES (?, ?, ?, ?, ?, ?, ?)',
                (key, data_blob, page_blob, seconds, now, now, len(data_blob) + len(page_blob)))
            self._evict(db)

    @_nothing_saved_on_error(lambda: None)
    def get_pair(self, key: str) -> SavedPair | None:
        """The saved answer about two knots or links, or the saved page or answer about a plat, under key, or None."""
        if self.path is None:
            return None
        with self._connect() as db:
            row = db.execute('SELECT data, page, seconds, created FROM pairs WHERE key = ?', (key,)).fetchone()
            if row is None:
                return None
            # The answer is good even when the disk is full or the file can only be read
            with suppress(sqlite3.OperationalError):
                db.execute('UPDATE pairs SET last_used = ? WHERE key = ?', (time.time(), key))
        return SavedPair(json.loads(_unpack(row[0])), _unpack(row[1]), row[2], row[3])

    @_nothing_saved_on_error(lambda: None)
    def get(self, key: str) -> SavedResult | None:
        """The saved result under key, with its page and data, or None."""
        if self.path is None:
            return None
        with self._connect() as db:
            row = db.execute('SELECT key, label, query, seconds, created, size, html, data FROM results WHERE key = ?',
                             (key,)).fetchone()
            if row is None:
                return None
            # The result is good even when the disk is full or the file can only be read
            with suppress(sqlite3.OperationalError):
                db.execute('UPDATE results SET last_used = ? WHERE key = ?', (time.time(), key))
        result = SavedResult(*row[:6])
        result.html = _unpack(row[6])
        result.data = json.loads(_unpack(row[7]))
        return result

    @_nothing_saved_on_error(list)
    def search(self, words: list[str], limit: int = 20, code: str | None = None) -> list[SavedResult]:
        """Saved results whose label or invariants contain every word (any case), most recently used first; with no
        words, the most recently used. With code, only results that code computed."""
        if self.path is None:
            return []
        conditions = ['instr(search_text, ?) > 0' for _ in words]
        params: list[Any] = [word.lower() for word in words]
        if code is not None:
            conditions.append('code = ?')
            params.append(code)
        where = ' AND '.join(conditions) or '1'
        with self._connect() as db:
            rows = db.execute(
                f'SELECT key, label, query, seconds, created, size FROM results WHERE {where} '
                f'ORDER BY last_used DESC LIMIT ?', [*params, limit]).fetchall()
        return [SavedResult(*row) for row in rows]

    @_nothing_saved_on_error(list)
    def with_classical(self, classical: str, limit: int = 200, code: str | None = None) -> list[SavedResult]:
        """Saved results with the given classical invariants (see compute.classical_invariants), with their data: the
        most recently used ones, at most limit. With code, only results that code computed."""
        if self.path is None:
            return []
        where, params = ('classical = ? AND code = ?', [classical, code]) if code is not None else \
            ('classical = ?', [classical])
        with self._connect() as db:
            rows = db.execute(
                f'SELECT key, label, query, seconds, created, size, data FROM results WHERE {where} '
                f'ORDER BY last_used DESC LIMIT ?', [*params, limit]).fetchall()
        results = []
        for row in rows:
            result = SavedResult(*row[:6])
            result.data = json.loads(_unpack(row[6]))
            results.append(result)
        return results

    @_nothing_saved_on_error(int)
    def count(self, code: str | None = None, classical: str | None = None) -> int:
        """How many results are saved; with code, how many that code computed, and with classical, how many have these
        classical invariants."""
        if self.path is None:
            return 0
        given = {name: value for name, value in (('code', code), ('classical', classical)) if value is not None}
        where = ' AND '.join(f'{name} = ?' for name in given) or '1'
        with self._connect() as db:
            return int(db.execute(f'SELECT COUNT(*) FROM results WHERE {where}', [*given.values()]).fetchone()[0])
