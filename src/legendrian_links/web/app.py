"""The Flask web app: draws a plat diagram from URL arguments (or the form on the page) and shows its LCH and RSFT
invariants, its ruling polynomials, and optionally contact homology or symplectic homology after surgery.

A page is made in steps. arguments.parse_request checks every URL argument and collects them in a LinkRequest, or
raises BadRequest with a message for the user, before anything is computed. If the store holds the result it is shown
at once. Otherwise compute.compute_results runs in the background (jobs.JobRunner), in a child process with a time
and memory limit; the page waits a few seconds for it, and after that shows "still computing" and reloads until the
result is ready. Finished results are saved (store.ResultStore).

Other pages: /form (the form alone), /stop (ends a computation), /api/progress (whether one still runs), /api/search
(the link search of the form), /compare (two links side by side), /moves (looks for moves that show that two knots or
links are the same, see moves.py and link_moves.py), /steps and /export.steps (these moves step by step, as a page and
as a file), /rulings and /export.rulings (the normal rulings on the front, see plat_pages.py), /linearized and
/export.linearized (the linearized homology step by step), /stabilization (whether the transverse pushoff is a
transverse stabilization), /stabilization_steps and /export.stabilization_steps (the moves behind a "yes"), /transverse
(compares the transverse pushoffs of two oriented knots, see pushoff_pairs.py), /transverse_steps and
/export.transverse_steps (the moves behind its answer), /similar (saved results with the same invariants), /editor (draw
a plat by tapping), /draw.svg (the drawing alone) and /export.json, /export.csv, /export.tex.

Settings, from environment variables: LEGENDRIAN_WEB_TIMEOUT (seconds per computation, default 120; 0 computes in the
server process with no limits), LEGENDRIAN_WEB_MEMORY_MB (default 1024; 0 for none), LEGENDRIAN_WEB_JOBS (computations
at once, default 2), LEGENDRIAN_WEB_WAIT (seconds a page waits before it shows "still computing", default 4),
LEGENDRIAN_WEB_STORE and LEGENDRIAN_WEB_STORE_MB (see store.py)."""
from __future__ import annotations

import re
import time
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from functools import lru_cache, partial
from itertools import product
from typing import Any
from urllib.parse import parse_qsl, unquote_plus, urlencode

from flask import Flask, Response, jsonify, make_response, redirect, request
from markupsafe import Markup
from werkzeug.datastructures import MultiDict

from legendrian_links import atlas, utils
from legendrian_links.data import LINKS
from legendrian_links.grid_moves import MAX_SIZE
from legendrian_links.link_equivalence import MAX_COMPONENTS
from legendrian_links.web import export
from legendrian_links.web.arguments import (
    DEFAULT_LINK_KEY,
    DEFAULT_RULING_RHOS,
    HOME_ARGS,
    KNOWN_ARGS,
    MAX_COEFF_MOD,
    MAX_COPY,
    MAX_CROSSINGS,
    MAX_GRID_SIZE,
    MAX_STRANDS,
    RSFT_ALGEBRAS,
    SH_DEFAULT_DEGREES,
    SH_DEFAULT_MAX_WEIGHT,
    SH_HANDLE_MODELS,
    SH_LARGEST_MAX_WEIGHT,
    SURGERY_DEFAULT_DEGREES,
    SURGERY_DEFAULT_MAX_WEIGHT,
    SURGERY_LARGEST_MAX_WEIGHT,
    TRUE_WORDS,
    BadRequest,
    LinkRequest,
    canonical_args,
    counted,
    parse_request,
    request_key,
    request_label,
    text_arg,
)
from legendrian_links.web.compute import (
    ALEXANDER,
    HANDLE_TINTS,
    JINJA_ENV,
    KNOT_COLORS,
    PAGE_MARK,
    TOOLS_MARK,
    Outcome,
    build_plat,
    classical_invariants,
    comparable_invariants,
    comparison_keys,
    compute_results,
    diagram_dependent_values,
    draw_svg,
    is_knot,
    looks_like_polynomial,
    n_one_handles,
    no_pushoff,
    polynomial_key,
    search_text,
    truncated_invariants,
)
from legendrian_links.web.jobs import (
    DEFAULT_JOBS,
    JOBS_ENV,
    TIMEOUT_ENV,
    ComputationCrashed,
    ComputationOutOfMemory,
    ComputationStopped,
    ComputationTimeout,
    Job,
    JobRunner,
    read_memory_mb,
    read_number_env,
    read_timeout,
    run_with_timeout,
)
from legendrian_links.web.link_moves import (
    LinkMovesResult,
    check_link,
    choice_text,
    drawn_plat,
    flips_with,
    link_of,
    link_search_code,
    polynomial_in_t,
    reversed_text,
    without_code,
)
from legendrian_links.web.moves import (
    MovesResult,
    is_flipped,
    pair_key,
    pair_label,
    search_code,
    search_moves,
)
from legendrian_links.web.names import LINK_NAMES, NAMING_NOTE, Found, find_names, has_words
from legendrian_links.web.plat_pages import (
    N_STABILIZATION_NUMBERS,
    PYTHON_LIMITS,
    PageKind,
    PageOutcome,
    PageRequest,
    knot_label,
    make_page,
    orientation_text,
    page_filename,
    page_key,
    page_kind,
    page_name,
    page_plat,
    page_request,
    page_title,
)
from legendrian_links.web.pushoff_pairs import (
    N_COMPARISON_NUMBERS,
    PushoffComparison,
    PushoffSide,
    compare_pushoffs,
    pushoff_pair_key,
    pushoff_pair_name,
    pushoff_side,
    side_page,
    steps_filename,
)
from legendrian_links.web.store import (
    ResultStore,
    SavedPair,
    SavedResult,
    code_fingerprint,
    default_store_bytes,
    default_store_path,
)

LOG = utils.get_logger(__name__)

# Names the tests and older code import from here
__all__ = ['APP', 'DEFAULT_LINK_KEY', 'MAX_COEFF_MOD', 'MAX_COPY', 'MAX_CROSSINGS', 'MAX_STRANDS', 'BadRequest',
           'ComputationCrashed', 'ComputationOutOfMemory', 'ComputationTimeout', 'LinkRequest', 'atlas',
           'compute_results', 'parse_request', 'run_with_timeout']

WAIT_ENV = 'LEGENDRIAN_WEB_WAIT'
DEFAULT_WAIT = 4.0
# A page that waits for a computation asks for it, or without JavaScript reloads itself, after this many seconds
REFRESH_SECONDS = 2
# After the Stop button, here as in the browser version (browser/index.html)
STOPPED_NOTE = 'Stopped. Choose another link or fewer invariants.'
# Results listed by a search
SEARCH_LIMIT = 12
# Words of a search that are used
MAX_SEARCH_WORDS = 8

INDEX_TEMPLATE = JINJA_ENV.get_template('index.html')
COMPARE_TEMPLATE = JINJA_ENV.get_template('compare.html')
MOVES_TEMPLATE = JINJA_ENV.get_template('moves.html')
SIMILAR_TEMPLATE = JINJA_ENV.get_template('similar.html')
PLAT_PAGE_TEMPLATE = JINJA_ENV.get_template('plat_page.html')
STABILIZATION_TEMPLATE = JINJA_ENV.get_template('stabilization.html')
TRANSVERSE_TEMPLATE = JINJA_ENV.get_template('transverse.html')
EDITOR_TEMPLATE = JINJA_ENV.get_template('editor.html')

APP = Flask(__name__)
APP.config.update(
    COMPUTE_TIMEOUT=read_timeout(),
    COMPUTE_MEMORY_MB=read_memory_mb(),
    COMPUTE_WAIT=read_number_env(WAIT_ENV, DEFAULT_WAIT),
    STORE=ResultStore(default_store_path(), default_store_bytes()),
    JOBS=JobRunner(int(read_number_env(JOBS_ENV, DEFAULT_JOBS))),
    CODE_FINGERPRINT=code_fingerprint(),
)


# --- Computing a request, or finding it saved ---

def save_outcome(store: ResultStore, req: LinkRequest, query: str, job: Job) -> None:
    """Save a job's result in the store, if it went well (errors are not saved)."""
    outcome = job.result
    if job.error is None and isinstance(outcome, Outcome) and outcome.status == 'ok':
        store.put(job.key, request_label(req), query, outcome.html, outcome.data, classical_invariants(outcome.data),
                  search_text(req, outcome.data), job.seconds_running(), code=APP.config['CODE_FINGERPRINT'])


class PageResult:
    """Where a request stands: saved, finished now (ok or with an error) or still computing. status is the HTTP
    status of its page: 200 with html and data; 202 while computing (job); 400, 500 or 503 with error, the fields
    it is about and links to choose from instead."""

    def __init__(self, status: int, html: str = '', data: dict[str, Any] | None = None, error: str = '',
                 fields: tuple[str, ...] = (), choices: Sequence[Found] = (), job: Job | None = None,
                 saved: SavedResult | None = None) -> None:
        self.status = status
        self.html = html
        self.data = data
        self.error = error
        self.fields = fields
        self.choices = choices
        self.job = job
        self.saved = saved


def get_result(req: LinkRequest, query: str, wait: float | None = None) -> PageResult:
    """The result of a request: from the store, or computed in the background, waiting up to wait seconds (by
    default APP.config['COMPUTE_WAIT']) for it."""
    store: ResultStore = APP.config['STORE']
    jobs: JobRunner = APP.config['JOBS']
    key = request_key(req, APP.config['CODE_FINGERPRINT'])
    saved = store.get(key)
    if saved is not None:
        return PageResult(200, html=saved.html, data=saved.data, saved=saved)
    timeout = APP.config['COMPUTE_TIMEOUT']
    memory_mb = APP.config['COMPUTE_MEMORY_MB']
    job = jobs.submit(key, compute_results, req, timeout, memory_mb, on_done=partial(save_outcome, store, req, query))
    if not job.wait(APP.config['COMPUTE_WAIT'] if wait is None else wait):
        return PageResult(202, job=job)
    # The page that sees the result takes it; the next request finds it in the store, or computes it again
    jobs.forget(key)
    return finished_result(job, timeout, memory_mb)


def finished_result(job: Job, timeout: float, memory_mb: int) -> PageResult:
    """The PageResult of a finished job."""
    if isinstance(job.error, ComputationTimeout):
        return PageResult(503, error=(
            f"The computation was stopped after {timeout:g} second{'' if timeout == 1 else 's'}. Try a smaller "
            f"diagram or fewer invariants, or compute it in Python (see the code below), which has no time limit. The "
            f"web app's limit is set by the {TIMEOUT_ENV} environment variable."))
    if isinstance(job.error, ComputationOutOfMemory | MemoryError):
        return PageResult(503, error=(
            f"The computation needed more than the {memory_mb} MB of memory the web app allows, and was stopped. "
            f"Try a smaller diagram or fewer invariants, or compute it in Python (see the code below)."))
    if isinstance(job.error, ComputationStopped):
        return PageResult(503, error=STOPPED_NOTE)
    if job.error is not None:
        detail = str(job.error) if isinstance(job.error, ComputationCrashed) else repr(job.error)
        return PageResult(500, error=f"The computation failed: {detail}.")
    outcome: Outcome = job.result
    if outcome.status == 'bad':
        return PageResult(400, error=outcome.message, fields=outcome.fields)
    if outcome.status == 'error':
        return PageResult(500, error=f"The computation failed with {outcome.message}. The details are in the server "
                                     f"log.")
    return PageResult(200, html=outcome.html, data=outcome.data)


def computing_state(job: Job, label: str, verb: str = 'computing') -> dict[str, Any]:
    """What the still-computing pages say about the job that computes label. verb says what the job does with it."""
    jobs: JobRunner = APP.config['JOBS']
    seconds, limit = int(job.seconds_running()), APP.config['COMPUTE_TIMEOUT']
    if job.state == 'queued':
        ahead = jobs.queue_position(job) + 1
        message = f"Waiting for {counted(ahead, 'other computation')} to finish before {label} starts."
    else:
        message = f"Still {verb} {label}: {seconds} s so far{f' (the limit is {limit:g} s)' if limit else ''}."
    # With no time limit the computation runs in the server process, where nothing can stop it
    return {'message': message, 'can_stop': bool(limit), 'refresh': REFRESH_SECONDS}


def query_of(args: Any) -> str:
    """The URL arguments of a request in standard form, as a query string. Of a repeated argument it has the value that
    the page shows (first_values)."""
    pairs = first_values(args).items(multi=True) if isinstance(args, MultiDict) else args.items()
    return urlencode(canonical_args(pairs))


def query_with(args: Any, **changes: str) -> str:
    """query_of(args) with these arguments changed."""
    others = MultiDict(args)
    for name, value in changes.items():
        others[name] = value
    return query_of(others)


def first_values(args: MultiDict[str, str]) -> MultiDict[str, str]:
    """URL arguments with the value of each one that request_from reads: the first one, and for auto_dgas all."""
    return MultiDict([(name, value) for name, values in args.lists()
                      for value in (values if name == 'auto_dgas' else values[:1])])


def naming_note(choices: Sequence[Found]) -> str:
    """Which tables the names of the links to choose from follow, when one of them is a mirror."""
    return NAMING_NOTE if any(item.mirror for item in choices) else ''


def unknown_arg_notes(args: Mapping[str, str]) -> list[str]:
    """A note for each URL argument the page does not read."""
    return [f"The URL argument {name!r} is not one the page reads, so it was ignored."
            for name in args if name not in KNOWN_ARGS]


def request_from(args: Any) -> LinkRequest:
    """parse_request for a werkzeug MultiDict of URL arguments (each ticked auto_dgas box is one value)."""
    return parse_request(args, dga_list=args.getlist('auto_dgas'))


# --- The main page ---

# The examples above the form, all from docs/web_app.md, as names and URL arguments
EXAMPLES = {
    'trefoil over Z, with signs': 'n_strands=4&crossings=1,1,1&lch_signs=true',
    'trefoil from a grid': 'grid_x=5,4,3,2,1&grid_o=2,1,5,4,3&auto_dgas=lch',
    'polyfillable link, RSFT': 'link=polyfillable&auto_dgas=rsft',
    'plat with a 1-handle': 'n_strands=4&crossings=1,1,1&num_strands_per_handle=2&lch_signs=true',
}
# The ways to give the link in the form, and the groups of options that start folded, with their URL arguments. One
# that holds a value is shown
WAYS = {
    'name': ('link',),
    'plat': ('n_strands', 'crossings', 'num_one_handle', 'num_strands_per_handle'),
    'grid': ('grid', 'grid_x', 'grid_o'),
}
OPTION_GROUPS = {
    'change': ('n_copy', 'reverse_front', 'mirror', 'orientation_flips', 'lazy_disks'),
    'options': ('coeff_mod', 'aug_fill_na', 'lin_only', 'spec_poly', 'lch_signs', 'rsft_algebra',
                'rsft_h1_coefficients', 'rsft_partition', 'ruling_rho'),
    'surgery': ('surgery_ch', 'surgery_max_weight', 'surgery_degrees', 'sh', 'sh_max_weight', 'sh_degrees',
                'sh_handle_model', 'sh_loop_class', 'sh_conjugacy_class', 'simplify'),
}
# Arguments that another field of the form stands for
FORM_FIELDS = {'mirror': 'reverse_front', 'num_one_handle': 'num_strands_per_handle'}


def form_state(args: Any, req: LinkRequest | None = None) -> dict[str, Any]:
    """What to fill the form with: the URL arguments as given, read leniently (it never raises), and the link and the
    RSFT DGA that req, the checked request, has by default."""
    values = {name: args.get(name, '') for name in KNOWN_ARGS}
    dgas = {name.strip().lower() for text in args.getlist('auto_dgas') for name in text.split(',')}
    if req is not None:
        values['link'] = req.link_name or ''
        if req.rsft:
            dgas.add('rsft')

    def in_use(groups: dict[str, tuple[str, ...]]) -> list[str]:
        return [group for group, names in groups.items() if any(values[name].strip() for name in names)]

    ways = in_use(WAYS)
    return {
        'values': values,
        'checked': {name for name in KNOWN_ARGS if args.get(name, '').strip().lower() in TRUE_WORDS},
        'dgas': dgas,
        'ways_in_use': ways,
        'way': ways[0] if ways else 'name',
        'open_groups': in_use(OPTION_GROUPS),
    }


@lru_cache(maxsize=1)
def link_names_list() -> list[dict[str, str]]:
    """Every link the form takes by name, with its note: the examples, then the atlas links."""
    return ([{'name': name, 'note': LINK_NAMES[name]['note']} for name in LINKS] +
            [{'name': name, 'note': LINK_NAMES[name]['note']} for name in atlas.ATLAS_LINKS])


# The links to a page about the plat and to its file, in the place of a mark
PAGE_LINKS = Markup('<a href="/{0}?{1}">{2}</a>, or <a href="/export.{0}?{1}">save that page as a file</a>')
PAGE_LINK_TEXTS = {'rulings': 'Show on the front', 'linearized': 'See it step by step'}
# The link to the test of a pushoff, which is a page of the app and has no file
TEST_LINK = Markup('<a href="/stabilization?{0}">Test whether this pushoff is a transverse stabilization</a>')


def with_page_links(html: str, args: Any) -> str:
    """The results with links in the place of their marks (compute.page_mark). A link has the URL arguments args, each
    with the value that the results are made from, and names its own rho, p or orientation."""
    given = first_values(MultiDict(args))

    def links(mark: re.Match[str]) -> str:
        kind, number = mark[1].split()
        if kind == 'stabilization':
            return str(TEST_LINK.format(query_with(given, orientation_flips='true' if number == '1' else 'false')))
        numbers = {'rulings': 'true', 'ruling_rho': number} if kind == 'rulings' else {'coeff_mod': number}
        return str(PAGE_LINKS.format(kind, query_with(given, **numbers), PAGE_LINK_TEXTS[kind]))
    return PAGE_MARK.sub(links, html)


def render_page(args: Any, result: PageResult, notes: list[str], req: LinkRequest | None = None) -> Response:
    """The main page: the form, filled in from args, then an error, notes or the still-computing message, the tools
    for the result (export, compare, code) and the results."""
    # The results were rendered by the results template, which escapes what it shows
    summary, _, sections = (Markup(part) for part in with_page_links(result.html, args).partition(TOOLS_MARK))
    page = INDEX_TEMPLATE.render(
        form=form_state(args, req),
        link_names=link_names_list(),
        examples=EXAMPLES,
        rsft_algebras=RSFT_ALGEBRAS,
        sh_handle_models=SH_HANDLE_MODELS,
        limits={'strands': MAX_STRANDS, 'crossings': MAX_CROSSINGS, 'copy': MAX_COPY, 'grid': MAX_GRID_SIZE,
                'surgery_weight': SURGERY_LARGEST_MAX_WEIGHT, 'sh_weight': SH_LARGEST_MAX_WEIGHT,
                'coeff_mod': MAX_COEFF_MOD},
        defaults={'surgery_weight': SURGERY_DEFAULT_MAX_WEIGHT, 'surgery_degrees': SURGERY_DEFAULT_DEGREES,
                  'sh_weight': SH_DEFAULT_MAX_WEIGHT, 'sh_degrees': SH_DEFAULT_DEGREES,
                  'ruling_rho': DEFAULT_RULING_RHOS, 'link': DEFAULT_LINK_KEY},
        error=result.error,
        error_fields=[FORM_FIELDS.get(name, name) for name in result.fields],
        # The same request with each of the links to choose from
        choices=[{'name': item.name, 'note': item.note, 'url': f'/?{query_with(args, link=item.name)}'}
                 for item in result.choices],
        naming_note=naming_note(result.choices),
        notes=notes,
        computing=computing_state(result.job, request_label(req)) if result.job and req else None,
        saved=result.saved,
        query=query_of(args),
        label=request_label(req) if req is not None else '',
        python_code=export.python_code(req) if req is not None else '',
        editable=req is not None,
        # A first visit (no arguments) opens the form, so a new user sees where to start
        form_open=not request.args,
        summary=summary,
        sections=sections,
    )
    return make_response(page, result.status)


@APP.route('/')
def home() -> Response:
    """The main page: the diagram the URL arguments give, or the default link if they give none. A bare / shows
    HOME_ARGS. A bad argument gets the form back with the reason (400); a computation still running 202, and one past
    the time or memory limit 503."""
    args = request.args or MultiDict(HOME_ARGS)
    notes = unknown_arg_notes(args)
    try:
        req = request_from(args)
    except BadRequest as e:
        return render_page(args, PageResult(400, error=e.message, fields=e.fields, choices=e.choices), notes)
    notes += req.notes
    result = get_result(req, query_of(args))
    return render_page(args, result, notes, req)


@APP.route('/form')
def form_page() -> Response:
    """The form alone, filled in from the URL arguments of a result, with nothing computed. /stop leads here, with
    stopped=true. The browser version shows it when a computation is stopped before there is a page to go back to."""
    args = MultiDict(request.args or HOME_ARGS)
    notes = [STOPPED_NOTE] if args.pop('stopped', None) else []
    return render_page(args, PageResult(200), notes + unknown_arg_notes(args))


@APP.route('/api/progress')
def api_progress() -> Response:
    """JSON for the pages that wait for a computation: whether the result of the URL arguments is still computing, with
    the message to show, and whether the user stopped it. With a and b it is about the search for moves between two
    knots (/moves), or with page=transverse too about the comparison of their pushoffs (/transverse). With page=rulings,
    page=linearized or page=stabilization it is about the page at that address. It never starts a computation or takes
    its result."""
    code, jobs = APP.config['CODE_FINGERPRINT'], APP.config['JOBS']
    try:
        if about_pushoffs(request.args):
            pair = pair_from(request.args)
            job, state = jobs.get(pushoff_pair_key(pair, code)), partial(pushoffs_state, pair=pair)
        elif is_pair(request.args):
            pair = pair_from(request.args)
            job, state = jobs.get(pair_key(*pair, code)), partial(moves_state, pair=pair)
        elif 'page' in request.args:
            page = page_request_from(page_kind(request.args['page']), request.args)
            job, state = jobs.get(page_key(page, code)), partial(making_state, page=page)
        else:
            req = request_from(request.args)
            job, state = jobs.get(request_key(req, code)), partial(computing_state, label=request_label(req))
    except BadRequest:
        return jsonify(computing=False, stopped=False)
    if job is None or job.state == 'done' or job.stop.is_set():
        return jsonify(computing=False, stopped=job is not None and job.stop.is_set())
    return jsonify(computing=True, stopped=False, message=state(job)['message'])


@APP.route('/stop', methods=['POST'])
def stop() -> Response:
    """Stop the computation of the URL arguments, for every page that waits on it, and go back to the form. With a and
    b it stops the search for moves between two knots or links, and goes back to /moves, or with page=transverse too the
    comparison of their pushoffs, and goes back to /transverse. With page=rulings, page=linearized or page=stabilization
    it stops the making of that page, and goes back to its address."""
    if about_pushoffs(request.args):
        return stop_transverse()
    if is_pair(request.args):
        return stop_moves()
    try:
        if 'page' in request.args:
            return stop_page(page_kind(request.args['page']))
        req = request_from(request.args)
    except BadRequest as e:
        return render_page(request.args, PageResult(400, error=e.message, fields=e.fields, choices=e.choices), [])
    jobs: JobRunner = APP.config['JOBS']
    jobs.stop(request_key(req, APP.config['CODE_FINGERPRINT']))
    return make_response(redirect(f"/form?{query_of(request.args)}&stopped=true", 303))


# --- Search ---

def search_links(text: str, found: list[Found], limit: int = SEARCH_LIMIT) -> list[dict[str, str]]:
    """The links found by the name text, then the others that have every word of it (has_words), names that start with
    the first word first."""
    names = {item.name for item in found}
    words = text.lower().split()[:MAX_SEARCH_WORDS]
    others = [item for item in link_names_list() if item['name'] not in names
              and has_words(words, item['name'], item['note'])]
    if words:
        others.sort(key=lambda item: not item['name'].lower().startswith(words[0]))
    return ([{'name': item.name, 'note': item.note} for item in found] + others)[:limit]


@APP.route('/api/search')
def api_search() -> Response:
    """JSON for the link search: saved results whose label or invariants match the words of q (most recent first),
    then links by name. A q that is a polynomial matches saved results with that whole polynomial, and no links.
    Each saved result has its label, its page's URL and when it was computed, and a note when its link does not have the
    name searched for but is its mirror, or may be. about says which tables the names follow when a mirror is found."""
    text = request.args.get('q', '')
    # A polynomial is searched as a whole, so q + 2 finds q + 2 (or 2 + q) and not 2*q + 1/q
    polynomial = looks_like_polynomial(text)
    words = [polynomial_key(text)] if polynomial else text.lower().split()[:MAX_SEARCH_WORDS]
    found = find_names(text)
    other_hand = {item.name: item.note for item in found if not item.same}
    store: ResultStore = APP.config['STORE']
    saved = [{'label': item.label, 'query': item.query, 'url': f"/?{item.query}", 'seconds': round(item.seconds, 1),
              'created': time.strftime('%Y-%m-%d %H:%M', time.localtime(item.created)),
              'note': other_hand.get(dict(parse_qsl(item.query)).get('link', ''), '')}
             for item in store.search(words, SEARCH_LIMIT, code=APP.config['CODE_FINGERPRINT'])]
    return jsonify(saved=saved, links=[] if polynomial else search_links(text, found),
                   about=naming_note(found))


# --- The drawing alone ---

@lru_cache(maxsize=256)
def cached_svg(n_strands: int, crossings: tuple[int, ...], handles: tuple[int, ...], n_copy: int,
               reverse_front: bool, flips: tuple[bool, ...] | None = None) -> str:
    """draw_svg for a plat, remembered for the editor and the compare page, which ask for the same drawings again."""
    return draw_svg(LinkRequest(n_strands=n_strands, crossings=list(crossings), strands_per_handle=list(handles),
                                n_copy=n_copy, reverse_front=reverse_front,
                                orientation_flips=None if flips is None else list(flips)))


@APP.route('/draw.svg')
def draw() -> Response:
    """The Lagrangian resolution of the plat of the URL arguments (link, n_strands and crossings, or a grid, with
    n_copy and reverse_front), as SVG. With oriented=true it has the orientations that orientation_flips gives, and
    otherwise those that the code picks. Other arguments are ignored."""
    try:
        req = request_from(request.args)
        svg = cached_svg(req.n_strands, tuple(req.crossings), tuple(req.strands_per_handle), req.n_copy,
                         req.reverse_front,
                         tuple(req.orientation_flips or ()) or None if request.args.get('oriented') == 'true' else None)
    except (BadRequest, ValueError) as e:
        return make_response(str(e), 400, {'Content-Type': 'text/plain; charset=utf-8'})
    return make_response(svg, 200, {'Content-Type': 'image/svg+xml; charset=utf-8', 'Cache-Control': 'max-age=3600'})


# --- Export ---

def export_response(kind: str) -> Response:
    """An export of the result of the URL arguments: computed or saved; 202 with a JSON note while it computes."""
    try:
        req = request_from(request.args)
    except BadRequest as e:
        return make_response(str(e), 400, {'Content-Type': 'text/plain; charset=utf-8'})
    result = get_result(req, query_of(request.args))
    if result.status == 202:
        return make_response(jsonify(status='computing', retry_after=REFRESH_SECONDS), 202,
                             {'Retry-After': str(REFRESH_SECONDS)})
    if result.status != 200 or result.data is None:
        return make_response(result.error, result.status, {'Content-Type': 'text/plain; charset=utf-8'})
    stem = ''.join(ch if ch.isalnum() or ch in '-_' else '_' for ch in request_label(req, export=True))
    if kind == 'json':
        body, mimetype = export.to_json(result.data), 'application/json'
    elif kind == 'csv':
        body, mimetype = export.to_csv(result.data), 'text/csv'
    else:
        body, mimetype = export.to_tex(result.data), 'application/x-tex'
    return make_response(body, 200, {'Content-Type': f"{mimetype}; charset=utf-8",
                                     'Content-Disposition': f'inline; filename="{stem}.{kind}"'})


@APP.route('/export.json')
def export_json() -> Response:
    """The summary of the result as JSON."""
    return export_response('json')


@APP.route('/export.csv')
def export_csv() -> Response:
    """The tables of the result as CSV."""
    return export_response('csv')


@APP.route('/export.tex')
def export_tex() -> Response:
    """The differentials of the result as LaTeX."""
    return export_response('tex')


# --- Compare and same invariants ---

def side_args(text: str) -> MultiDict[str, str]:
    """The URL arguments of one side of the compare page, from what its box holds: URL arguments, a page's URL, or
    a link name (alone or before other arguments, as in m3_1&reverse_front=true)."""
    text = text.strip()
    if '?' in text:
        text = text.split('?', 1)[1]
    pairs = []
    for part in text.split('&'):
        if not part.strip():
            continue
        if '=' in part:
            pairs += parse_qsl(part, keep_blank_values=True)
        else:
            pairs.append(('link', unquote_plus(part.strip())))
    return MultiDict(pairs)


# What to compute, among the URL arguments, that makes sense for another link too: a side of the compare page takes it
# from the other side, and the editor keeps it. The rest describe the link, or its components and 1-handles
SHARED_ARGS = ('auto_dgas', 'coeff_mod', 'lin_only', 'spec_poly', 'lch_signs', 'rsft_algebra', 'rsft_h1_coefficients',
               'rulings', 'ruling_rho', 'surgery_ch', 'surgery_max_weight', 'surgery_degrees', 'sh', 'sh_max_weight',
               'sh_degrees', 'sh_handle_model', 'simplify')


def computes_invariants(req: LinkRequest) -> bool:
    """Whether a request asks for more than the drawing, with tb and rot."""
    return bool(req.lch or req.rsft or req.lch_signs or req.ruling_rhos or req.surgery or req.sh)


def shared_args(args: MultiDict[str, str]) -> MultiDict[str, str]:
    """The SHARED_ARGS among the URL arguments of a request, or nothing when it computes no invariants."""
    try:
        computes = computes_invariants(request_from(args))
    except BadRequest:
        computes = False
    return MultiDict([(name, value) for name, value in args.items(multi=True) if computes and name in SHARED_ARGS])


def side_of(text: str, other_text: str, results: dict[str, PageResult]) -> dict[str, Any]:
    """One side of the compare page: its request, label and result, or why it has none. A side that asks for nothing
    computes what the other one does, or else LCH and rulings, since tb and rot alone say little.

    results holds those of the sides so far, by request_key. Two sides with the same request share one: a second call
    of get_result would start a computation that has just failed again, and the page would never stop loading."""
    args = side_args(text)
    side: dict[str, Any] = {'text': text.strip(), 'query': query_of(args), 'req': None, 'data': None, 'computing': None,
                            'added': '', 'stopped': False, 'choices': [], 'naming_note': ''}
    try:
        req = request_from(args)
        if not computes_invariants(req) and not req.lazy_disks:
            shared = shared_args(side_args(other_text))
            for name, values in (shared or MultiDict({'auto_dgas': 'lch', 'rulings': 'true'})).lists():
                if text_arg(args, name) is None:
                    args.setlist(name, values)
            req = request_from(args)
            side.update(query=query_of(args), added='shared' if shared else 'default')
    except BadRequest as e:
        side.update(status=400, error=e.message, label='', naming_note=naming_note(e.choices),
                    choices=[{'name': item.name, 'note': item.note, 'side': query_with(args, link=item.name)}
                             for item in e.choices])
        return side
    key = request_key(req, APP.config['CODE_FINGERPRINT'])
    if key not in results:
        results[key] = get_result(req, side['query'])
    result = results[key]
    side.update(status=result.status, req=req, label=request_label(req), error=result.error, data=result.data,
                stopped=result.error == STOPPED_NOTE,
                computing=computing_state(result.job, request_label(req)) if result.job is not None else None)
    return side


def compare_rows(a: dict[str, Any], b: dict[str, Any]) -> list[dict[str, Any]]:
    """The rows of the compare table: each invariant of the Legendrian link either side has, with both values and
    whether they differ (only when both sides have it)."""
    rows = table_rows(comparable_invariants(a), comparable_invariants(b))
    keys_a, keys_b = comparison_keys(a), comparison_keys(b)
    for row in rows:
        if row['differ'] and keys_a[row['name']] == keys_b[row['name']]:
            row.update(differ=False, repeated_pages=True)
    handles_a, handles_b = n_one_handles(a), n_one_handles(b)
    if handles_a != handles_b:
        rows.insert(0, {'name': '1-handles of the 3-manifold', 'a': handles_a, 'b': handles_b, 'differ': True})
    return rows


def table_rows(first: dict[str, Any], second: dict[str, Any]) -> list[dict[str, Any]]:
    """Rows for each name in first or second: both values, and whether they differ (when both are given)."""
    rows = []
    for name in list(first) + [name for name in second if name not in first]:
        va, vb = first.get(name), second.get(name)
        rows.append({'name': name, 'a': va, 'b': vb, 'differ': va is not None and vb is not None and va != vb})
    return rows


def query_and(query: str, name: str, value: str) -> str:
    """A side's query that computes this too: a DGA joins those of its auto_dgas, and any other value replaces its
    own."""
    args = MultiDict(parse_qsl(query))
    if name == 'auto_dgas':
        args.add(name, value)
        return query_of(args)
    return query_with(args, **{name: value})


def more_to_compare(sides: Sequence[dict[str, Any]]) -> list[dict[str, str]]:
    """Invariants that neither side of the compare page has computed yet and both can, each with the address of the
    page that compares them too."""
    requests = [side['data']['request'] for side in sides]
    options = []
    if not any(req['ruling_rhos'] for req in requests):
        options.append(('ruling polynomials', 'rulings', 'true'))
    if not any(req['rsft'] or req['lch_signs'] or req['strands_per_handle'] for req in requests):
        options.append(('RSFT', 'auto_dgas', 'rsft'))
    if all(req['lch'] and req['coeff_mod'] == 2 for req in requests):
        options.append(('LCH mod 3', 'coeff_mod', '3'))
    return [{'name': name, 'url': '/compare?' + urlencode({
        key: query_and(side['query'], argument, value) for key, side in zip('ab', sides, strict=True)
    })} for name, argument, value in options]


@lru_cache(maxsize=256)
def cached_no_pushoff(n_strands: int, crossings: tuple[int, ...], handles: tuple[int, ...], n_copy: int) -> str | None:
    """compute.no_pushoff for a plat, remembered for the compare page, which loads again while it waits. A large plat
    takes more than a second to build. reverse_front and orientation_flips do not change the reason."""
    return no_pushoff(build_plat(LinkRequest(n_strands=n_strands, crossings=list(crossings),
                                             strands_per_handle=list(handles), n_copy=n_copy, lazy_disks=True)))


def has_pushoff(side: dict[str, Any]) -> bool:
    """Whether a side of the compare page is a knot without 1-handles, which /transverse takes, or refuses with a reason
    for a large grid. It does not depend on the invariants, so it is also known while they are computed, and after a
    time limit, a memory limit or a Stop (status 503). A side with wrong arguments or a computation that failed has
    none."""
    if side['status'] not in (200, 202, 503):
        return False
    req: LinkRequest = side['req']
    return cached_no_pushoff(req.n_strands, tuple(req.crossings), tuple(req.strands_per_handle), req.n_copy) is None


def can_look_for_moves(a: dict[str, Any], b: dict[str, Any]) -> bool:
    """Whether /moves takes the links of two summaries and does not call them different by their numbers of components
    alone: both without 1-handles, with the same number of components and not too many."""
    n_a, n_b = (len(data['diagram']['components']) for data in (a, b))
    return n_a == n_b <= MAX_COMPONENTS and not n_one_handles(a) and not n_one_handles(b)


@APP.route('/compare')
def compare() -> Response:
    """Two links side by side: their drawings and a table of their invariants, with the ones that differ marked.
    Each side (a and b) is the URL arguments of a page, a page's URL, or a link name."""
    a_text, b_text = request.args.get('a', ''), request.args.get('b', '')
    results: dict[str, PageResult] = {}
    sides = [side_of(text, other_text, results) if text.strip() else None
             for text, other_text in ((a_text, b_text), (b_text, a_text))]
    for name, side in zip('ab', sides, strict=True):
        for choice in side['choices'] if side is not None else []:
            choice['url'] = '/compare?' + urlencode({'a': a_text, 'b': b_text, name: choice['side']})
    given = [side for side in sides if side is not None]
    computing = next((side['computing'] for side in given if side['computing']), None)
    a, b = sides
    rows = reference = dependent = more = moves_url = moves_noun = None
    pushoffs_url = (f"/transverse?{pair_query(request.args)}"
                    if a is not None and b is not None and has_pushoff(a) and has_pushoff(b) else None)
    if a is not None and b is not None and a['data'] and b['data']:
        rows = compare_rows(a['data'], b['data'])
        more = more_to_compare([a, b])
        if can_look_for_moves(a['data'], b['data']) and not any(row['differ'] for row in rows):
            moves_url = f"/moves?{pair_query(request.args)}"
            moves_noun = 'knot' if is_knot(a['data']) else 'link'
        dependent = table_rows(diagram_dependent_values(a['data']), diagram_dependent_values(b['data']))
        reference = table_rows(truncated_invariants(a['data']), truncated_invariants(b['data']))
    failed = [side['status'] for side in given if side['status'] >= 400]
    status = max(failed) if failed else 202 if computing else 200
    ignored = sorted({name for name in request.args if name not in ('a', 'b')})
    notes = [f"This page reads only a and b, so it ignored {', '.join(ignored)}. Put each side's arguments inside a "
             f"or b, with each & written as %26 (the boxes above do this)."] if ignored else []
    page = COMPARE_TEMPLATE.render(a_text=a_text, b_text=b_text, sides=sides, rows=rows, dependent=dependent,
                                   reference=reference, more=more, moves_url=moves_url, moves_noun=moves_noun,
                                   pushoffs_url=pushoffs_url, computing=computing, notes=notes, alexander=ALEXANDER)
    return make_response(page, status)


# --- Looking for moves between two knots or two links ---

# What the page says about a search that ended without an answer, for knots and for links
NOTHING_SHOWN = {noun: f'This shows nothing about the {noun}s, which can be the same or different.'
                 for noun in ('knot', 'link')}
# The kinds of answers of search_moves, by the name that is saved with each
MOVES_RESULTS: dict[str, type[MovesResult] | type[LinkMovesResult]] = {
    kind.__name__: kind for kind in (MovesResult, LinkMovesResult)}


@dataclass(frozen=True)
class MovesState:
    """Where the search between two knots or links stands. status is the HTTP status of its page: 200 with result; 202
    while it runs (job); 500 or 503 with error. stopped says that the user stopped it."""
    status: int
    result: MovesResult | LinkMovesResult | None = None
    job: Job | None = None
    error: str = ''
    stopped: bool = False


def is_pair(args: Mapping[str, str]) -> bool:
    """Whether URL arguments are of two links (a and b, as on /compare) and not of one."""
    return 'a' in args or 'b' in args


def about_pushoffs(args: Mapping[str, str]) -> bool:
    """Whether the URL arguments of /api/progress and /stop are about /transverse. Without this page, a and b are about
    /moves."""
    return args.get('page') == 'transverse'


def pair_from(args: Mapping[str, str]) -> tuple[LinkRequest, LinkRequest]:
    """The checked requests of a and b."""
    texts = [args.get(name, '').strip() for name in 'ab']
    if not all(texts):
        raise BadRequest('This needs two links, a and b')
    return request_from(side_args(texts[0])), request_from(side_args(texts[1]))


def pair_query(args: Mapping[str, str], **more: str) -> str:
    """The URL arguments a and b as they were given, and more, as a query string."""
    return urlencode({'a': args.get('a', '').strip(), 'b': args.get('b', '').strip(), **more})


def followed_job[T](key: str, func: Callable[[T], Any], arg: T, on_done: Callable[[Job], None], start: bool,
                    restart: bool) -> Job | None:
    """The job of a page that has an address for itself, after waiting up to APP.config['COMPUTE_WAIT'] for it, or None
    if it was stopped or does not start.

    start says whether to start a job if there is none, and restart whether to do so after the user stopped it. A
    finished job is kept for a while (jobs.FINISHED_JOB_SECONDS), so that one that ran into a limit does not start again
    when another page that waited on it loads."""
    jobs: JobRunner = APP.config['JOBS']
    job = jobs.get(key)
    was_stopped = job is not None and job.stop.is_set()
    if (was_stopped and not restart) or (job is None and not start):
        return None
    job = jobs.submit(key, func, arg, APP.config['COMPUTE_TIMEOUT'], APP.config['COMPUTE_MEMORY_MB'], on_done=on_done)
    job.wait(APP.config['COMPUTE_WAIT'])
    return job


def job_failure(error: BaseException, what: str) -> tuple[int, str]:
    """The HTTP status and the message for the error of a job that the user did not stop. what names the job, such as
    'The search'."""
    timeout, memory_mb = APP.config['COMPUTE_TIMEOUT'], APP.config['COMPUTE_MEMORY_MB']
    match error:
        case ComputationTimeout():
            return 503, (f"{what} was stopped after {timeout:g} second{'' if timeout == 1 else 's'}, the time limit of "
                         f"the web app, which the {TIMEOUT_ENV} environment variable sets.")
        case ComputationOutOfMemory() | MemoryError():
            return 503, f"{what} needed more than the {memory_mb} MB of memory the web app allows, and was stopped."
        case ComputationCrashed():
            return 500, f"{what} failed: {error}. The details are in the server log."
    return 500, f"{what} failed: {error!r}."


def moves_state(job: Job, pair: tuple[LinkRequest, LinkRequest]) -> dict[str, Any]:
    """computing_state for the search between two knots or links."""
    return computing_state(job, f"the search for moves between {pair_label(*pair)}", verb='running')


def save_moves(store: ResultStore, job: Job) -> None:
    """Save the answer of a search in the store with the name of its kind, if it went well (errors are not saved)."""
    if job.error is None and isinstance(job.result, MovesResult | LinkMovesResult):
        data = {'kind': type(job.result).__name__, 'result': job.result.data()}
        store.put_pair(job.key, data, job.result.page, job.seconds_running())


def saved_moves(saved: SavedPair) -> MovesResult | LinkMovesResult:
    """The answer that save_moves saved."""
    return MOVES_RESULTS[saved.data['kind']].from_data(saved.data['result'], saved.page)


def get_moves(pair: tuple[LinkRequest, LinkRequest], start: bool = True, restart: bool = True) -> MovesState:
    """The search between two knots or links: saved, finished, or running. start and restart are those of
    followed_job."""
    store: ResultStore = APP.config['STORE']
    key = pair_key(*pair, APP.config['CODE_FINGERPRINT'])
    saved = store.get_pair(key)
    if saved is not None:
        return MovesState(200, result=saved_moves(saved))
    job = followed_job(key, search_moves, pair, partial(save_moves, store), start, restart)
    if job is None:
        return MovesState(503, stopped=True)
    return finished_moves(job) if job.done_event.is_set() else MovesState(202, job=job)


def finished_moves(job: Job) -> MovesState:
    """The MovesState of a finished job."""
    if job.error is None:
        return MovesState(200, result=job.result)
    if isinstance(job.error, ComputationStopped):
        return MovesState(503, stopped=True)
    status, error = job_failure(job.error, 'The search')
    return MovesState(status, error=error)


def moves_side(text: str, which: str) -> tuple[dict[str, Any], LinkRequest | None]:
    """One side of /moves, for its page, and its request, or None if link_of refuses it. which is 'first' or 'second'.
    For a link with several components, colors has the colour of each one in the drawing."""
    args = side_args(text)
    side: dict[str, Any] = {'text': text, 'query': query_of(args), 'label': '', 'error': '', 'choices': [],
                            'naming_note': '', 'colors': []}
    try:
        req = request_from(args)
        side['label'] = pair_label(req)
        n_components = len(drawn_plat(req).knots)
        if n_components > 1:
            side['colors'] = [KNOT_COLORS[k % len(KNOT_COLORS)] for k in range(n_components)]
        check_link(req, n_components, which)
    except BadRequest as e:
        side.update(error=e.message, naming_note=naming_note(e.choices),
                    choices=[{'name': item.name, 'note': item.note, 'side': query_with(args, link=item.name)}
                             for item in e.choices])
    except ValueError as e:
        side['error'] = f"Bad link arguments: {e}"
    else:
        return side, req
    return side, None


@APP.route('/moves')
def moves() -> Response:
    """Look for moves that show that two knots or links are the same, by moves.search_moves. a and b are as on /compare.
    /stop leads here with stopped=true, which starts no search. waiting=true is for a page that reloads itself without
    JavaScript: it does not start a search again that was stopped."""
    args = request.args
    texts = [args.get(name, '').strip() for name in 'ab']
    sides: list[dict[str, Any] | None] = [None, None]
    pair = []
    for i, (text, which) in enumerate(zip(texts, ('first', 'second'), strict=True)):
        if text:
            side, req = moves_side(text, which)
            sides[i] = side
            pair += [req] if req is not None else []
            for choice in side['choices']:
                choice['url'] = '/moves?' + pair_query({**args, 'ab'[i]: choice['side']})
    ignored = sorted({name for name in args if name not in ('a', 'b', 'stopped', 'waiting')})
    noun = 'link' if any(side is not None and side['colors'] for side in sides) else 'knot'
    page: dict[str, Any] = {
        'sides': sides, 'query': pair_query(args), 'nothing_shown': NOTHING_SHOWN[noun], 'noun': noun,
        'notes': [f"This page reads only a and b, so it ignored {', '.join(ignored)}."] if ignored else []}
    if len(pair) < 2:
        return make_response(MOVES_TEMPLATE.render(page), 400)
    first, second = pair
    state = get_moves((first, second), start='stopped' not in args,
                      restart='stopped' not in args and 'waiting' not in args)
    result = state.result
    if isinstance(result, LinkMovesResult):
        page.update(link_page(first, second, texts[1], result))
    elif result is not None and result.answer == 'undecided':
        page['python_code'] = search_code(first, second, result)
    return make_response(MOVES_TEMPLATE.render(
        page, state=state, result=result, label=pair_label(first, second),
        computing=moves_state(state.job, (first, second)) if state.job is not None else None), state.status)


def link_page(first: LinkRequest, second: LinkRequest, second_text: str, result: LinkMovesResult) -> dict[str, Any]:
    """What link_moves.html needs besides the answer for two links. second_text is the argument b. For a 'same',
    oriented_query is the page of the second link with the orientations at which the moves end."""
    page: dict[str, Any] = {'is_about_links': True, 'max_size': MAX_SIZE, 'choice_text': choice_text,
                            'reversed_text': reversed_text, 'terms_text': polynomial_in_t}
    if result.answer == 'undecided':
        page.update(python_code=link_search_code(first, second, result), no_code=without_code(result))
    if result.reversed is not None:
        flips = flips_with(second, result.reversed, len(result.second.tb))
        text = ','.join(str(flip).lower() for flip in flips)
        page.update(oriented_flips=text, oriented_query=query_with(side_args(second_text), orientation_flips=text))
    return page


def stop_moves() -> Response:
    """Stop the search between the knots or links a and b, and go back to its page, which does not start it again."""
    jobs: JobRunner = APP.config['JOBS']
    try:
        jobs.stop(pair_key(*pair_from(request.args), APP.config['CODE_FINGERPRINT']))
    except BadRequest:
        # The page says what is wrong
        return make_response(redirect(f"/moves?{pair_query(request.args)}", 303))
    return make_response(redirect(f"/moves?{pair_query(request.args, stopped='true')}", 303))


# Marks a page that is complete in itself, so that the browser version leaves it as it is (browser/app_bridge.py)
COMPLETE_PAGE = {'Content-Type': 'text/html; charset=utf-8', 'X-Complete-Page': 'true'}


def steps_response(filename: bool) -> Response:
    """The page with the moves between the knots or links a and b, if the search has found them, as a file if filename
    is set. In every other case this leads to /moves, which waits for the search and says how it ended."""
    try:
        pair = pair_from(request.args)
        for req, which in zip(pair, ('first', 'second'), strict=True):
            link_of(req, which)
    except ValueError:
        # /moves says what is wrong
        return make_response(redirect(f"/moves?{pair_query(request.args)}"))
    state = get_moves(pair, restart=False)
    if state.result is None or state.result.answer != 'same':
        more = {'stopped': 'true'} if state.stopped else {}
        return make_response(redirect(f"/moves?{pair_query(request.args, **more)}"))
    stem = re.sub('[^A-Za-z0-9-]+', '_', f"moves {pair_label(*pair)}").strip('_')
    disposition = {'Content-Disposition': f'attachment; filename="{stem}.html"'} if filename else {}
    return make_response(state.result.page, 200, {**COMPLETE_PAGE, **disposition})


@APP.route('/steps')
def steps() -> Response:
    """The moves between the knots or links a and b, step by step (move_steps.steps_page)."""
    return steps_response(filename=False)


@APP.route('/export.steps')
def export_steps() -> Response:
    """The page of /steps as a file."""
    return steps_response(filename=True)


# --- The pages about one plat: its normal rulings, its linearized homology and the test of its transverse pushoff ---

@dataclass(frozen=True)
class PageState:
    """Where a page about a plat stands. status is its HTTP status: 200 with page, or for the test of the pushoff with
    answer, and with page only if it is 'yes'; 202 while it is made (job); 400, 500 or 503 with error, and with the name
    of the limit if the link is too large. stopped: the user stopped it."""
    status: int
    page: str = ''
    answer: dict[str, Any] = field(default_factory=dict)
    job: Job | None = None
    error: str = ''
    limit: str = ''
    stopped: bool = False


# The URL arguments of a page itself, besides those of the results page
PAGE_ARGS = ('page', 'stopped', 'waiting')


def result_args(args: MultiDict[str, str]) -> MultiDict[str, str]:
    """The URL arguments of the results page among those of a page about a plat, each with the value that counts. No
    argument means the link of a bare /."""
    return first_values(MultiDict([(name, value) for name, value in args.items(multi=True) if name not in PAGE_ARGS]
                                  or HOME_ARGS))


def page_request_from(kind: PageKind, args: MultiDict[str, str]) -> PageRequest:
    """The checked request for a page of this kind."""
    given = result_args(args)
    return page_request(kind, request_from(given), given)


def page_address(kind: PageKind, args: MultiDict[str, str], **more: str) -> str:
    """The address of a page of this kind with these URL arguments, and more."""
    return '&'.join([f"/{kind}?{query_of(result_args(args))}", *([urlencode(more)] if more else [])])


def making_state(job: Job, page: PageRequest) -> dict[str, Any]:
    """computing_state for a page about a plat."""
    if page.kind == 'stabilization':
        return computing_state(job, f"the {page_name(page)}", verb='running')
    return computing_state(job, f"the page with the {page_name(page)}", verb='making')


def save_page(store: ResultStore, job: Job) -> None:
    """Save a finished page, or the answer of a test with its page of steps if it has one, in the store. Errors and
    refusals are not saved."""
    outcome = job.result
    if job.error is None and isinstance(outcome, PageOutcome) and (outcome.page or outcome.answer):
        store.put_pair(job.key, outcome.answer, outcome.page, job.seconds_running())


def get_page(page: PageRequest, start: bool = True, restart: bool = True) -> PageState:
    """A page about a plat: saved, finished, or being made. start and restart are those of followed_job."""
    store: ResultStore = APP.config['STORE']
    key = page_key(page, APP.config['CODE_FINGERPRINT'])
    saved = store.get_pair(key)
    if saved is not None:
        return PageState(200, page=saved.page, answer=saved.data)
    job = followed_job(key, make_page, page, partial(save_page, store), start, restart)
    if job is None:
        return PageState(503, stopped=True)
    return finished_page(job) if job.done_event.is_set() else PageState(202, job=job)


def finished_page(job: Job) -> PageState:
    """The PageState of a finished job."""
    if isinstance(job.error, ComputationStopped):
        return PageState(503, stopped=True)
    if job.error is not None:
        status, error = job_failure(job.error, 'The computation')
        return PageState(status, error=error)
    outcome: PageOutcome = job.result
    return (PageState(200, page=outcome.page, answer=outcome.answer) if outcome.page or outcome.answer else
            PageState(400, error=outcome.refusal, limit=outcome.limit))


# The titles of the pages that say what is wrong with URL arguments that name no page
PAGE_HEADINGS: dict[PageKind, str] = {'rulings': 'Normal rulings', 'linearized': 'Linearized homology',
                                     'stabilization': 'Transverse stabilization test'}


def refused_page(kind: PageKind, args: MultiDict[str, str], title: str, reason: BadRequest) -> Response:
    """The page of the app that says why these URL arguments have no page of this kind."""
    given = result_args(args)
    choices = [{'name': item.name, 'note': item.note, 'url': f'/{kind}?{query_with(given, link=item.name)}'}
               for item in reason.choices]
    return make_response(PLAT_PAGE_TEMPLATE.render(
        kind=kind, title=title, query=query_of(given), notes=unknown_arg_notes(given),
        error=reason.message, choices=choices, naming_note=naming_note(reason.choices)), 400)


def page_response(kind: PageKind, filename: bool) -> Response:
    """The page of this kind about the plat of the URL arguments, as a file if filename is set, or a page of the app
    that waits for it or says why there is none. The arguments are those of the results page. /stop leads here with
    stopped=true, which starts nothing. waiting=true is for a page that reloads itself without JavaScript: it does not
    start again what was stopped. The test of the pushoff has no file, and its answer is a page of the app."""
    args = request.args
    title = PAGE_HEADINGS[kind]
    try:
        page = page_request_from(kind, args)
        title = page_title(page)
        page_plat(page)
    except BadRequest as e:
        return refused_page(kind, args, title, e)
    state = get_page(page, start='stopped' not in args,
                     restart=not filename and 'stopped' not in args and 'waiting' not in args)
    if state.answer:
        given = result_args(args)
        return make_response(STABILIZATION_TEMPLATE.render(
            title=title, label=knot_label(page), orientation=orientation_text(page), answer=state.answer,
            n_numbers=N_STABILIZATION_NUMBERS, query=query_of(given), notes=unknown_arg_notes(given)))
    if state.status == 200:
        disposition = {'Content-Disposition': f'attachment; filename="{page_filename(page)}"'} if filename else {}
        return make_response(state.page, 200, {**COMPLETE_PAGE, **disposition})
    if filename and (state.job is not None or state.stopped):
        # The page that waits is at the other address, where it can load itself again
        return make_response(redirect(page_address(kind, args, **({'stopped': 'true'} if state.stopped else {}))))
    given = result_args(args)
    return make_response(PLAT_PAGE_TEMPLATE.render(
        kind=kind, title=title, name=page_name(page), query=query_of(given), notes=unknown_arg_notes(given),
        state=state, computing=making_state(state.job, page) if state.job is not None else None,
        python_function=PYTHON_LIMITS.get(state.limit, '')), state.status)


def stop_page(kind: PageKind) -> Response:
    """Stop the making of a page about a plat, and go back to its address, which does not start it again."""
    jobs: JobRunner = APP.config['JOBS']
    try:
        jobs.stop(page_key(page_request_from(kind, request.args), APP.config['CODE_FINGERPRINT']))
    except BadRequest:
        # The page says what is wrong
        return make_response(redirect(page_address(kind, request.args), 303))
    return make_response(redirect(page_address(kind, request.args, stopped='true'), 303))


@APP.route('/rulings')
def rulings() -> Response:
    """The normal rulings of the plat of the URL arguments, one at a time on the front (ruling_pages.rulings_page). It
    needs rulings=true and a ruling_rho with one value."""
    return page_response('rulings', filename=False)


@APP.route('/export.rulings')
def export_rulings() -> Response:
    """The page of /rulings as a file."""
    return page_response('rulings', filename=True)


@APP.route('/linearized')
def linearized() -> Response:
    """The linearized homology of the plat of the URL arguments over F_p, step by step, with p = coeff_mod
    (linearized_pages.linearized_homology_page)."""
    return page_response('linearized', filename=False)


@APP.route('/export.linearized')
def export_linearized() -> Response:
    """The page of /linearized as a file."""
    return page_response('linearized', filename=True)


@APP.route('/stabilization')
def stabilization() -> Response:
    """Whether the positive transverse pushoff of the plat of the URL arguments, a knot with the orientation that
    orientation_flips gives, is a transverse stabilization (transverse.decide_stabilization)."""
    return page_response('stabilization', filename=False)


def stabilization_steps_response(filename: bool) -> Response:
    """The page with the moves behind a 'yes' of /stabilization, as a file if filename is set. In every other case this
    leads to /stabilization, which waits for the test and says how it ended."""
    args = request.args
    try:
        page = page_request_from('stabilization', args)
        page_plat(page)
    except BadRequest:
        # /stabilization says what is wrong
        return make_response(redirect(page_address('stabilization', args)))
    state = get_page(page, start='stopped' not in args, restart=False)
    if not state.page:
        more = {'stopped': 'true'} if state.stopped else {}
        return make_response(redirect(page_address('stabilization', args, **more)))
    disposition = {'Content-Disposition': f'attachment; filename="{page_filename(page)}"'} if filename else {}
    return make_response(state.page, 200, {**COMPLETE_PAGE, **disposition})


@APP.route('/stabilization_steps')
def stabilization_steps() -> Response:
    """The moves behind a 'yes' of /stabilization, step by step (move_steps.stabilization_page)."""
    return stabilization_steps_response(filename=False)


@APP.route('/export.stabilization_steps')
def export_stabilization_steps() -> Response:
    """The page of /stabilization_steps as a file."""
    return stabilization_steps_response(filename=True)


# --- Comparing the transverse pushoffs of two knots ---

# What the page says about a comparison that ended without an answer
NO_PUSHOFF_ANSWER = 'This shows nothing: the pushoffs can be the same or different.'


@dataclass(frozen=True)
class PushoffsState:
    """Where the comparison of two pushoffs stands. status is the HTTP status of its page: 200 with result; 202 while it
    runs (job); 500 or 503 with error. stopped says that the user stopped it."""
    status: int
    result: PushoffComparison | None = None
    job: Job | None = None
    error: str = ''
    stopped: bool = False


def pushoffs_state(job: Job, pair: tuple[LinkRequest, LinkRequest]) -> dict[str, Any]:
    """computing_state for the comparison of two pushoffs."""
    return computing_state(job, f"the comparison of the transverse pushoffs of {pushoff_pair_name(pair)}",
                           verb='running')


def save_pushoffs(store: ResultStore, job: Job) -> None:
    """Save the answer of a comparison in the store, if it went well (errors are not saved)."""
    if job.error is None and isinstance(job.result, PushoffComparison):
        store.put_pair(job.key, job.result.data(), job.result.page, job.seconds_running())


def get_pushoffs(pair: tuple[LinkRequest, LinkRequest], start: bool = True, restart: bool = True) -> PushoffsState:
    """The comparison of the pushoffs of two oriented knots: saved, finished, or running. start and restart are those of
    followed_job."""
    store: ResultStore = APP.config['STORE']
    key = pushoff_pair_key(pair, APP.config['CODE_FINGERPRINT'])
    saved = store.get_pair(key)
    if saved is not None:
        return PushoffsState(200, result=PushoffComparison.from_data(saved.data, saved.page))
    job = followed_job(key, compare_pushoffs, pair, partial(save_pushoffs, store), start, restart)
    if job is None:
        return PushoffsState(503, stopped=True)
    return finished_pushoffs(job) if job.done_event.is_set() else PushoffsState(202, job=job)


def finished_pushoffs(job: Job) -> PushoffsState:
    """The PushoffsState of a finished job."""
    if job.error is None:
        return PushoffsState(200, result=job.result)
    if isinstance(job.error, ComputationStopped):
        return PushoffsState(503, stopped=True)
    status, error = job_failure(job.error, 'The comparison')
    return PushoffsState(status, error=error)


def transverse_side(text: str) -> tuple[dict[str, Any], tuple[LinkRequest, PushoffSide] | None]:
    """One side of /transverse, for its page, with its request and its oriented knot, or None if it is refused."""
    args = side_args(text)
    side: dict[str, Any] = {'text': text, 'query': query_of(args), 'label': '', 'knot': None, 'error': '',
                            'choices': [], 'naming_note': ''}
    try:
        req = request_from(args)
        side['label'] = knot_label(side_page(req))
        knot = pushoff_side(req)
    except BadRequest as e:
        side.update(error=e.message, naming_note=naming_note(e.choices),
                    choices=[{'name': item.name, 'note': item.note, 'side': query_with(args, link=item.name)}
                             for item in e.choices])
        return side, None
    side['knot'] = knot
    return side, (req, knot)


def with_flip(text: str, flip: bool) -> str:
    """A side of /transverse with this value of orientation_flips, and its other arguments as they are."""
    args = side_args(text)
    args['orientation_flips'] = 'true' if flip else 'false'
    return urlencode(list(args.items(multi=True)))


def orientation_choices(texts: Sequence[str], pair: Sequence[tuple[LinkRequest, PushoffSide]]) -> list[dict[str, Any]]:
    """The four choices of orientations of the two knots a and b: for each side whether orientation_flips reverses it,
    rot and sl, the address of the choice, and whether it is the present one.

    The address has a and b as in texts, and only orientation_flips changes, on the sides that have another orientation
    now. Reversing a knot keeps tb and changes the sign of rot."""
    present = tuple(is_flipped(req) for req, _ in pair)
    choices = []
    for flips in product((False, True), repeat=2):
        sides, addresses = [], []
        for text, (_, knot), flip, now in zip(texts, pair, flips, present, strict=True):
            rot = knot.rot if flip == now else -knot.rot
            sides.append({'flipped': flip, 'rot': rot, 'self_linking': knot.tb - rot})
            addresses.append(text if flip == now else with_flip(text, flip))
        choices.append({'sides': sides, 'current': flips == present,
                        'url': f"/transverse?{pair_query(dict(zip('ab', addresses, strict=True)))}"})
    return choices


def transverse_notes(args: Mapping[str, str], texts: Sequence[str]) -> list[str]:
    """The notes of /transverse about arguments that it does not read, beside a and b and inside them."""
    ignored = sorted({name for name in args if name not in ('a', 'b', 'stopped', 'waiting')})
    notes = [f"This page reads only a and b, so it ignored {', '.join(ignored)}. Put each side's arguments inside a or "
             f"b, with each & written as %26."] if ignored else []
    return notes + [f"{which} knot: {note}" for which, text in zip(('First', 'Second'), texts, strict=True)
                    for note in unknown_arg_notes(side_args(text))]


@APP.route('/transverse')
def transverse() -> Response:
    """Compare the positive transverse pushoffs of two Legendrian knots, by pushoff_pairs.compare_pushoffs. a and b are
    as on /compare, and each knot has the orientation that orientation_flips in its own arguments gives. /stop leads
    here with stopped=true, which starts nothing. waiting=true is for a page that reloads itself without JavaScript: it
    does not start a comparison again that was stopped."""
    args = request.args
    texts = [args.get(name, '').strip() for name in 'ab']
    sides: list[dict[str, Any] | None] = [None, None]
    pair = []
    for i, text in enumerate(texts):
        if text:
            side, knot = transverse_side(text)
            sides[i] = side
            pair += [knot] if knot is not None else []
            for choice in side['choices']:
                choice['url'] = '/transverse?' + pair_query({**args, 'ab'[i]: choice['side']})
    page: dict[str, Any] = {'sides': sides, 'query': pair_query(args), 'nothing_shown': NO_PUSHOFF_ANSWER,
                            'notes': transverse_notes(args, texts)}
    if len(pair) < 2:
        return make_response(TRANSVERSE_TEMPLATE.render(page), 400)
    first, second = (req for req, _ in pair)
    state = get_pushoffs((first, second), start='stopped' not in args,
                         restart='stopped' not in args and 'waiting' not in args)
    return make_response(TRANSVERSE_TEMPLATE.render(
        page, state=state, result=state.result, name=pushoff_pair_name((first, second)),
        choices=orientation_choices(texts, pair), n_numbers=N_COMPARISON_NUMBERS,
        computing=pushoffs_state(state.job, (first, second)) if state.job is not None else None), state.status)


def stop_transverse() -> Response:
    """Stop the comparison of the pushoffs of a and b, and go back to its page, which does not start it again."""
    jobs: JobRunner = APP.config['JOBS']
    try:
        jobs.stop(pushoff_pair_key(pair_from(request.args), APP.config['CODE_FINGERPRINT']))
    except BadRequest:
        # The page says what is wrong
        return make_response(redirect(f"/transverse?{pair_query(request.args)}", 303))
    return make_response(redirect(f"/transverse?{pair_query(request.args, stopped='true')}", 303))


def transverse_steps_response(filename: bool) -> Response:
    """The page with the moves behind the answer of /transverse, as a file if filename is set. In every case without
    such moves this leads to /transverse, which waits for the comparison and says how it ended."""
    args = request.args
    try:
        pair = pair_from(args)
        for req in pair:
            pushoff_side(req)
    except BadRequest:
        # /transverse says what is wrong
        return make_response(redirect(f"/transverse?{pair_query(args)}"))
    state = get_pushoffs(pair, start='stopped' not in args, restart=False)
    if state.result is None or not state.result.page:
        more = {'stopped': 'true'} if state.stopped else {}
        return make_response(redirect(f"/transverse?{pair_query(args, **more)}"))
    disposition = {'Content-Disposition': f'attachment; filename="{steps_filename(pair)}"'} if filename else {}
    return make_response(state.result.page, 200, {**COMPLETE_PAGE, **disposition})


@APP.route('/transverse_steps')
def transverse_steps() -> Response:
    """The moves behind a "same" of /transverse, or behind a "different" by a negative flype, step by step
    (move_steps.steps_page)."""
    return transverse_steps_response(filename=False)


@APP.route('/export.transverse_steps')
def export_transverse_steps() -> Response:
    """The page of /transverse_steps as a file."""
    return transverse_steps_response(filename=True)


# How many saved results with the same tb and |rot| /similar reads, the most recently used first
MAX_SIMILAR = 200


@APP.route('/similar')
def similar() -> Response:
    """Saved results that agree with the result of the URL arguments on every invariant both have (and have the same
    tb and |rot|): candidates for the same Legendrian link, or pairs the computed invariants cannot tell apart."""
    args = request.args
    try:
        req = request_from(args)
    except BadRequest as e:
        return make_response(SIMILAR_TEMPLATE.render(error=str(e)), 400)
    query = query_of(args)
    result = get_result(req, query)
    if result.status != 200 or result.data is None:
        page = SIMILAR_TEMPLATE.render(error=result.error, label=request_label(req), query=query,
                                       computing=(computing_state(result.job, request_label(req))
                                                  if result.job else None))
        return make_response(page, result.status)
    store: ResultStore = APP.config['STORE']
    mine, my_keys = comparable_invariants(result.data), comparison_keys(result.data)
    own_key = request_key(req, APP.config['CODE_FINGERPRINT'])
    matches = []
    code, classical = APP.config['CODE_FINGERPRINT'], classical_invariants(result.data)
    candidates = store.with_classical(classical, limit=MAX_SIMILAR, code=code)
    for item in candidates:
        if item.key == own_key or item.data is None or n_one_handles(item.data) != n_one_handles(result.data):
            continue
        their_keys = comparison_keys(item.data)
        shared = [name for name in my_keys if name in their_keys]
        if all(my_keys[name] == their_keys[name] for name in shared):
            matches.append({'label': item.label, 'query': item.query, 'shared': shared})
    matches.sort(key=lambda m: -len(m['shared']))
    page = SIMILAR_TEMPLATE.render(label=request_label(req), query=query, matches=matches, mine=mine,
                                   n_saved=store.count(code), store_enabled=store.enabled,
                                   n_searched=len(candidates), n_same_classical=store.count(code, classical))
    return make_response(page, 200)


# --- The plat editor ---

@APP.route('/editor')
def editor() -> Response:
    """Draw a plat by tapping: its front projection, the Lagrangian resolution, and a link to the form, where one
    chooses what to compute. Starts from the plat of the URL arguments (n_strands and crossings, or a link, with
    num_strands_per_handle), if they give one, and hands on to the form what they compute."""
    args = request.args
    start: dict[str, Any] = {'n_strands': 4, 'crossings': [], 'handles': []}
    note = ''
    if args:
        try:
            req = request_from(args)
        except BadRequest as e:
            note = f"{e}; starting from an empty plat."
        else:
            start = {'n_strands': req.n_strands, 'crossings': req.crossings, 'handles': req.strands_per_handle}
    page = EDITOR_TEMPLATE.render(start=start, note=note, options=query_of(shared_args(args)),
                                  max_strands=MAX_STRANDS, max_crossings=MAX_CROSSINGS, handle_tints=HANDLE_TINTS,
                                  knot_colors=KNOT_COLORS)
    return make_response(page, 200)


if __name__ == "__main__":
    # Run the app by its module name, so the child processes find compute_results in legendrian_links.web.compute
    from legendrian_links.web.app import APP as app
    app.run()
