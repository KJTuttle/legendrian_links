"""Two diagrams that a page compares: their requests without what they compute, their names, and a key for the answer.

web/moves.py is about two knots and web/link_moves.py about links, and both need these."""
from __future__ import annotations

import hashlib
import json
from dataclasses import asdict
from typing import Any

from legendrian_links.web.arguments import LinkRequest, request_label


def diagram_of(req: LinkRequest) -> LinkRequest:
    """The diagram of a request with its name, without what the request computes. Flips that change nothing are left
    out."""
    flips = req.orientation_flips
    return LinkRequest(n_strands=req.n_strands, crossings=list(req.crossings),
                       strands_per_handle=list(req.strands_per_handle), n_copy=req.n_copy,
                       reverse_front=req.reverse_front, orientation_flips=flips if flips and any(flips) else None,
                       link_name=req.link_name, grid_note=req.grid_note)


def diagram_fields(req: LinkRequest) -> dict[str, Any]:
    """The diagram of a request as plain values for a key, with its name, which the pages have in their titles."""
    diagram = diagram_of(req)
    return {**asdict(diagram), 'grid_note': None, 'label': request_label(diagram)}


def pair_label(*requests: LinkRequest) -> str:
    """The names of the diagrams, without what the requests compute."""
    return ' and '.join(request_label(diagram_of(req)) for req in requests)


def pair_key(first: LinkRequest, second: LinkRequest, fingerprint: str = '') -> str:
    """A key for the search between two knots or links: the diagrams count, with their orientations, and their names,
    which the page of steps has in its title. What the requests compute does not count. fingerprint names the version of
    the code."""
    text = json.dumps(['moves', diagram_fields(first), diagram_fields(second)], sort_keys=True)
    return hashlib.sha256(f"{fingerprint}\n{text}".encode()).hexdigest()[:32]
