"""Exports of a computed page: its summary as JSON, its tables as CSV, its differentials as LaTeX, and the Python
code that computes the same things with the package."""
from __future__ import annotations

import csv
import io
import json
from typing import Any

from legendrian_links.web.arguments import SH_WINDOW, SURGERY_WINDOW, LinkRequest

# The credit in the comment that opens a LaTeX export
CREDIT = "computed with Kevin Tuttle's Legendrian Links, based on Russell Avdek's code"
CREDIT_URL = 'https://kjtuttle.github.io/legendrian_links/'


def to_json(data: dict[str, Any]) -> str:
    """The summary of a computation (compute.results_data) as indented JSON."""
    return json.dumps(data, indent=2)


def to_csv(data: dict[str, Any]) -> str:
    """The summary as one CSV table with columns section, name, degree, value: one row for the Alexander
    polynomial, and a row for each component, chord, generator (its differential), polynomial of a DGA, augmentation
    count, number of homotopy classes, ruling polynomial and row of the surgery and symplectic homology tables. What the
    page says about how far to trust a number is there too: the weight cap, whether a rank is stable, every warning,
    d^2 != 0, and why something was not computed."""
    out = io.StringIO()
    writer = csv.writer(out, lineterminator='\n')
    writer.writerow(['section', 'name', 'degree', 'value'])
    for k, component in enumerate(data['diagram']['components']):
        writer.writerow(['component', k, '', f"tb {component['tb']}, rot {component['rot']}"])
    alexander = data['alexander_polynomial']
    writer.writerow(['Alexander polynomial', '', '', alexander['polynomial'] or alexander['reason']])
    for chord in data['chords']:
        writer.writerow(['chord', chord['name'], '', f"from knot {chord['from_knot']} to knot {chord['to_knot']}"])
    for dga in data['dgas']:
        section = dga['name'] if dga['coeff_mod'] == 2 else f"{dga['name']} mod {dga['coeff_mod']}"
        for g in dga['generators']:
            writer.writerow([f"{section} differential", g['name'], g['grading'], g['differential']])
        if 'n_augs' in dga:
            writer.writerow([f"{section} augmentations", 'count', '', dga['n_augs']])
            if dga['n_augs_in_all'] is not None:
                writer.writerow([f"{section} augmentations", 'count without aug_fill_na', '', dga['n_augs_in_all']])
            cut = f"degrees at most {dga['max_degree']}" if dga['max_degree'] is not None else ''
            if dga['d_squared_failures']:
                writer.writerow([f"{section} warning", 'd^2 != 0', '', f"for {dga['d_squared_failures']} pairs of "
                                 "augmentations, whose polynomials are not the ranks of a homology"])
            for p in dga['lin_polys']:
                writer.writerow([f"{section} linearized polynomial", '', cut, p])
            for p in dga['bilin_polys'] or []:
                writer.writerow([f"{section} bilinearized polynomial", '', cut, p])
            for row in dga.get('homotopy_classes') or []:
                writer.writerow([f"{section} homotopy classes", row['polynomial'], '', row['n_classes']])
    for row in data.get('rulings') or []:
        writer.writerow(['ruling polynomial', f"rho {row['rho']}", '', row['polynomial'] or row['reason']])
    for section, table in (('surgery CH', data.get('surgery')), ('SH', data.get('sh'))):
        if not table:
            continue
        if table.get('error'):
            writer.writerow([section, 'not computed', '', table['error']])
            continue
        writer.writerow([section, 'action weight at most', '', table['max_weight']])
        for key in ('handle_model', 'loop_class', 'conjugacy_class'):
            if table.get(key) is not None:
                writer.writerow([section, key, '', table[key]])
        for row in table['rows']:
            if section == 'SH':
                predicted = f", predicted: {row['predicted']}" if row['predicted'] is not None else ''
                writer.writerow([section, f"rank SH^{row['sh_degree']}", row['j'],
                                 f"{row['rank']} (stable: {row['stable']}{predicted})"])
            else:
                writer.writerow([section, 'dim CH_k', row['k'], f"{row['ch']} (stable: {row['ch_stable']})"])
        for warning in table['warnings']:
            writer.writerow([section, 'warning', '', warning])
    return out.getvalue()


def tex_escape(text: str) -> str:
    """Text for a LaTeX document, with its special characters escaped."""
    replacements = {'\\': r'\textbackslash{}', '&': r'\&', '%': r'\%', '$': r'\$', '#': r'\#', '_': r'\_',
                    '{': r'\{', '}': r'\}', '~': r'\textasciitilde{}', '^': r'\textasciicircum{}'}
    return ''.join(replacements.get(ch, ch) for ch in text)


def differentials_tex(dga: dict[str, Any]) -> str:
    """The differentials of a DGA, from its summary or its page context, as a LaTeX align* environment (it needs
    amsmath) with their gradings, after a comment that names the DGA and its coefficients."""
    over = 'Z' if dga['coeff_mod'] == 0 else f"Z/{dga['coeff_mod']}"
    rows = ' \\\\\n'.join(rf"\partial {g['tex_name']} &= {g['tex']} && [{g['grading']}]" for g in dga['generators'])
    return f"% {dga['name']} DGA over {over}; gradings in brackets\n\\begin{{align*}}\n{rows}\n\\end{{align*}}"


def to_tex(data: dict[str, Any]) -> str:
    """The differentials of each DGA as LaTeX, with the classical invariants, ready to paste into a paper. The label,
    the credit and the invariants are comments, so they do not print."""
    lines = [f"% {tex_escape(data['label'])}, {CREDIT}", f"% {CREDIT_URL}"]
    components = data['diagram']['components']
    lines.append('% ' + '; '.join(f"component {k}: tb {c['tb']}, rot {c['rot']}" for k, c in enumerate(components)))
    lines += [differentials_tex(dga) for dga in data['dgas']]
    return '\n'.join(lines) + '\n'


def python_code(req: LinkRequest) -> str:
    """Python code that computes what the request asks for with the package, with no time limit."""
    args = [f"n_strands={req.n_strands}", f"front_crossings={req.crossings}"]
    if req.strands_per_handle:
        args += [f"num_one_handle={len(req.strands_per_handle)}", f"num_strands_per_handle={req.strands_per_handle}"]
    if req.n_copy > 1:
        args.append(f"n_copy={req.n_copy}")
    if req.reverse_front:
        args.append("reverse_front=True")
    if req.orientation_flips is not None:
        args.append(f"orientation_flips={req.orientation_flips}")
    if req.lazy_disks:
        args.append("lazy_disks=True")
    for name in ('aug_fill_na', 'rsft_partition'):
        if getattr(req, name) is not None:
            args.append(f"{name}={getattr(req, name)!r}")
    for name in ('spec_poly', 'lin_only', 'rsft_h1_coefficients'):
        if getattr(req, name):
            args.append(f"{name}=True")
    if req.rsft_algebra != 'commutative':
        args.append(f"rsft_algebra={req.rsft_algebra!r}")
    args += ["lazy_lch=True", "lazy_rsft=True"]
    lines = ["import legendrian_links as ll", ""]
    if req.link_note:
        lines.append(f"# {req.link_note}")
    lines.append("pd = ll.PlatDiagram(" + ", ".join(args) + ")")
    if req.lch_signs:
        lines += ["pd.set_lch(lazy_augs=True, lazy_bilin=True, coeff_mod=0)",
                  "for g, d in pd.lch_dga.differentials.items():", "    print(g, '->', d)"]
    if req.lch:
        # With 1-handles the degrees stop at handle_max_degree - 1, which is 0 by default
        label = 'linearized, degrees at most 0' if req.strands_per_handle else 'linearized'
        lines += [f"pd.set_lch(coeff_mod={req.coeff_mod})" if req.coeff_mod != 2 else "pd.set_lch()",
                  "print(len(pd.lch_dga.augmentations), 'augmentations')",
                  f"print('{label}:', pd.lch_dga.lin_poly_list)"]
        # The numbers of homotopy classes are for knots in R^3 with every augmentation listed. A request does not say
        # how many components its link has
        if not req.strands_per_handle and req.aug_fill_na is None:
            lines += ["if len(pd.knots) == 1 and pd.lch_dga.augmentations:",
                      "    print('homotopy classes of augmentations by linearized polynomial:',",
                      "          ll.algebra.homotopy.homotopy_class_counts(pd.lch_dga))"]
    if req.rsft:
        lines += ["pd.set_rsft()", "print('RSFT linearized:', pd.rsft_dga.lin_poly_list)"]
        if req.rsft_algebra == 'tensor':
            lines += ["print('pairs of augmentations with d^2 != 0, whose polynomials are not ranks of a homology:',",
                      "      len(pd.rsft_dga.bilin_d_squared_failures))"]
    for rho in req.ruling_rhos:
        lines.append(f"print('ruling polynomial, rho = {rho}:', pd.ruling_polynomial(rho={rho}))")
    if req.surgery or req.sh:
        names = ['compute_surgery_ch'] * req.surgery + ['compute_symplectic_homology'] * req.sh
        lines.insert(1, f"from legendrian_links.surgery import {', '.join(names)}")
    if req.surgery:
        lines += [f"surgery = compute_surgery_ch(pd, degrees={req.surgery_degrees}, "
                  f"max_weight={req.surgery_max_weight}, window={SURGERY_WINDOW}"
                  f"{', simplify=True' if req.simplify else ''})",
                  "print(surgery.table())"]
    if req.sh:
        options = [f"degrees={req.sh_degrees}", f"max_weight={req.sh_max_weight}", f"window={SH_WINDOW}"]
        if req.simplify:
            options.append("simplify=True")
        if req.strands_per_handle:
            options.append(f"handle_model={req.sh_handle_model!r}")
        if req.sh_loop_class is not None:
            options.append(f"loop_class={tuple(req.sh_loop_class)!r}")
        if req.sh_conjugacy_class is not None:
            options.append(f"conjugacy_class={req.sh_conjugacy_class!r}")
        lines += [f"sh = compute_symplectic_homology(pd, {', '.join(options)})", "print(sh.table())"]
    return '\n'.join(lines) + '\n'
