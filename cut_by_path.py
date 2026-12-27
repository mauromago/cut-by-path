#!/usr/bin/env python3
# Copyright (C) 2026 [Mauromago/EpicicloideAvanzata]
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
import math
import inkex
from inkex import PathElement, Group
from inkex.paths import CubicSuperPath


def bbox_cubic(c):
    xs = [p[0] for p in c]
    ys = [p[1] for p in c]
    return min(xs), min(ys), max(xs), max(ys)


def bbox_overlap(b1, b2, tol):
    return not (
        b1[2] + tol < b2[0]
        or b2[2] + tol < b1[0]
        or b1[3] + tol < b2[1]
        or b2[3] + tol < b1[1]
    )


def bbox_size(b):
    return max(b[2] - b[0], b[3] - b[1])


def lerp_pt(p0, p1, t):
    return (p0[0] + (p1[0] - p0[0]) * t, p0[1] + (p1[1] - p0[1]) * t)


def split_cubic(c, t=0.5):
    p0, p1, p2, p3 = c
    p01 = lerp_pt(p0, p1, t)
    p12 = lerp_pt(p1, p2, t)
    p23 = lerp_pt(p2, p3, t)
    p012 = lerp_pt(p01, p12, t)
    p123 = lerp_pt(p12, p23, t)
    p0123 = lerp_pt(p012, p123, t)
    return (p0, p01, p012, p0123), (p0123, p123, p23, p3)


def cubic_intersections(c1, c2, tol=1e-3, max_depth=18):
    results = []

    def recurse(a, b, a0, a1, b0, b1, depth):
        ba = bbox_cubic(a)
        bb = bbox_cubic(b)
        if not bbox_overlap(ba, bb, tol):
            return
        if depth >= max_depth or (bbox_size(ba) < tol and bbox_size(bb) < tol):
            results.append(0.5 * (a0 + a1))
            return
        if bbox_size(ba) >= bbox_size(bb):
            a_l, a_r = split_cubic(a, 0.5)
            am = 0.5 * (a0 + a1)
            recurse(a_l, b, a0, am, b0, b1, depth + 1)
            recurse(a_r, b, am, a1, b0, b1, depth + 1)
        else:
            b_l, b_r = split_cubic(b, 0.5)
            bm = 0.5 * (b0 + b1)
            recurse(a, b_l, a0, a1, b0, bm, depth + 1)
            recurse(a, b_r, a0, a1, bm, b1, depth + 1)

    recurse(c1, c2, 0.0, 1.0, 0.0, 1.0, 0)
    return results


def dedupe_params(ts, eps=1e-4):
    ts = sorted(t for t in ts if eps < t < 1.0 - eps)
    if not ts:
        return []
    out = [ts[0]]
    for t in ts[1:]:
        if t - out[-1] > eps:
            out.append(t)
    return out


def split_cubic_at_params(c, ts):
    if not ts:
        return [c]
    pieces = []
    cur = c
    t_prev = 0.0
    for t in ts:
        local_t = (t - t_prev) / (1.0 - t_prev)
        left, right = split_cubic(cur, local_t)
        pieces.append(left)
        cur = right
        t_prev = t
    pieces.append(cur)
    return pieces


def is_subpath_closed(sp, eps=1e-6):
    if len(sp) < 2:
        return False
    p_start = sp[0][1]
    p_end = sp[-1][1]
    return math.hypot(p_start[0] - p_end[0], p_start[1] - p_end[1]) <= eps


def csp_to_cubics_with_meta(csp):
    out = []
    for sp_idx, sp in enumerate(csp):
        n = len(sp)
        if n < 2:
            continue
        closed = is_subpath_closed(sp)
        cubics = []
        for i in range(n - 1):
            p0 = tuple(sp[i][1])
            p1 = tuple(sp[i][2])
            p2 = tuple(sp[i + 1][0])
            p3 = tuple(sp[i + 1][1])
            cubics.append((p0, p1, p2, p3))
        out.append((sp_idx, closed, cubics))
    return out


def cubics_to_csp_subpaths(cubics_list):
    if not cubics_list:
        return []
    sp = []
    c0 = cubics_list[0]
    sp.append([list(c0[0]), list(c0[0]), list(c0[1])])
    for i, c in enumerate(cubics_list):
        if i == len(cubics_list) - 1:
            sp.append([list(c[2]), list(c[3]), list(c[3])])
        else:
            nxt = cubics_list[i + 1]
            sp.append([list(c[2]), list(c[3]), list(nxt[1])])
    return [sp]


def collect_paths(node, acc):
    if isinstance(node, Group):
        for child in node:
            collect_paths(child, acc)
    elif isinstance(node, PathElement):
        acc.append(node)


def split_open_segments(segs, by_seg):
    chains = []
    chain = []
    for seg_idx, c in enumerate(segs):
        ts = by_seg.get(seg_idx, [])
        if not ts:
            chain.append(c)
        else:
            parts = split_cubic_at_params(c, ts)
            chain.append(parts[0])
            chains.append(chain)
            for mid in parts[1:-1]:
                chains.append([mid])
            chain = [parts[-1]]
    if chain:
        chains.append(chain)
    return chains


class CutByPath(inkex.EffectExtension):
    def add_arguments(self, pars):
        pars.add_argument("--tol", type=float, default=0.001, help="Tolleranza intersezione")

    def effect(self):
        selected = list(self.svg.selection.values())
        if len(selected) < 2:
            inkex.errormsg("Seleziona almeno un tracciato oggetto e un tracciato di taglio (ultimo selezionato).")
            return

        cutter_node = selected[-1]
        target_nodes_raw = selected[:-1]

        cutter_paths = []
        collect_paths(cutter_node, cutter_paths)
        if not cutter_paths:
            inkex.errormsg("L'ultimo oggetto selezionato non contiene tracciati.")
            return

        target_paths = []
        for n in target_nodes_raw:
            collect_paths(n, target_paths)

        cutter_ids = {p.get_id() for p in cutter_paths}
        target_paths = [p for p in target_paths if p.get_id() not in cutter_ids]

        if not target_paths:
            inkex.errormsg("Nessun tracciato oggetto valido trovato nella selezione.")
            return

        tol = self.options.tol

        cutter_cubics = []
        for cp in cutter_paths:
            tr = cp.composed_transform()
            csp = cp.path.to_superpath()
            csp.transform(tr)
            for _, _, cubics in csp_to_cubics_with_meta(csp):
                for c in cubics:
                    cutter_cubics.append((c, bbox_cubic(c)))

        for tp in target_paths:
            style = tp.style
            style["fill"] = "none"
            tp.style = style

            doc_tr = tp.composed_transform()
            inv_doc_tr = -doc_tr

            csp = tp.path.to_superpath()
            csp.transform(doc_tr)

            subpaths_meta = csp_to_cubics_with_meta(csp)
            if not subpaths_meta:
                continue

            new_chains = []
            had_cut = False

            for _, closed, segs in subpaths_meta:
                cuts = []
                for seg_idx, c in enumerate(segs):
                    bc = bbox_cubic(c)
                    ts = []
                    for cc, bcc in cutter_cubics:
                        if bbox_overlap(bc, bcc, tol):
                            ts.extend(cubic_intersections(c, cc, tol=tol))
                    for t in dedupe_params(ts, eps=max(1e-5, tol * 0.1)):
                        cuts.append((seg_idx, t))

                if not cuts:
                    new_chains.append(segs)
                    continue

                had_cut = True
                cuts.sort(key=lambda x: (x[0], x[1]))

                if closed:
                    first_seg, _ = cuts[0]
                    rotated = segs[first_seg:] + segs[:first_seg]
                    by_seg = {}
                    for seg_idx, t in cuts:
                        r_idx = (seg_idx - first_seg) % len(segs)
                        by_seg.setdefault(r_idx, []).append(t)
                    for r_idx in by_seg:
                        by_seg[r_idx].sort()

                    pieces_all = []
                    chain = []
                    for r_idx, c in enumerate(rotated):
                        ts = by_seg.get(r_idx, [])
                        if not ts:
                            chain.append(c)
                        else:
                            parts = split_cubic_at_params(c, ts)
                            chain.append(parts[0])
                            pieces_all.append(chain)
                            for mid in parts[1:-1]:
                                pieces_all.append([mid])
                            chain = [parts[-1]]

                    if chain:
                        if pieces_all:
                            pieces_all[0] = chain + pieces_all[0]
                        else:
                            pieces_all.append(chain)

                    new_chains.extend(pieces_all)
                else:
                    by_seg = {}
                    for seg_idx, t in cuts:
                        by_seg.setdefault(seg_idx, []).append(t)
                    for seg_idx in by_seg:
                        by_seg[seg_idx].sort()
                    new_chains.extend(split_open_segments(segs, by_seg))

            if not had_cut:
                continue

            parent = tp.getparent()
            insert_idx = list(parent).index(tp)

            for offset, chain in enumerate(new_chains):
                new_csp = CubicSuperPath(cubics_to_csp_subpaths(chain))
                new_csp.transform(inv_doc_tr)

                new_el = PathElement()
                new_el.path = new_csp.to_path()
                new_el.style = tp.style.copy()
                if tp.transform:
                    new_el.transform = tp.transform
                parent.insert(insert_idx + offset, new_el)

            parent.remove(tp)


if __name__ == "__main__":
    CutByPath().run()
