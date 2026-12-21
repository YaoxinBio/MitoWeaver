"""Catalogue of closed walks (sub-conformations) from the graph and the pairings the reads show.

No projection and no coverage enter here. Built from:
  segments     structural chains outside the repeat regions (junctions.structure), split at supported direct
               links to their internal ends; a segment is walked end to end. The new cuts are continuations
               of the same chain, not extra copy contexts or junction passages.
  transitions  how one segment end continues into another, each seen in >= MIN_PAIR mt reads:
               through a repeat region by one of its read pairings (entry port -> exit port; the members in
               between use the most common member path, or individually supported concrete allele options), or by a direct link
               (a zero-length junction, a long-branch fork, or any other link of the mt layer).
  visits       each piece inherits its original structural chain's visit bound, recomputed from the major
               transitions at the original ends (a single-copy segment next to a locked junction: 1; a rare
               pairing may be used but does not add a copy context). Each transition is used at most once
               (a region pairing is one copy context); continuations at artificial cuts may be used on each visit.
Every closed walk within these bounds is listed once (rotation / reverse complement), up to MAX_CIRCUITS.
Local allele paths share their structural walk's contexts. Their concrete combinations retain original observed
event identities, are bounded and deduplicated after expansion, and do not imply whole-molecule allele phase.
Labels per circuit:
  layer        transitions that are minor (reads < MINOR_CUT of the reads at the smaller of its two ends).
  phase        for each two consecutive junction passages (region, Z, fork) the circuit makes, the linkage
               stratum of that route (linkage.pairs): phased = mt reads made both choices; zero = the stratum
               has reads but none made this combination (its expected count under independence is added
               up over the circuit); untestable = no reads took that route. A circuit is contradicted when
               its zero cells together expected >= EXPECT_MIN reads (P(all zero) < 1 %). Kept and marked.
  long_stems   long branches whose whole stem the circuit walks: the pairing across such a stem is not
               measured by any read.
  compound     the circuit walks some segment twice in the same direction: cut there it is two smaller circuits
               of the catalogue using the same transitions, so no read tells it from the pair (with a direct long
               stem this includes the master circle: master and subcircles are not told apart there).
Molar share (shares.py, circuits only): a reference value (share_ref: the maximum likelihood of the reads over the
circuits; fit = how far the circuits are from the reads, reported, not a gate).
"""
import collections
import itertools
import json

from .graph import flip, spell as graph_spell
from .junctions import _end_in, _end_out, _other, structure
from . import linkage

MIN_PAIR = 3
MINOR_CUT = 0.20
EXPECT_MIN = 4.6
MAX_CIRCUITS = 200000


def _flip_seq(nodes):
    return [flip(m) for m in reversed(nodes)]


def _split_segments(g, chains, nb, extra_ports=()):
    """Expose supported direct-link ports, leaving ordinary chain edges compressed unless a port needs them."""
    retained = {m[0] for c in chains for m in c['nodes']}
    within = {frozenset([(x[0], _end_out(x)), (y[0], _end_in(y))])
              for c in chains for x, y in zip(c['nodes'], c['nodes'][1:])}
    ports = {e for e, neighbours in nb.items() if e[0] in retained
             for o, n in neighbours.items() if o[0] in retained and n >= MIN_PAIR and frozenset([e, o]) not in within}
    ports.update(extra_ports)
    segments, owners, continuations = [], [], set()
    for owner, c in enumerate(chains):
        cuts = [0]
        for k, (x, y) in enumerate(zip(c['nodes'], c['nodes'][1:]), 1):
            a, b = (x[0], _end_out(x)), (y[0], _end_in(y))
            if a in ports or b in ports:
                cuts.append(k)
                continuations.add(frozenset([a, b]))
        cuts.append(len(c['nodes']))
        for lo, hi in zip(cuts, cuts[1:]):
            nodes = c['nodes'][lo:hi]
            segments.append(dict(c, nodes=nodes, a=(nodes[0][0], _end_in(nodes[0])),
                                 b=(nodes[-1][0], _end_out(nodes[-1])), bp=sum(g.length(m[0]) for m in nodes)))
            owners.append(owner)
    return segments, owners, continuations


def _contains_stem(nodes, stem):
    """A complete stem, in either orientation, including one straddling the circuit's arbitrary start."""
    if len(stem) > len(nodes):
        return False
    ring = nodes + nodes[:len(stem) - 1]
    for oriented in (list(stem), _flip_seq(stem)):
        if any(ring[k:k + len(stem)] == oriented for k, m in enumerate(nodes) if m == oriented[0]):
            return True
    return False


def _region_paths(paths, mt_reads, region_of):
    """Complete outside-to-outside read paths, in both orientations, with original-read identity."""
    inner = collections.defaultdict(lambda: collections.defaultdict(set))
    for read, path in paths.items():
        if read not in mt_reads:
            continue
        rd, x = read.rsplit('#', 1)[0], 0
        while x < len(path):
            rid = region_of.get(path[x][0])
            if rid is None:
                x += 1; continue
            y = x
            while y + 1 < len(path) and region_of.get(path[y + 1][0]) == rid:
                y += 1
            if x > 0 and y + 1 < len(path):
                a, b = path[x - 1], path[y + 1]
                ea, eb = (a[0], _end_out(a)), (b[0], _end_in(b))
                inner[rid, ea, eb][tuple(path[x:y + 1])].add(rd)
                inner[rid, eb, ea][tuple(_flip_seq(path[x:y + 1]))].add(rd)
            x = y + 1
    return inner


class Catalogue:
    def __init__(self, g, paths, mt_reads, regions, zero, long_branches):
        self.g = g
        nb, snb, chains = structure(g, paths, mt_reads)
        self.excluded_node_kinds = {m[0]: c['kind'] for c in chains if c['kind'] in ('tip', 'rare', 'bubble')
                                   for m in c['nodes']}
        members = {n for r in regions for n in r['members']}
        region_of = {n: r['id'] for r in regions for n in r['members']}
        from .catalogue_variants import Plan
        self.variant_plan = Plan(g, nb, snb, chains, paths, mt_reads, region_of, MIN_PAIR)
        self.structural_member_of = self.variant_plan.structural_member_of
        chains = [c for c in chains if c['kind'] not in ('tip', 'rare', 'bubble') and
                  not any(m[0] in members for m in c['nodes'])]
        original_ends = {e for c in chains for e in (c['a'], c['b'])}
        retained = {n for c in chains for n, _ in c['nodes']}
        # The structural member map admits sequence options; the observed member map below stays original.
        inner = _region_paths(paths, mt_reads, self.structural_member_of)
        concrete, extra_ports = {}, set()
        for (rid, ea, eb), ways in inner.items():
            if rid not in self.variant_plan.regions:
                continue
            options, record = self.variant_plan.expanded_context(rid, ea, eb, ways)
            concrete[rid, ea, eb] = options, record
            if ea[0] not in retained or eb[0] not in retained:
                record['status'] = 'outside_endpoint_excluded'
                record['excluded_ends'] = [''.join(e) for e in (ea, eb) if e[0] not in retained]
            elif options:
                extra_ports.update([ea, eb])
        self.segments, owners, continuations = _split_segments(g, chains, nb, extra_ports)
        self.seg_of_end = {}
        for i, c in enumerate(self.segments):
            self.seg_of_end[c['a']] = (i, 'a'); self.seg_of_end[c['b']] = (i, 'b')
        zlink = {frozenset(k): z['id'] for z in zero for k in z['pairs']}
        fork = {b['fork']: b['id'] for b in long_branches}
        self.stem_of = {}
        self._split_stems = collections.defaultdict(list)
        for b in long_branches:
            for owner, c in enumerate(chains):
                if {c['a'], c['b']} == {b['fork'], b['stem']}:
                    pieces = [i for i, parent in enumerate(owners) if parent == owner]
                    if len(pieces) == 1:
                        self.stem_of.setdefault(pieces[0], []).append(b['id'])
                    else:
                        self._split_stems[tuple(c['nodes'])].append(b['id'])
        # direct links between segment ends
        trans = collections.defaultdict(dict)            # end -> {end: dict(reads, unit, inner)}
        for e1, v in nb.items():
            if e1 not in self.seg_of_end:
                continue
            for e2, n in v.items():
                if e2 in self.seg_of_end and n >= MIN_PAIR:
                    unit = zlink.get(frozenset([e1, e2])) or fork.get(e1) or fork.get(e2)
                    trans[e1][e2] = dict(reads=n, unit=unit, inner=())
                    if frozenset([e1, e2]) in continuations:
                        trans[e1][e2]['continuation'] = True
        # A conflicting new owner cannot invalidate an old, supported path. Reproduce the original policy
        # from the original observation map and original region ports, including its explicit legacy ambiguity.
        legacy = {a: dict(v) for a, v in trans.items()}
        legacy_owners, proposed_owners = collections.defaultdict(list), collections.defaultdict(list)
        for a, neighbours in legacy.items():
            for b, t in neighbours.items():
                if a <= b:
                    record = dict(source='direct', unit=t['unit'], reads=t['reads'], inner=[],
                                  continuation=bool(t.get('continuation')))
                    legacy_owners[frozenset([a, b])].append(record)
                    proposed_owners[frozenset([a, b])].append(record)
        legacy_inner = _region_paths(paths, mt_reads, region_of) if self.variant_plan.regions else inner
        for (rid, ea, eb), ways in legacy_inner.items():
            if ea not in original_ends or eb not in original_ends:
                continue
            reads = set().union(*ways.values())
            if len(reads) >= MIN_PAIR:
                best = max(ways.items(), key=lambda kv: (len(kv[1]), kv[0]))[0]
                legacy.setdefault(ea, {})[eb] = dict(reads=len(reads), unit=rid, inner=best)
                if ea <= eb:
                    legacy_owners[frozenset([ea, eb])].append(dict(source='region', unit=rid, reads=len(reads),
                              read_ids=sorted(reads), inner=[n + o for n, o in best]))
        for (rid, ea, eb), ways in inner.items():
            if ea <= eb and ea in self.seg_of_end and eb in self.seg_of_end:
                reads = set().union(*ways.values())
                if len(reads) >= MIN_PAIR:
                    proposed_owners[frozenset([ea, eb])].append(dict(source='region', unit=rid, reads=len(reads),
                          read_ids=sorted(reads), options=[dict(inner=[n + o for n, o in path], reads=len(rds))
                                                         for path, rds in sorted(ways.items())]))
        # One outside-pair copy context may have several independently supported sequence options.
        conflicts = set()
        for (rid, ea, eb), ways in inner.items():
            expanded = (rid, ea, eb) in concrete
            if expanded:
                options, record = concrete[rid, ea, eb]
                if record['status'] != 'represented':
                    continue
            elif ea not in original_ends or eb not in original_ends:
                continue
            n = len(set().union(*ways.values()))
            if n < MIN_PAIR:
                continue
            best = max(ways.items(), key=lambda kv: (len(kv[1]), kv[0]))[0]
            transition = dict(reads=n, unit=rid, inner=best)
            if expanded:
                best = max(options, key=lambda option: (option['reads'], option['inner']))
                transition.update(inner=best['inner'], options=options, context_id=record['context_id'],
                                  variant_expanded=True)
            pair = frozenset([ea, eb])
            previous = trans.get(ea, {}).get(eb)
            if pair in conflicts or (previous is not None and previous['unit'] != rid and
                                     (expanded or previous.get('variant_expanded'))):
                # The single-context representation cannot silently alias distinct regions or a direct link.
                if pair not in conflicts:
                    a, b = min(ea, eb), max(ea, eb)
                    saved = legacy.get(a, {}).get(b)
                    self.variant_plan.context_conflicts.append(dict(ends=[''.join(a), ''.join(b)],
                         status='new_expansions_unresolved', reason='ambiguous_context_ownership',
                         baseline_legacy_ambiguous=len(legacy_owners[pair]) > 1,
                         baseline_choice=None if saved is None else dict(unit=saved['unit'], reads=saved['reads'],
                                      inner=[n + o for n, o in saved['inner']], continuation=bool(saved.get('continuation'))),
                         baseline_owners=legacy_owners[pair], proposed_owners=proposed_owners[pair]))
                conflicts.add(pair)
                for a, b in ((ea, eb), (eb, ea)):
                    if b in legacy.get(a, {}):
                        trans[a][b] = dict(legacy[a][b])
                    else:
                        trans.get(a, {}).pop(b, None)
                for item in self.variant_plan.contexts:
                    if frozenset(item['ends']) == frozenset([''.join(ea), ''.join(eb)]):
                        item['status'] = 'ambiguous_context_ownership'
                if expanded:
                    record['status'] = 'ambiguous_context_ownership'
                continue
            trans[ea][eb] = transition
        self.trans = trans
        load = {e: sum(t['reads'] for t in v.values()) for e, v in trans.items()}
        for e1, v in trans.items():
            for e2, t in v.items():
                t['minor'] = not t.get('continuation', False) and \
                    t['reads'] < MINOR_CUT * min(load.get(e1, 0) or 1, load.get(e2, 0) or 1)
        # Count current, real copy contexts at the unsplit chain's ends. An artificial cut must not lower
        # a repeat's cap to one; genuine newly exposed links can change end loads and major/minor status.
        major = lambda e: sum(not t['minor'] and not t.get('continuation', False) for t in trans.get(e, {}).values())
        chain_cap = {i: max(1, min(major(c['a']), major(c['b']))) for i, c in enumerate(chains)}
        self.cap = {i: chain_cap[owner] for i, owner in enumerate(owners)}
        self.strata = linkage.pairs(paths, mt_reads, region_of, {frozenset(k): z['id'] for z in zero for k in z['pairs']},
                                    {b['id']: b['fork'] for b in long_branches})
        self.member_of, self.zl, self.forks = region_of, {frozenset(k): z['id'] for z in zero for k in z['pairs']}, \
            {b['id']: b['fork'] for b in long_branches}

    def seg_bp(self, i):
        c = self.segments[i]
        L = sum(self.g.length(m[0]) for m in c['nodes'])
        return L - sum(self.g.links[(x, y)]['ov'] for x, y in zip(c['nodes'], c['nodes'][1:]) if (x, y) in self.g.links)

    def enumerate(self, max_layer=None):
        """closed walks as tuples of (segment, 'f'|'r') in canonical form; with max_layer, only those using at most
        that many minor transitions (the circuit's layer)"""
        found, truncated = set(), False
        for s0 in range(len(self.segments)):
            start_in = self.segments[s0]['a']
            stack = [(((s0, 'f'),), collections.Counter({s0: 1}), frozenset(), 0)]
            while stack:
                walk, used, tused, nminor = stack.pop()
                i, o = walk[-1]
                c = self.segments[i]
                out_end = c['b'] if o == 'f' else c['a']
                for nxt_end, t in sorted(self.trans.get(out_end, {}).items()):
                    key = None if t.get('continuation') else frozenset([out_end, nxt_end])
                    if key is not None and key in tused:
                        continue
                    m2 = nminor + bool(t['minor'])
                    if max_layer is not None and m2 > max_layer:
                        continue
                    j, side = self.seg_of_end[nxt_end]
                    oj = 'f' if side == 'a' else 'r'
                    if j == s0 and nxt_end == start_in:     # back at the start: a circuit; walk on if s0 may be
                        found.add(self._canon(walk))           # visited again (else a compound circuit whose doubled
                        if len(found) >= MAX_CIRCUITS:         # segment has the lowest index was never listed)
                            return found, True
                    if j < s0 or used[j] >= self.cap[j]:
                        continue
                    u2 = used.copy(); u2[j] += 1
                    stack.append((walk + ((j, oj),), u2, tused | {key} if key is not None else tused, m2))
        return found, truncated

    def _canon(self, walk):
        rev = tuple((i, 'r' if o == 'f' else 'f') for i, o in reversed(walk))
        best = None
        for w in (tuple(walk), rev):
            for k in range(len(w)):
                r = w[k:] + w[:k]
                if best is None or r < best:
                    best = r
        return best

    def expand(self, walk, choices=None):
        """node walk (oriented nodes) and the transitions used, around the circuit"""
        nodes, used = [], []
        for k, (i, o) in enumerate(walk):
            c = self.segments[i]
            nodes += list(c['nodes']) if o == 'f' else _flip_seq(list(c['nodes']))
            out_end = c['b'] if o == 'f' else c['a']
            j, oj = walk[(k + 1) % len(walk)]
            cj = self.segments[j]
            in_end = cj['a'] if oj == 'f' else cj['b']
            t = self.trans[out_end][in_end]
            if choices is not None and choices[k] is not None:
                option = t['options'][choices[k]]
                t = dict(t, inner=option['inner'], option_id=option['option_id'], option_reads=option['reads'])
            used.append((out_end, in_end, t))
            nodes += list(t['inner'])
        return nodes, used

    def annotate(self, walk, concrete=None):
        structural_nodes, structural_used = self.expand(walk)
        nodes, used = concrete if concrete is not None else (structural_nodes, structural_used)
        ring = nodes + nodes[:1]                        # circular sequence length: nodes minus the overlaps between them
        bp = sum(self.g.length(m[0]) for m in nodes) - sum(self.g.links[(x, y)]['ov'] for x, y in zip(ring, ring[1:])
                                                           if (x, y) in self.g.links)
        minor = [(t['unit'] or 'link', f'{a[0]}{a[1]}>{b[0]}{b[1]}') for a, b, t in used if t['minor']]
        # phase: events along the circuit read twice around, consecutive pairs starting in the first lap
        lap = len(nodes)
        ev = linkage.events(nodes + nodes, self.member_of, self.zl, self.forks)
        ev = [e for e in ev if e[3] < 2 * lap]
        phase = collections.Counter()
        for e1, e2 in zip(ev, ev[1:]):
            if e1[3] >= lap or e1[0] == e2[0] or e2[3] < e1[4]:
                continue
            route = tuple((nodes + nodes)[e1[4] + 1:e2[3]])
            fwd = (e1[0], e1[2], route, e2[1], e2[0])
            rev = (e2[0], e2[1], linkage._flip_path(route), e1[2], e1[0])
            key, cell = (fwd, (e1[1], e2[2])) if fwd <= rev else (rev, (e2[2], e1[1]))
            cells = self.strata.get(key)
            if not cells:
                phase['untestable'] += 1; continue
            if cells.get(cell):
                phase['phased'] += 1; continue
            n = sum(len(s) for s in cells.values())
            fa = sum(len(s) for (a, b), s in cells.items() if a == cell[0])
            fb = sum(len(s) for (a, b), s in cells.items() if b == cell[1])
            phase['zero'] += 1
            phase['expected'] += fa * fb / n if n else 0.0
        stems = sorted({s for i, _ in walk for s in self.stem_of.get(i, ())} |
                       {s for stem, ids in self._split_stems.items() if _contains_stem(structural_nodes, stem) for s in ids})
        compound = len(set(walk)) < len(walk)             # a segment walked twice the same way: two smaller circuits
        return dict(bp=bp, compound=compound, segments=len(walk), passages=sum(1 for e in ev if e[3] < lap), layer=len(minor),
                    minor=minor, phased=phase['phased'], zero=phase['zero'], zero_expected=phase['expected'],
                    contradicted=phase['expected'] >= EXPECT_MIN, untestable=phase['untestable'], long_stems=stems,
                    nodes=nodes)

    def structural_key(self, walk):
        """Canonical physical segment/context trace, independent of local sequence-option choices."""
        from .catalogue_diagnostics import _id
        reverse = tuple((i, 'r' if o == 'f' else 'f') for i, o in reversed(walk))
        traces = []
        for oriented in (walk, reverse):
            trace = []
            for k, (i, o) in enumerate(oriented):
                segment = self.segments[i]
                nodes = segment['nodes'] if o == 'f' else _flip_seq(segment['nodes'])
                end = segment['b'] if o == 'f' else segment['a']
                j, oj = oriented[(k + 1) % len(oriented)]
                other = self.segments[j]['a' if oj == 'f' else 'b']
                transition = self.trans[end][other]
                trace.append((tuple(nodes), end, other, transition['unit'] or '', bool(transition.get('continuation'))))
            trace = tuple(trace)
            traces.extend(trace[k:] + trace[:k] for k in range(len(trace)))
        return _id('SC', min(traces))

    def concrete_options(self, walk):
        """Yield concrete paths lazily; option choices do not add transition/segment visit contexts."""
        _, used = self.expand(walk)
        options = [range(len(t['options'])) if 'options' in t else (None,) for _, _, t in used]
        for choice in itertools.product(*options):
            nodes, transitions = self.expand(walk, choice)
            selected = [dict(context_id=t['context_id'], option_id=t['option_id'], reads=t['option_reads'])
                        | dict(ends=[''.join(a), ''.join(b)], inner=[n + o for n, o in t['inner']])
                        for a, b, t in transitions if 'option_id' in t]
            for actual, external in self.variant_plan.lift(nodes):
                yield actual, transitions, selected + external

    def layered_rows(self):
        """concrete_rows, and when they pass MAX_CIRCUITS: all circuits of layers 0..L for the largest L they fit in
        (a truncated listing stops wherever its search order happens to be, so even layer 0 could be incomplete:
        msh1 mutants, 200,000 circuits, layer 0 = 0). -> rows, truncated, complete_through_layer (None: all layers;
        -1: not even layer 0 fits, rows = the truncated listing of layer 0)."""
        base = list(self.variant_plan.ownership_conflicts)
        rows, truncated = self.concrete_rows()
        if not truncated:
            return rows, False, None
        best, best_conflicts, layer = None, None, 0
        while True:
            self.variant_plan.ownership_conflicts[:] = base
            r, t = self.concrete_rows(max_layer=layer)
            if t:
                break
            best, best_conflicts = r, list(self.variant_plan.ownership_conflicts)
            layer += 1
        if best is None:                                  # layer 0 alone is past the limit
            return r, True, -1
        self.variant_plan.ownership_conflicts[:] = best_conflicts
        return best, True, layer - 1

    def concrete_rows(self, max_layer=None):
        """Unique concrete paths, with the same finite limit and an explicit structural identity for every row."""
        from .catalogue_witness import _canonical
        walks, truncated = self.enumerate(max_layer)
        rows, conflicting = {}, set()
        for walk in sorted(walks):
            structural_key = self.structural_key(walk)
            for nodes, transitions, choices in self.concrete_options(walk):
                missing = [(a, b) for a, b in zip(nodes, nodes[1:] + nodes[:1]) if (a, b) not in self.g.links]
                if missing:
                    raise ValueError('concrete catalogue path uses missing physical graph edges: ' +
                                     ', '.join(a[0] + a[1] + '->' + b[0] + b[1] for a, b in missing))
                key = _canonical(nodes)
                if key in conflicting:
                    continue
                if key in rows:
                    if rows[key]['structural_key'] != structural_key:
                        self.variant_plan.ownership_conflicts.append(dict(node_walk=[n + o for n, o in key],
                             structural_keys=sorted([rows[key]['structural_key'], structural_key]),
                             reason='ambiguous_concrete_structural_ownership'))
                        del rows[key]; conflicting.add(key)
                    continue
                row = self.annotate(walk, concrete=(nodes, transitions))
                rows[key] = dict(row, walk=walk, structural_key=structural_key, variant_choices=choices)
                if len(rows) >= MAX_CIRCUITS:
                    return sorted(rows.values(), key=lambda r: (r['layer'], -r['bp'], r['walk'], r['nodes'])), True
        return sorted(rows.values(), key=lambda r: (r['layer'], -r['bp'], r['walk'], r['nodes'])), truncated


def spell(g, nodes):
    """circular sequence of a node walk (overlaps between consecutive nodes removed, including the wrap)"""
    ov = lambda x, y: g.links[(x, y)]['ov'] if (x, y) in g.links else 0
    ring = nodes + nodes[:1]
    return graph_spell([g.oriented(m) for m in nodes], [ov(x, y) for x, y in zip(ring, ring[1:])], circular=True)


def build(g, paths, mt_reads, regions, zero, long_branches, out):
    """circuits.tsv / circuits.fa (columns in COLUMNS.md) -> summary"""
    cat = Catalogue(g, paths, mt_reads, regions, zero, long_branches)
    rows, truncated, through = cat.layered_rows()
    from . import shares, catalogue_diagnostics
    coverage, unpassed = catalogue_diagnostics.run(cat, rows, paths, mt_reads, out, truncated=truncated)
    # no reference share over a truncated catalogue: a mixture of some of the circuits refers to nothing (msh1 mutant
    # case M: 200,000 circuits, the fit ran > 4 h and would have been meaningless)
    sh = shares.run(cat, rows, paths, mt_reads) if rows and not truncated else dict(fit=None, reference=[None] * len(rows))
    priors, classes = sh.get('reference_prior', [None] * len(rows)), sh.get('reference_class', [None] * len(rows))
    class_sizes = sh.get('reference_class_size', [None] * len(rows))
    structure_classes = sh.get('reference_structure_classes', [None] * len(rows))
    fmt = lambda x: '.' if x is None else f'{x:.4f}'
    with open(out + 'circuits.tsv', 'w') as f:
        f.write('circuit\tbp\tlayer\tcompound\tlong_stems\tshare_ref\tsegments\tjunction_passages\tphased\tuntestable'
                '\tzero\tzero_expected\tcontradicted\tminor_transitions\tnode_walk'
                '\tstructural_key\tshare_prior\tshare_class\tshare_class_size\tshare_structure_classes\tvariant_choices\n')
        for k, r in enumerate(rows):
            f.write(f"C{k + 1}\t{r['bp']}\t{r['layer']}\t{int(r['compound'])}\t{','.join(r['long_stems']) or '.'}\t"
                    f"{fmt(sh['reference'][k])}\t{r['segments']}\t{r['passages']}\t{r['phased']}\t{r['untestable']}\t"
                    f"{r['zero']}\t{r['zero_expected']:.2f}\t{int(r['contradicted'])}\t"
                    f"{','.join(f'{u}:{p}' for u, p in r['minor']) or '.'}\t{','.join(m[0] + m[1] for m in r['nodes'])}\t"
                    f"{r['structural_key']}\t{'.' if priors[k] is None else format(priors[k], '.17g')}\t{classes[k] or '.'}\t"
                    f"{class_sizes[k] or '.'}\t{structure_classes[k] or '.'}\t"
                    f"{json.dumps(r['variant_choices'], separators=(',', ':'))}\n")
    with open(out + 'circuits.fa', 'w') as f:                  # layer 0 only; any other: python -m mitoweaver.catalogue
        for k, r in enumerate(rows):
            if r['layer'] == 0:
                f.write(f">C{k + 1} bp={r['bp']} layer=0 compound={int(r['compound'])} structural_key={r['structural_key']}\n"
                        f"{spell(g, r['nodes'])}\n")
    by_layer = collections.Counter(r['layer'] for r in rows)
    structures = {r['structural_key']: r for r in rows}
    structural_by_layer = collections.Counter(r['layer'] for r in structures.values())
    structure_reference = {row['structural_key']: row['share_ref'] for row in sh.get('structural_reference', [])}
    structure_sizes = collections.Counter(r['structural_key'] for r in rows)
    with open(out + 'catalogue_structures.tsv', 'w') as handle:
        handle.write('structural_key\tlayer\tconcrete_paths\tshare_ref\tcount_status\n')
        for key, row in sorted(structures.items()):
            handle.write(f"{key}\t{row['layer']}\t{structure_sizes[key]}\t{fmt(structure_reference.get(key))}\t"
                         f"{'complete' if not truncated or row['layer'] <= through else 'seen_in_truncated_catalogue'}\n")
    with open(out + 'catalogue_variants.json', 'w') as handle:
        json.dump(cat.variant_plan.ledger(), handle, indent=2); handle.write('\n')
    # segments no circuit of major pairings only contains: present in the sample, but every closed walk
    # through them needs a rare pairing
    on0 = {m[0] for r in rows if r['layer'] == 0 for m in r['nodes']}
    on_any = {m[0] for r in rows for m in r['nodes']}
    off0 = [i for i, c in enumerate(cat.segments) if not any(m[0] in on0 for m in c['nodes'])]
    tr = {frozenset([e1, e2]): t for e1, v in cat.trans.items() for e2, t in v.items() if not t.get('continuation')}
    return dict(circuits=len(rows), truncated=truncated, max_circuits=MAX_CIRCUITS, segments=len(cat.segments),
                concrete_circuits=len(rows), structural_circuits=len(structures),
                concrete_by_layer={str(k): v for k, v in sorted(by_layer.items())},
                structural_by_layer={str(k): v for k, v in sorted(structural_by_layer.items())},
                circuit_count_status='complete' if not truncated else f'complete_through_layer_{through}' if through >= 0
                else 'seen_in_truncated_catalogue', complete_through_layer=None if not truncated else through,
                structural_catalogue_file='catalogue_structures.tsv',
                share_reference_prior_mode=sh.get('reference_prior_mode'), structural_shares=sh.get('structural_reference', []),
                transitions_major=sum(1 for t in tr.values() if not t['minor']),
                transitions_minor=sum(1 for t in tr.values() if t['minor']),
                by_layer={str(k): v for k, v in sorted(by_layer.items())},
                compound=sum(1 for r in rows if r['compound']),
                with_long_stem=sum(1 for r in rows if r['long_stems']),
                contradicted=sum(1 for r in rows if r['contradicted']),
                share_fit=sh.get('fit'), share_skipped='catalogue truncated' if truncated else 'no circuits' if not rows else None,
                share_groups_used=None if truncated else coverage['coverage_groups_total'],
                share_groups_unpassed=None if truncated else coverage['coverage_groups_not_seen'], share_unpassed_groups=unpassed,
                segments_off_layer0=[dict(nodes=','.join(m[0] + m[1] for m in cat.segments[i]['nodes']), bp=cat.seg_bp(i),
                                          in_higher_layer=any(m[0] in on_any for m in cat.segments[i]['nodes']))
                                     for i in off0], **coverage, **cat.variant_plan.summary())


def main(argv=None):
    """mw circuit OUT C12 [C40 ...] > circuits.fa: the sequences of any circuits of a run
    (circuits.fa holds layer 0 only)"""
    import argparse, csv, sys
    from .graph import UFG, read_gfa
    ap = argparse.ArgumentParser(prog='mw circuit', description=main.__doc__)
    ap.add_argument('out'); ap.add_argument('circuit', nargs='+')
    a = ap.parse_args(argv)
    d = a.out.rstrip('/') + '/'
    seq, links, _ = read_gfa(d + 'mt_graph.gfa', link_tag='EC')
    g = UFG(seq, links)
    rows = {r['circuit']: r for r in csv.DictReader(open(d + 'circuits.tsv'), delimiter='\t')}
    for c in a.circuit:
        r = rows[c]
        nodes = [(x[:-1], x[-1]) for x in r['node_walk'].split(',')]
        sys.stdout.write(f">{c} bp={r['bp']} layer={r['layer']} compound={r['compound']}\n{spell(g, nodes)}\n")


if __name__ == '__main__':
    main()
