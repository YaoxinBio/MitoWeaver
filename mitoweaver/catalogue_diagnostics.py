"""Evidence-backed coverage of the bounded catalogue, independent of mixture fitting.

IDs are stable for the same named graph and complete canonical key, not biological locus IDs across graph
renumbering. Group support sums cell counts; unique_reads unions original read IDs and must not be confused
with that sum. A truncated catalogue gives lower bounds on coverage and unresolved 'not seen' counts.
"""
import collections
import csv
import hashlib
import json

from .graph import flip


def _normal(value):
    if isinstance(value, (set, frozenset)):
        return sorted((_normal(x) for x in value), key=lambda x: json.dumps(x, sort_keys=True))
    if isinstance(value, (list, tuple)):
        return [_normal(x) for x in value]
    return value


def _id(kind, key):
    encoded = json.dumps(['mitoweaver-coverage-v1', kind, _normal(key)], separators=(',', ':'), ensure_ascii=False)
    return kind + '_' + hashlib.sha256(encoded.encode()).hexdigest()[:24]


def group_info(group):
    """Lossless identity fields alongside the legacy, human-readable (nonunique) group name."""
    if group[0] == 'J':
        return dict(group_id=_id('G', group), group=group[1], kind='junction', units=[group[1]],
                    near_ports=[], route=[])
    a, near_a, route, near_b, b = group[1]
    return dict(group_id=_id('G', group), group=f'{a}~{b} ({near_a} ... {near_b})', kind='linkage',
                units=[a, b], near_ports=[near_a, near_b], route=[n + o for n, o in route])


def cell_info(cell):
    return dict(cell_id=_id('C', cell), ports=sorted(cell[2]) if cell[0] == 'J' else list(cell[2]))


def measure(observed, passages, min_group, truncated=False):
    """Stream per-circuit passage Counters; no sparse or dense circuit-by-cell matrix is constructed."""
    used = {g: cells for g, cells in observed.items() if sum(map(len, cells.values())) >= min_group}
    observed_cells = {c for cells in used.values() for c in cells}
    group_n, cell_n, examples = collections.Counter(), collections.Counter(), {}
    ncircuits = 0
    for ncircuits, made in enumerate(passages, 1):
        group_n.update({cell[:2] for cell, n in made.items() if n > 0 and cell[:2] in used})
        for cell, n in made.items():
            if n > 0 and cell in observed_cells:
                cell_n[cell] += 1
                examples.setdefault(cell, f'C{ncircuits}')
    unseen_reads, unseen_support = set(), 0
    records = []
    unseen_status = 'not_seen_in_truncated_catalogue' if truncated else 'unpassed'
    for group, cells in used.items():
        info = group_info(group)
        rows = []
        for cell, reads in cells.items():
            covered = cell_n[cell] > 0
            rows.append(dict(cell_info(cell), reads=len(reads), read_ids=sorted(reads),
                             catalogue_circuits=cell_n[cell], example_circuit=examples.get(cell),
                             status='covered' if covered else unseen_status, blocking_reasons=[]))
            if not covered:
                unseen_reads.update(reads)
                unseen_support += len(reads)
        rows.sort(key=lambda row: row['cell_id'])
        records.append(dict(info, reads=sum(map(len, cells.values())), unique_reads=len(set().union(*cells.values())),
                            catalogue_circuits=group_n[group], status='covered' if group_n[group] else unseen_status,
                            observed_cells=len(rows), observed_cells_covered=sum(row['catalogue_circuits'] > 0 for row in rows),
                            cells=rows))
    records.sort(key=lambda row: row['group_id'])
    total_cells = sum(len(row['cells']) for row in records)
    covered_cells = sum(row['observed_cells_covered'] for row in records)
    covered_groups = sum(row['catalogue_circuits'] > 0 for row in records)
    summary = dict(catalogue_status='truncated' if truncated else 'complete' if ncircuits else 'empty',
                   coverage_status='partial' if truncated else 'complete',
                   coverage_groups_total=len(records), coverage_groups_covered=covered_groups,
                   coverage_groups_not_seen=len(records) - covered_groups,
                   coverage_observed_cells_total=total_cells, coverage_observed_cells_covered=covered_cells,
                   coverage_observed_cells_not_seen=total_cells - covered_cells,
                   unpassed_observed_cells=None if truncated else total_cells - covered_cells,
                   unpassed_observed_cell_support=None if truncated else unseen_support,
                   unpassed_observed_unique_reads=None if truncated else len(unseen_reads),
                   coverage_not_seen_cell_support=unseen_support, coverage_not_seen_unique_reads=len(unseen_reads))
    return dict(schema_version=1, id_scope='same named graph and complete canonical group/cell key',
                min_group_cell_support=min_group, catalogue_circuits=ncircuits, summary=summary, groups=records)


def _node(end):
    return end[:-1] if end and end[-1] in 'HT' else None


def _required(group, cell):
    nodes = {item[:-1] for item in group['route']}
    for port in group['near_ports'] + cell['ports']:
        nodes.update(n for end in port.split('>') if (n := _node(end)) is not None)
    return nodes


def _transition_graph(cat):
    """A node-level relaxation: absent cycles here prove absence in the stricter segment walk model."""
    adj = collections.defaultdict(set)
    def edge(a, b):
        adj[a].add(b); adj[b]
        adj[flip(b)].add(flip(a)); adj[flip(a)]
    for segment in cat.segments:
        for m in segment['nodes']:
            adj[m]; adj[flip(m)]
        for a, b in zip(segment['nodes'], segment['nodes'][1:]):
            edge(a, b)
    for a, neighbours in cat.trans.items():
        for b, transition in neighbours.items():
            for option in transition.get('options', [transition]):
                path = [(a[0], '+' if a[1] == 'T' else '-')] + list(option['inner']) + \
                    [(b[0], '+' if b[1] == 'H' else '-')]
                for x, y in zip(path, path[1:]):
                    edge(x, y)
    for path in getattr(getattr(cat, 'variant_plan', None), 'extra_paths', ()):
        for x, y in zip(path, path[1:]):
            edge(x, y)
    # Iterative Kosaraju avoids recursion limits on larger graphs.
    seen, order = set(), []
    for start in sorted(adj):
        if start in seen:
            continue
        seen.add(start); stack = [(start, iter(sorted(adj[start])))]
        while stack:
            v, it = stack[-1]
            nxt = next(it, None)
            if nxt is None:
                order.append(v); stack.pop()
            elif nxt not in seen:
                seen.add(nxt); stack.append((nxt, iter(sorted(adj[nxt]))))
    reverse = collections.defaultdict(set)
    for a, neighbours in adj.items():
        for b in neighbours:
            reverse[b].add(a)
    component_of, components = {}, []
    for start in reversed(order):
        if start in component_of:
            continue
        vertices, pending = set(), [start]
        component_of[start] = None
        while pending:
            v = pending.pop(); vertices.add(v)
            for nxt in reverse[v]:
                if nxt not in component_of:
                    component_of[nxt] = None; pending.append(nxt)
        cid = _id('SCC', sorted(vertices))
        cyclic = len(vertices) > 1 or any(v in adj[v] for v in vertices)
        component = dict(component_id=cid, nodes=sorted(n + o for n, o in vertices), cyclic=cyclic)
        components.append(component)
        for v in vertices:
            component_of[v] = component
    return adj, component_of, dict(
        scope='node-level relaxation of allowed segment/transition paths; a cycle does not prove a bounded circuit',
        nodes=sorted(n + o for n, o in adj),
        edges=sorted([a[0] + a[1], b[0] + b[1]] for a, neighbours in adj.items() for b in neighbours),
        components=sorted(components, key=lambda row: row['component_id']))


def explain(cat, coverage):
    """Only sufficient, inspectable obstructions; association with a tip/variant is never a reason."""
    adj, components, graph = _transition_graph(cat)
    present = {n for n, _ in adj}
    components_by_node = collections.defaultdict(list)
    for (node, _), component in components.items():
        components_by_node[node].append(component)
    kinds = getattr(cat, 'excluded_node_kinds', {})
    excluded = {'bubble': 'variant_excluded', 'tip': 'tip_excluded', 'rare': 'rare_node_excluded'}
    for group in coverage['groups']:
        for cell in group['cells']:
            if cell['catalogue_circuits']:
                continue
            reasons = []
            for node in sorted(_required(group, cell)):
                if node not in present:
                    kind = kinds.get(node)
                    reasons.append(dict(code=excluded.get(kind, 'required_node_not_represented'), proven=True,
                                        required_node=node, chain_kind=kind,
                                        evidence='required by the exact route or event ports, absent from all allowed segment/transition paths'))
                else:
                    comps = components_by_node[node]
                    if not any(c['cyclic'] for c in comps):
                        reasons.append(dict(code='no_closed_walk_in_transition_graph', proven=True, required_node=node,
                                            component_ids=sorted({c['component_id'] for c in comps}),
                                            evidence='neither orientation lies on a cycle even in the relaxed allowed-path graph'))
            cell['blocking_reasons'] = reasons or [dict(code='unknown', proven=False,
                                                       evidence='no sufficient obstruction established; visit bounds and transition reuse have not been relaxed')]
        reason_counts = collections.Counter(reason['code'] for cell in group['cells']
                                             for reason in {r['code']: r for r in cell['blocking_reasons']}.values())
        group['blocking_reason_cell_counts'] = dict(sorted(reason_counts.items()))
    coverage['transition_graph'] = graph
    reason_counts = collections.Counter()
    for group in coverage['groups']:
        reason_counts.update(group['blocking_reason_cell_counts'])
    coverage['summary']['blocking_reason_cell_counts'] = dict(sorted(reason_counts.items()))
    return coverage


def write(coverage, out):
    """Full evidence JSON plus joinable group and observed-cell tables."""
    with open(out + 'catalogue_coverage.json', 'w') as handle:
        json.dump(coverage, handle, indent=2, ensure_ascii=False); handle.write('\n')
    group_fields = ['group_id', 'group', 'kind', 'units', 'near_ports', 'route', 'reads', 'unique_reads',
                    'catalogue_circuits', 'status', 'observed_cells', 'observed_cells_covered', 'blocking_reason_cell_counts']
    cell_fields = ['group_id', 'cell_id', 'ports', 'reads', 'read_ids', 'catalogue_circuits', 'example_circuit',
                   'status', 'blocking_reasons', 'witness_search', 'context_evidence', 'transition_reuse']
    def values(row, fields):
        return {key: json.dumps(value, ensure_ascii=False, separators=(',', ':')) if isinstance(value, (list, dict))
                else '.' if value is None else value for key in fields for value in (row.get(key),)}
    with open(out + 'catalogue_groups.tsv', 'w') as handle:
        writer = csv.DictWriter(handle, fieldnames=group_fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for group in coverage['groups']:
            writer.writerow(values(group, group_fields))
    with open(out + 'catalogue_cells.tsv', 'w') as handle:
        writer = csv.DictWriter(handle, fieldnames=cell_fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for group in coverage['groups']:
            for cell in group['cells']:
                writer.writerow(values(dict(cell, group_id=group['group_id']), cell_fields))


def _zmw(read):
    """PacBio movie/zmw of a read name ('m64.../123/ccs' -> 'm64.../123'); other names are their own molecule"""
    parts = read.split('/')
    return '/'.join(parts[:2]) if len(parts) >= 3 and parts[0].startswith('m') and parts[1].isdigit() else read


def _span(toks, route, outer):
    """(first, last) index of the stretch of a read's node walk from one outer port node to the other through the
    group's route (or, with no route, the shortest stretch holding both outer nodes); None when the read has none"""
    nodes = [t[:-1] for t in toks]
    if route:
        hit = next((i for i in range(len(toks) - len(route) + 1) if toks[i:i + len(route)] == route), None)
        if hit is None:
            return None
        a, b = hit, hit + len(route) - 1
        while a > 0 and nodes[a] not in outer:
            a -= 1
        while b < len(toks) - 1 and nodes[b] not in outer:
            b += 1
        return (a, b) if nodes[a] in outer and nodes[b] in outer else None      # both ends at an outer port node
    want = set(outer)
    best = None
    for i, n in enumerate(nodes):
        if n not in want:
            continue
        for j in range(i + 1, len(nodes)):
            if nodes[j] in want and ({n, nodes[j]} == want or len(want) == 1):
                if best is None or j - i < best[1] - best[0]:
                    best = (i, j)
                break
    return best


def observed_contexts(coverage, paths, mt_reads, out, cat=None):
    """observed_contexts.tsv: every observed cell no catalogue circuit passes, with the local route its reads walk
    (outer port node .. route .. outer port node, the most common of its reads' own paths), what lies beyond on each
    side, reads and PacBio molecules (ZMWs; subreads of one molecule are not independent), and why no circuit passes.
    These are observations the circuit model does not close (codex review, seven reviewed cells): the local route is supported, the molecule's topology is undetermined, no share is estimated.
    closure_block / closure_detail / return_route: the cheapest way back in the whole mt graph and what the reads say
    about each step it needs that the catalogue does not admit (catalogue_closure.py)."""
    from .catalogue_closure import Closure
    closure = Closure(cat, paths, mt_reads) if cat is not None else None
    flip = lambda t: t[:-1] + ('-' if t[-1] == '+' else '+')
    rev = lambda ts: [flip(t) for t in reversed(ts)]
    walks = collections.defaultdict(list)
    for r, path in paths.items():
        if r in mt_reads:
            walks[r.rsplit('#', 1)[0]].append([f'{m[0]}{m[1]}' for m in path if m])
    fields = ['cell_id', 'group_id', 'kind', 'units', 'ports', 'observed_route', 'route_reads', 'reads', 'molecules',
              'left_beyond', 'right_beyond', 'catalogue_status', 'blocking_reasons', 'closure_block', 'reuse_alternative',
              'closure_detail', 'return_route', 'topology', 'share_ref']
    with open(out + 'observed_contexts.tsv', 'w') as handle:
        handle.write('\t'.join(fields) + '\n')
        for group in coverage['groups']:
            route = group.get('route') or []
            for cell in group['cells']:
                if cell['status'] == 'covered':
                    continue
                outer = {port.split('>')[0][:-1] for port in cell['ports']}
                segs, left, right = collections.Counter(), collections.Counter(), collections.Counter()
                for rd in cell['read_ids']:
                    for piece in walks.get(rd, ()):
                        span = _span(piece, route, outer)
                        if span is None:
                            span = _span(rev(piece), route, outer)
                            if span is None:
                                continue
                            toks = rev(piece)
                        else:
                            toks = piece
                        a, b = span
                        seg = tuple(toks[a:b + 1])
                        lb, rb = (toks[a - 1] if a > 0 else 'read_end'), (toks[b + 1] if b + 1 < len(toks) else 'read_end')
                        if not route and rev(list(seg)) < list(seg):     # no route to orient by: one canonical direction
                            seg = tuple(rev(list(seg)))
                            lb, rb = (flip(rb) if rb != 'read_end' else rb), (flip(lb) if lb != 'read_end' else lb)
                        segs[seg] += 1; left[lb] += 1; right[rb] += 1
                        break
                best, n = segs.most_common(1)[0] if segs else ((), 0)
                fmt = lambda c: ','.join(f'{k}:{v}' for k, v in c.most_common(3)) or '.'
                why = closure.explain(list(best)) if closure is not None and best else \
                    dict(closure_block='not_analysed', closure_detail='.', return_route='.', reuse_alternative='.')
                row = [cell['cell_id'], group['group_id'], group['kind'], ','.join(group.get('units', [])),
                       ','.join(cell['ports']), ' '.join(best) or '.', n, cell['reads'],
                       len({_zmw(r) for r in cell['read_ids']}), fmt(left), fmt(right), cell['status'],
                       ','.join(sorted({x['code'] for x in cell.get('blocking_reasons', [])})) or '.',
                       why['closure_block'], why['reuse_alternative'], why['closure_detail'], why['return_route'], 'undetermined', 'NA']
                handle.write('\t'.join(map(str, row)) + '\n')


def run(cat, rows, paths, mt_reads, out, truncated=False):
    from . import shares, catalogue_witness, catalogue_contexts, catalogue_transition_use
    observed, keys = shares.group_reads(paths, mt_reads, cat.member_of, cat.zl, cat.forks)
    passages = (shares._passages(row['nodes'], cat.member_of, cat.zl, cat.forks, keys) for row in rows)
    coverage = explain(cat, measure(observed, passages, shares.MIN_GROUP, truncated=truncated))
    plan = getattr(cat, 'variant_plan', None)
    if plan is not None:
        for locus in plan.loci:
            minor = {item[:-1] for item in locus['minor']}
            locus['affected_cells'] = [dict(group_id=group['group_id'], cell_id=cell['cell_id'], status=cell['status'])
                                      for group in coverage['groups'] for cell in group['cells']
                                      if _required(group, cell) & minor]
    context_graph = catalogue_contexts.explain(cat, coverage, paths, mt_reads)
    catalogue_witness.search(cat, coverage, observed, keys)
    catalogue_transition_use.search(cat, coverage, observed, keys, paths, mt_reads, context_graph)
    catalogue_contexts.write(context_graph, coverage, out)
    write(coverage, out)
    observed_contexts(coverage, paths, mt_reads, out, cat)
    unpassed = [dict((key, value) for key, value in group.items() if key != 'cells')
                for group in coverage['groups'] if group['status'] == 'unpassed']
    unpassed.sort(key=lambda row: (-row['reads'], row['group_id']))
    return dict(coverage['summary'], coverage_file='catalogue_coverage.json',
                coverage_groups_file='catalogue_groups.tsv', coverage_cells_file='catalogue_cells.tsv'), unpassed
