"""Diagnose real-transition single use without changing candidate enumeration or observation counts.

A bounded positive counterexample never proves necessity. The bound reason additionally needs an independent,
complete cap-free single-use search, including cap-within candidates and every concrete option. Any uncertain
search domain, expansion exception or budget stop leaves the reason unknown.
"""
import collections

from . import linkage, shares
from .catalogue_diagnostics import _id, cell_info
from .catalogue_witness import _graph, _evidence, _summarise, _canonical
from .graph import flip

MAX_SEARCH_STATES = 200000


def _concrete(cat, walk):
    if hasattr(cat, 'variant_plan'):
        yield from cat.concrete_options(walk)
    else:
        nodes, transitions = cat.expand(walk)
        yield nodes, transitions, []


def _continuation_order(adj):
    indegree = dict.fromkeys(adj, 0)
    for edges in adj.values():
        for child, key, _ in edges:
            if key is None:
                indegree[child] += 1
    pending = collections.deque(sorted(s for s in adj if not indegree[s]))
    order = []
    while pending:
        state = pending.popleft(); order.append(state)
        for child, key, _ in adj[state]:
            if key is None:
                indegree[child] -= 1
                if not indegree[child]:
                    pending.append(child)
    return order if len(order) == len(adj) else None


def certify_single_use(cat, targets, keys, budget=MAX_SEARCH_STATES):
    """All oriented roots and ordered histories, with no cap filter and no target-dependent pruning."""
    adj = _graph(cat)
    order = _continuation_order(adj)
    meta = dict(scope='all admitted concrete closed walks, visit caps removed, each real unordered transition at most once',
                state_budget=budget, states_examined=0, concrete_candidates_examined=0,
                all_oriented_start_states=True, ordered_histories=True, cap_filter_used=False,
                continuation_topological_order=order, complete=False, matched_cell_ids=[], structural_circuits=[],
                target_cell_ids=sorted(row['cell_id'] for _, row in targets.values()))
    if not targets:
        meta['status'] = 'no_targets'
        return meta
    if order is None:
        meta['status'] = 'incomplete_continuation_cycle'
        return meta
    closed, oriented_closed, concrete_seen, matched = set(), set(), set(), set()
    spent = lambda: meta['states_examined'] + meta['concrete_candidates_examined']
    for initial in sorted(adj):
        stack = [((initial,), frozenset())]
        while stack:
            if spent() >= budget:
                meta['status'] = 'incomplete_budget'
                break
            walk, used = stack.pop(); meta['states_examined'] += 1
            for child, key, _ in adj[walk[-1]]:
                if key is not None and key in used:
                    continue
                if child == initial:
                    # A legacy tied inner representative can differ between the two directions. Structural
                    # reverse canonicalisation is valid for catalogue identity, not for this larger proof domain.
                    oriented = min(walk[k:] + walk[:k] for k in range(len(walk)))
                    if oriented not in oriented_closed:
                        oriented_closed.add(oriented); closed.add(cat._canon(walk))
                        try:
                            for concrete in _concrete(cat, oriented):
                                if spent() >= budget:
                                    meta['status'] = 'incomplete_budget'; break
                                meta['concrete_candidates_examined'] += 1
                                concrete_seen.add(_canonical(concrete[0]))
                                result = _evidence(cat, oriented, keys, targets, concrete, require_excess=False)
                                if result:
                                    matched.update(targets[cell][1]['cell_id'] for cell in result[1])
                        except (ValueError, KeyError, IndexError) as error:
                            meta.update(status='incomplete_concrete_expansion', expansion_error=type(error).__name__ + ': ' + str(error))
                        if 'status' in meta:
                            break
                stack.append((walk + (child,), used | {key} if key is not None else used))
            if 'status' in meta:
                break
        if 'status' in meta:
            break
    meta.update(matched_cell_ids=sorted(matched), structural_circuits=[list(w) for w in sorted(closed)],
                oriented_structural_circuits=[list(w) for w in sorted(oriented_closed)],
                unique_concrete_circuits=len(concrete_seen),
                count_scope='structural_circuits identify rotation/reverse groups; oriented_structural_circuits '
                            'retain both directions; concrete_candidates_examined counts all expansions, '
                            'unique_concrete_circuits deduplicates actual node walks under rotation/reverse')
    if 'status' not in meta:
        meta.update(status='complete', complete=True)
    meta['certificate_id'] = _id('SEARCH', meta)
    return meta


def _reverse(nodes):
    return tuple(flip(node) for node in reversed(nodes))


def _fragments(cat, paths, mt_reads, targets):
    """Observed-event seed examples only. Incompleteness here cannot justify a negative certificate."""
    read_ids = {read for _, row in targets.values() for read in row['read_ids']}
    regions = set(cat.member_of.values())
    strata = shares._StrataKeys(cell[1] for cell in targets if cell[0] == 'L')
    seen = set()
    for read, nodes in paths.items():
        if read not in mt_reads or read.rsplit('#', 1)[0] not in read_ids:
            continue
        events = linkage.events(nodes, cat.member_of, cat.zl, cat.forks)
        for i, a in enumerate(events):
            matches = []
            if ('J', a[0], frozenset([a[1], a[2]])) in targets:
                matches.append(a)
            for j in range(i + 1, len(events)) if strata else ():
                b = events[j]
                length = max(0, b[3] - a[4] - 1)
                if length > strata.max_route:
                    break
                if a[0] == b[0] or b[3] < a[4]:
                    continue
                identity = (a[0], a[2], b[0], b[1], length) if a[0] < b[0] else (b[0], b[1], a[0], a[2], length)
                if identity not in strata.allowed:
                    continue
                route = tuple(nodes[a[4] + 1:b[3]])
                fwd = (a[0], a[2], route, b[1], b[0])
                rev = (b[0], b[1], _reverse(route), a[2], a[0])
                cell = ('L', fwd, (a[1], b[2])) if fwd <= rev else ('L', rev, (b[2], a[1]))
                if cell in targets:
                    matches.append(b)
            for b in matches:
                lo, hi = a[3] - (a[0] in regions), b[4] + (b[0] in regions) + 1
                fragment = tuple(nodes[max(0, lo):min(len(nodes), hi)])
                identity = min(fragment, _reverse(fragment))
                if identity not in seen:
                    seen.add(identity)
                    yield fragment


def _seed(cat, fragment):
    path = list(fragment)
    for major, options in getattr(getattr(cat, 'variant_plan', None), 'external', ()):
        for minor, _ in options:
            for allele, base in ((minor, major), (_reverse(minor), _reverse(major))):
                k = 0
                while k + len(allele) <= len(path):
                    if tuple(path[k:k + len(allele)]) == tuple(allele):
                        path[k + 1:k + len(allele) - 1] = base[1:-1]
                        k += len(base) - 1
                    else:
                        k += 1
    owners = collections.defaultdict(list)
    for i, segment in enumerate(cat.segments):
        for orientation, nodes in (('f', segment['nodes']), ('r', _reverse(segment['nodes']))):
            for offset, node in enumerate(nodes):
                owners[node].append((i, orientation, offset))
    runs = []
    for position, node in enumerate(path):
        options = owners[node]
        if not options:
            continue
        if len(options) != 1:
            return None
        i, orientation, offset = options[0]
        if runs and runs[-1]['state'] == (i, orientation) and runs[-1]['end'] + 1 == position and runs[-1]['last'] + 1 == offset:
            runs[-1].update(end=position, last=offset)
        else:
            runs.append(dict(state=(i, orientation), begin=position, end=position, first=offset, last=offset))
    for a, b in zip(runs, runs[1:]):
        sa, sb = cat.segments[a['state'][0]], cat.segments[b['state'][0]]
        if a['last'] != len(sa['nodes']) - 1 or b['first'] != 0:
            return None
        ea = sa['b' if a['state'][1] == 'f' else 'a']; eb = sb['a' if b['state'][1] == 'f' else 'b']
        t = cat.trans.get(ea, {}).get(eb)
        if t is None or not any(tuple(path[a['end'] + 1:b['begin']]) == tuple(option['inner'])
                                for option in t.get('options', [t])):
            return None
    return tuple(row['state'] for row in runs) or None


def _return_path(adj, start, end):
    previous, pending = {start: None}, collections.deque([start])
    while pending:
        state = pending.popleft()
        if state == end:
            path = [state]
            while previous[path[-1]] is not None:
                path.append(previous[path[-1]])
            return list(reversed(path))
        for child, _, _ in adj[state]:
            if child not in previous:
                previous[child] = state; pending.append(child)
    return None


def counterexamples(cat, paths, mt_reads, targets, keys, budget=MAX_SEARCH_STATES):
    adj, found, checked = _graph(cat), {}, set()
    meta = dict(scope='observed fragment seeds plus shortest allowed-state returns; positive examples only',
                state_budget=budget, seeds_examined=0, concrete_candidates_examined=0, complete=False)
    for fragment in _fragments(cat, paths, mt_reads, targets):
        if meta['seeds_examined'] + meta['concrete_candidates_examined'] >= budget:
            meta['status'] = 'budget_exhausted'; break
        meta['seeds_examined'] += 1
        seed = _seed(cat, fragment)
        if seed is None:
            continue
        back = _return_path(adj, seed[-1], seed[0])
        if back is None:
            continue
        walk = seed[:-1] if len(back) == 1 else seed + tuple(back[1:-1])
        if not walk or walk in checked:
            continue
        checked.add(walk)
        try:
            for concrete in _concrete(cat, walk):
                if meta['seeds_examined'] + meta['concrete_candidates_examined'] >= budget:
                    meta['status'] = 'budget_exhausted'; break
                meta['concrete_candidates_examined'] += 1
                result = _evidence(cat, walk, keys, targets, concrete, require_excess=False, allow_reuse=True)
                if result and result[0]['repeated_transitions']:
                    witness, hit = result
                    witness['observed_seed'] = [n + o for n, o in fragment]
                    for cell in hit:
                        found.setdefault(cell, witness)
        except (ValueError, KeyError, IndexError):
            meta['expansion_exceptions'] = meta.get('expansion_exceptions', 0) + 1
        if len(found) == len(targets):
            meta['status'] = 'targets_satisfied'; break
        if 'status' in meta:
            break
    meta.setdefault('status', 'examples_exhausted')
    return found, meta


def search(cat, coverage, observed, keys, paths, mt_reads, context_graph, budget=MAX_SEARCH_STATES):
    index = {row['cell_id']: (group, row) for group in coverage['groups'] for row in group['cells']}
    targets = {cell: index[cell_info(cell)['cell_id']] for cells in observed.values() for cell in cells
               if cell_info(cell)['cell_id'] in index and not index[cell_info(cell)['cell_id']][1]['catalogue_circuits']
               and not any(reason['proven'] for reason in index[cell_info(cell)['cell_id']][1]['blocking_reasons'])}
    found, positive = counterexamples(cat, paths, mt_reads, targets, keys, budget) if targets else ({}, dict(status='no_targets'))
    # Certifying targets with no positive counterexample would not yield the proposed sufficient reason.
    eligible = {cell: targets[cell] for cell in found}
    if coverage['summary']['catalogue_status'] == 'truncated':
        negative = dict(status='not_certified_truncated_catalogue', complete=False)
    elif context_graph['completeness_guards']:
        negative = dict(status='not_certified_incomplete_origin_inventory', complete=False)
    elif not eligible:
        negative = dict(status='no_reuse_counterexamples', complete=False)
    else:
        negative = certify_single_use(cat, eligible, keys, budget)
    # counterexamples uses the fixed full target set for every replay. Equal canonical node walks have
    # equal hit sets; the first valid repeated-use trace fills that whole set via setdefault. A second
    # structural trace of the same node walk cannot become a new found value under this invariant.
    witnesses = {record['witness_id']: record for record in found.values()}
    coverage['transition_reuse_witnesses'] = sorted(witnesses.values(), key=lambda row: row['witness_id'])
    coverage['transition_use_search'] = dict(single_use=negative, repeated_use_examples=positive)
    from .catalogue_transition_cut import certify
    exhaustive = {cell for cell in eligible if negative['complete'] and
                  eligible[cell][1]['cell_id'] not in negative['matched_cell_ids']}
    # Keep the original exhaustive search record verbatim. A finite cut is a separate certificate,
    # including when that search ended at its budget; an observed single-use witness rules a cut out.
    pending = {cell: targets[cell] for cell in eligible if cell not in exhaustive and
               targets[cell][1]['cell_id'] not in negative.get('matched_cell_ids', ())}
    cuts = certify(context_graph, coverage, pending, found)
    proven = 0
    for cell, (_, row) in targets.items():
        witness = found.get(cell)
        if witness is None:
            row['transition_reuse'] = dict(status='no_counterexample_found', proven=False)
            continue
        cut = cuts.get(cell)
        certified = cell in exhaustive or cut is not None
        kind = 'directional_cut' if cut else 'exhaustive_search'
        certificate_id = cut['certificate_id'] if cut else negative.get('certificate_id')
        row['transition_reuse'] = dict(status='certified_bound' if certified else 'counterexample_only', proven=certified,
                                      witness_id=witness['witness_id'], certificate_id=certificate_id, certificate_kind=kind)
        if cut:
            row['transition_reuse']['physical_transition'] = cut['physical_transition']
        if certified:
            proven += 1
            row['blocking_reasons'] = [dict(code='single_use_transition_bound', proven=True,
                witness_id=witness['witness_id'], certificate_id=certificate_id, certificate_kind=kind,
                **(dict(physical_transition=cut['physical_transition']) if cut else {}),
                evidence='both one-direction relaxations exclude a required junction; an exact supported counterexample repeats the same physical key' if cut else
                         'complete cap-free single-use search has no exact-cell witness; a supported closed counterexample requires repeated real transitions')]
    coverage['summary'].update(transition_reuse_bound_cells=proven, transition_reuse_witnesses=len(witnesses),
                               transition_cut_bound_cells=len(cuts), transition_cut_certificates=len(coverage['transition_cut_certificates']))
    _summarise(coverage)
    return coverage
