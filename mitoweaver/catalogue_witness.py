"""Closed-walk counterexamples to visit caps, never candidates for catalogue shares.

Only the visit caps are relaxed. Real transitions keep their undirected single-use identity and support rules;
artificial continuations are reusable, with a conservative guard against continuation-only loops. Ordered path
histories are not merged: identical edge sets can make different exact linkage routes.
"""
import collections

from .catalogue import MIN_PAIR
from .catalogue_diagnostics import _id, _required, cell_info
from .graph import flip
from .shares import _passages

MAX_SEARCH_STATES = 100000


def _graph(cat):
    """Directed segment-entry states; reverse traversal is a different state but the same real edge key."""
    adj = {}
    for i, segment in enumerate(cat.segments):
        for orientation in ('f', 'r'):
            end = segment['b'] if orientation == 'f' else segment['a']
            edges = []
            for next_end, transition in sorted(cat.trans.get(end, {}).items()):
                j, side = cat.seg_of_end[next_end]
                key = None if transition.get('continuation') else frozenset([end, next_end])
                edges.append(((j, 'f' if side == 'a' else 'r'), key, transition))
            adj[i, orientation] = edges
    return adj


def _components(adj):
    """Iterative directed SCCs; this is a pruning relaxation, not an alternative catalogue."""
    seen, order = set(), []
    for start in sorted(adj):
        if start in seen:
            continue
        seen.add(start); stack = [(start, iter(edge[0] for edge in adj[start]))]
        while stack:
            vertex, children = stack[-1]
            child = next(children, None)
            if child is None:
                order.append(vertex); stack.pop()
            elif child not in seen:
                seen.add(child); stack.append((child, iter(edge[0] for edge in adj[child])))
    reverse = collections.defaultdict(set)
    for vertex, edges in adj.items():
        for child, _, _ in edges:
            reverse[child].add(vertex)
    component, cyclic, next_id = {}, set(), 0
    for start in reversed(order):
        if start in component:
            continue
        cid, vertices, pending = next_id, [], [start]
        next_id += 1
        component[start] = cid
        while pending:
            vertex = pending.pop(); vertices.append(vertex)
            for child in sorted(reverse[vertex]):
                if child not in component:
                    component[child] = cid; pending.append(child)
        if len(vertices) > 1 or any(child == start for child, _, _ in adj[start]):
            cyclic.add(cid)
    return component, cyclic


def _canonical(nodes):
    forward = tuple(nodes)
    reverse = tuple(flip(node) for node in reversed(nodes))
    return min(w[k:] + w[:k] for w in (forward, reverse) for k in range(len(w)))


def _evidence(cat, walk, keys, targets, concrete=None, require_excess=True, allow_reuse=False):
    """Independently replay a candidate and certify exact cells, graph edges, transition uniqueness and cap excess."""
    visits = collections.Counter(i for i, _ in walk)
    if require_excess and not any(n > cat.cap[i] for i, n in visits.items()):
        return None
    nodes, transitions = cat.expand(walk) if concrete is None else concrete[:2]
    if not nodes or any((a, b) not in cat.g.links for a, b in zip(nodes, nodes[1:] + nodes[:1])):
        return None
    real = [frozenset([a, b]) for a, b, t in transitions if not t.get('continuation')]
    if not real or (not allow_reuse and len(real) != len(set(real))) or any(
            t['reads'] < MIN_PAIR or t.get('option_reads', MIN_PAIR) < MIN_PAIR
            for _, _, t in transitions if not t.get('continuation')):
        return None
    # Replay the continuation guard around the arbitrary ring cut as well as along the linear search history.
    begin = next(k + 1 for k, (_, _, t) in enumerate(transitions) if not t.get('continuation')) % len(walk)
    continuation_seen = {walk[begin]}
    for offset in range(len(walk)):
        k = (begin + offset) % len(walk)
        child = walk[(k + 1) % len(walk)]
        if transitions[k][2].get('continuation'):
            if child in continuation_seen:
                return None
            continuation_seen.add(child)
        else:
            continuation_seen = {child}
    made = _passages(nodes, cat.member_of, cat.zl, cat.forks, keys)
    hit = set(targets).intersection(cell for cell, count in made.items() if count > 0)
    if not hit:
        return None
    oriented_visits = collections.Counter(walk)
    result = dict(witness_id=_id('W', _canonical(nodes)), node_walk=[n + o for n, o in nodes],
                segment_walk=[dict(segment=i, orientation=o) for i, o in walk],
                transitions=[dict(ends=[''.join(a), ''.join(b)], reads=t['reads'], unit=t.get('unit'),
                                  continuation=bool(t.get('continuation')), inner=[n + o for n, o in t['inner']])
                             for a, b, t in transitions],
                segment_visits=[dict(segment=i, nodes=[n + o for n, o in cat.segments[i]['nodes']],
                                     cap=cat.cap[i], visits=visits[i], forward=oriented_visits[i, 'f'],
                                     reverse=oriented_visits[i, 'r']) for i in sorted(visits)],
                exceeded_segments=[i for i in sorted(visits) if visits[i] > cat.cap[i]],
                variant_choices=[] if concrete is None else concrete[2],
                target_cells=sorted([dict(group_id=targets[cell][0]['group_id'], cell_id=targets[cell][1]['cell_id'])
                                     for cell in hit], key=lambda row: (row['group_id'], row['cell_id'])))
    if allow_reuse:
        usage = collections.Counter(real)
        result['repeated_transitions'] = [dict(ends=sorted(''.join(end) for end in key), uses=n)
                                          for key, n in sorted(usage.items(), key=lambda item: sorted(item[0])) if n > 1]
    return result, hit


def search(cat, coverage, observed, keys, state_budget=MAX_SEARCH_STATES):
    """Add diagnostic evidence in-place; a complete search without a witness is not a molecule conclusion."""
    index = {row['cell_id']: (group, row) for group in coverage['groups'] for row in group['cells']}
    targets = {}
    truncated = coverage['summary']['catalogue_status'] == 'truncated'
    for cells in observed.values():
        for cell in cells:
            record = index.get(cell_info(cell)['cell_id'])
            if record is None or record[1]['catalogue_circuits']:
                continue
            group, row = record
            if truncated:
                row['witness_search'] = dict(status='not_searched_truncated_catalogue')
            elif any(reason['proven'] for reason in row['blocking_reasons']):
                row['witness_search'] = dict(status='not_searched_proven_obstruction')
            else:
                targets[cell] = record
    meta = dict(state_budget=state_budget, states_examined=0, concrete_candidates_examined=0,
                scope='positive cap-excess examples in canonical structural walks; no-witness is not a negative '
                      'certificate over all directional context representatives',
                budget_scope='segment states plus concrete option candidates', targets=len(targets), targets_found=0,
                continuation_loop_guards=0, status='not_searched_truncated_catalogue' if truncated else 'no_targets')
    coverage['visit_bound_search'], coverage['visit_bound_witnesses'] = meta, []
    if not targets:
        _summarise(coverage)
        return coverage

    adj = _graph(cat)
    components, cyclic = _components(adj)
    node_components = collections.defaultdict(set)
    for (i, _), cid in components.items():
        if cid in cyclic:
            for node, _ in cat.segments[i]['nodes']:
                node_components[node].add(cid)
    for state, edges in adj.items():
        cid = components[state]
        if cid in cyclic:
            for child, _, transition in edges:
                if components[child] == cid:
                    for option in transition.get('options', [transition]):
                        for node, _ in option['inner']:
                            node_components[node].add(cid)
    plan = getattr(cat, 'variant_plan', None)
    for major, options in getattr(plan, 'external', ()):
        possible = set().union(*(node_components[node] for node, _ in major[1:-1]))
        for minor, _ in options:
            for node, _ in minor[1:-1]:
                node_components[node].update(possible)
    candidates = {}
    for cell, (group, row) in targets.items():
        required = _required(group, row)
        candidates[cell] = set.intersection(*(node_components[node] for node in required)) if required else set(cyclic)
    roots = [(i, 'f') for i in range(len(cat.segments)) if components[i, 'f'] in cyclic]
    started, completed, guarded, checked = set(), set(), set(), set()
    unresolved = dict(targets)
    budget_hit = False
    spent = lambda: meta['states_examined'] + meta['concrete_candidates_examined']
    for start in roots:
        cid = components[start]
        if not any(cid in candidates[cell] for cell in unresolved):
            continue
        if spent() >= state_budget:
            budget_hit = True; break
        started.add(start)
        # Continuation states are reset only on a real transition. Repetition within one epoch is incomplete.
        stack = [((start,), frozenset(), frozenset([start]))]
        while stack:
            if spent() >= state_budget:
                budget_hit = True; break
            walk, used, continuation_seen = stack.pop()
            meta['states_examined'] += 1
            for child, edge, transition in reversed(adj[walk[-1]]):
                if components[child] != cid or child[0] < start[0] or (edge is not None and edge in used):
                    continue
                if edge is None and child in continuation_seen:
                    meta['continuation_loop_guards'] += 1; guarded.add(cid)
                    continue
                if child == start:
                    canonical = cat._canon(walk)
                    if canonical not in checked:
                        checked.add(canonical)
                        variants = plan is not None and bool(plan.loci)
                        candidates_for_walk = cat.concrete_options(canonical) if variants else (None,)
                        for concrete in candidates_for_walk:
                            if variants:
                                if spent() >= state_budget:
                                    budget_hit = True; break
                                meta['concrete_candidates_examined'] += 1
                            evidence = _evidence(cat, canonical, keys, unresolved, concrete)
                            if evidence is not None:
                                witness, hit = evidence
                                coverage['visit_bound_witnesses'].append(witness)
                                for cell in hit:
                                    _, row = unresolved.pop(cell)
                                    row['witness_search'] = dict(status='witness_found', witness_id=witness['witness_id'])
                                    row['blocking_reasons'] = [dict(code='visit_bound', proven=True,
                                                                   witness_id=witness['witness_id'],
                                                                   evidence='exact cell replayed by a closed allowed walk with unique real transitions and an exceeded original segment cap')]
                            if not unresolved:
                                break
                if budget_hit:
                    break
                if unresolved:
                    stack.append((walk + (child,), used | {edge} if edge is not None else used,
                                  frozenset([child]) if edge is not None else continuation_seen | {child}))
            if budget_hit or not unresolved:
                break
        if budget_hit or not unresolved:
            break
        completed.add(start)
    for cell, (_, row) in unresolved.items():
        needed = {root for root in roots if components[root] in candidates[cell]}
        if candidates[cell] & guarded or (needed - completed and needed & started):
            status = 'search_incomplete'
        elif needed - completed:
            status = 'not_searched_budget'
        else:
            status = 'exhaustive_no_witness'
        row['witness_search'] = dict(status=status)
        row['blocking_reasons'] = [dict(code='unknown', proven=False,
                                       evidence='visit-cap relaxation found no certified witness; this is not a molecule or circularity conclusion')]
    meta.update(targets_found=len(targets) - len(unresolved),
                status='targets_satisfied' if not unresolved else 'search_incomplete' if budget_hit or guarded else 'complete')
    coverage['visit_bound_witnesses'].sort(key=lambda row: row['witness_id'])
    _summarise(coverage)
    return coverage


def _summarise(coverage):
    reasons, statuses = collections.Counter(), collections.Counter()
    for group in coverage['groups']:
        counts = collections.Counter()
        for row in group['cells']:
            counts.update({reason['code'] for reason in row['blocking_reasons']})
            if 'witness_search' in row:
                statuses[row['witness_search']['status']] += 1
        group['blocking_reason_cell_counts'] = dict(sorted(counts.items()))
        reasons.update(counts)
    meta = coverage['visit_bound_search']
    coverage['summary'].update(blocking_reason_cell_counts=dict(sorted(reasons.items())),
                               visit_bound_cells=meta['targets_found'],
                               visit_bound_witnesses=len(coverage['visit_bound_witnesses']),
                               witness_search_status=meta['status'], witness_search_states=meta['states_examined'],
                               witness_search_cell_status_counts=dict(sorted(statuses.items())))
