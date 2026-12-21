"""Finite exclusion certificates for a physical transition used in both directions.

Any walk using a two-arc physical key at most once belongs to at least one graph retaining just one of its
arcs. Both graphs relax every visit/use bound. A complete necessary-junction obstruction in *both* graphs,
together with an already validated same-key repeated-use witness, certifies a single-use model obstruction.
This supplements, and never changes the completion status of, the bounded exhaustive search.
"""
import collections

from .catalogue_contexts import required
from .catalogue_diagnostics import _id
from .catalogue_witness import _components


def _index(graph):
    """Decline malformed/incomplete evidence rather than treating a missing dependency as impossible."""
    if graph['schema_version'] != 1:
        raise ValueError('unsupported_context_graph_schema')
    states = {row['state']: row for row in graph['states']}
    arcs = {row['arc_id']: row for row in graph['arcs']}
    origins = {row['origin_id']: row for row in graph['origins']}
    if len(states) != len(graph['states']) or len(arcs) != len(graph['arcs']) or len(origins) != len(graph['origins']):
        raise ValueError('duplicate_evidence_identity')
    by_key, by_junction = collections.defaultdict(list), collections.defaultdict(list)
    for arc in arcs.values():
        if arc['source'] not in states or arc['target'] not in states:
            raise ValueError('missing_arc_state')
        if len(arc['ends']) != 2 or not isinstance(arc['continuation'], bool):
            raise ValueError('invalid_arc_identity')
        key = arc['transition_key']
        if arc['continuation']:
            if key is not None:
                raise ValueError('continuation_with_real_key')
        else:
            if key is None or sorted(set(arc['ends'])) != key:
                raise ValueError('invalid_physical_transition_key')
            by_key[tuple(key)].append(arc)
        ids = [option['option_id'] for option in arc['options']]
        if not ids or len(set(ids)) != len(ids):
            raise ValueError('ambiguous_or_empty_inner_options')
    external = collections.defaultdict(list)
    for row in graph['external_alleles']:
        external[row['locus_id'], row['orientation']].append(row)
    for origin in origins.values():
        footprint, source = origin['states'], origin['source']
        if not footprint or any(state not in states for state in footprint):
            raise ValueError('missing_or_empty_origin_footprint')
        kind = source['kind']
        if kind == 'transition':
            arc = arcs[source['arc_id']]
            options = {option['option_id'] for option in arc['options']}
            if source['option_id'] not in options or footprint != [arc['source'], arc['target']]:
                raise ValueError('invalid_transition_origin_reference')
        elif kind == 'segment':
            if source['state'] not in states or footprint != [source['state']]:
                raise ValueError('invalid_segment_origin_reference')
        elif kind == 'external_allele':
            owners = external[source['locus_id'], source['orientation']]
            if len(owners) != 1 or not owners[0]['complete'] or footprint != owners[0]['footprint']:
                raise ValueError('invalid_external_origin_reference')
        else:
            raise ValueError('unknown_origin_source_kind')
        if not origin['unit'] or not origin['ports']:
            raise ValueError('missing_origin_junction_identity')
        by_junction[origin['unit'], frozenset(origin['ports'])].append(origin)
    # Check both sides of every ownership link. A partially missing origin table must not look like a
    # complete inventory merely because the remaining origins themselves reference valid containers.
    backlinks = collections.Counter()
    def bind(ids, source):
        if not isinstance(ids, list) or len(set(ids)) != len(ids):
            raise ValueError('invalid_origin_backlinks')
        for oid in ids:
            if oid not in origins or origins[oid]['source'] != source:
                raise ValueError('missing_or_mismatched_origin_backlink')
            backlinks[oid] += 1
    for state in states.values():
        bind(state['origin_ids'], dict(kind='segment', state=state['state']))
    for arc in arcs.values():
        for option in arc['options']:
            bind(option['origin_ids'], dict(kind='transition', arc_id=arc['arc_id'], option_id=option['option_id']))
    for owner in graph['external_alleles']:
        bind(owner['origin_ids'], dict(kind='external_allele', locus_id=owner['locus_id'], orientation=owner['orientation']))
    if any(backlinks[oid] != 1 for oid in origins):
        raise ValueError('unowned_or_multiply_owned_origin')
    for values in by_junction.values():
        values.sort(key=lambda row: row['origin_id'])
    return states, arcs, by_key, by_junction


def _cases(key, pair, states, arcs):
    result = []
    for retained in sorted(pair, key=lambda arc: arc['arc_id']):
        removed = {arc['arc_id'] for arc in pair if arc['arc_id'] != retained['arc_id']}
        adj = {state: [] for state in states}
        for aid, arc in arcs.items():
            if aid not in removed:
                adj[arc['source']].append((arc['target'], None, None))
        component, cyclic = _components(adj)
        vertices = collections.defaultdict(list)
        for state, cid in component.items():
            vertices[cid].append(state)
        case_id = _id('CUT_CASE', (key, retained['arc_id'], sorted(removed)))
        ids = {cid: _id('CUT_SCC', (case_id, sorted(items))) for cid, items in vertices.items()}
        record = dict(case_id=case_id, retained_arc_id=retained['arc_id'], removed_arc_ids=sorted(removed),
                      components=[dict(component_id=ids[cid], states=sorted(items), cyclic=cid in cyclic)
                                  for cid, items in sorted(vertices.items())])
        result.append((record, component, cyclic, ids, removed))
    return result


def _blocked_junction(junctions, origins, case):
    record, component, cyclic, ids, removed = case
    for unit, ports in sorted(junctions, key=lambda key: (key[0], sorted(key[1]))):
        all_origins = origins.get((unit, ports), [])
        if not all_origins:
            continue                    # this is an original representation obstruction, not this cut
        active, absent, possible = [], [], False
        for origin in all_origins:
            if origin['source']['kind'] == 'transition' and origin['source']['arc_id'] in removed:
                absent.append(origin['origin_id'])
                continue
            cids = {component[state] for state in origin['states']}
            can_cycle = len(cids) == 1 and next(iter(cids)) in cyclic
            possible |= can_cycle
            active.append(dict(origin_id=origin['origin_id'], states=origin['states'],
                               component_ids=sorted(ids[cid] for cid in cids),
                               cyclic_scc_necessary_condition=can_cycle))
        if not possible:
            return dict(case_id=record['case_id'], required_junction=dict(unit=unit, ports=sorted(ports)),
                        all_origin_ids=[row['origin_id'] for row in all_origins], removed_origin_ids=absent,
                        active_origin_ids=[row['origin_id'] for row in active], active_origins=active,
                        removal_rule='only transition origins whose source.arc_id is the deleted arc')
    return None


def certify(graph, coverage, targets, positives):
    """Return per-cell certificates; positives must come from the validated counterexample generator."""
    meta = dict(scope='two finite graph relaxations per witness-repeated physical key; no visit/use bounds',
                keys_examined=0, cases_examined=0, cells_certified=0, skipped_keys=[])
    coverage['transition_cut_graphs'], coverage['transition_cut_certificates'] = [], []
    coverage['transition_use_search']['directional_cut'] = meta
    if not targets:
        meta['status'] = 'no_targets'; return {}
    if coverage['summary']['catalogue_status'] == 'truncated':
        meta['status'] = 'not_certified_truncated_catalogue'; return {}
    if graph.get('completeness_guards', [None]):
        meta['status'] = 'not_certified_incomplete_origin_inventory'; return {}
    try:
        states, arcs, by_key, origins = _index(graph)
    except (KeyError, IndexError, TypeError, ValueError) as error:
        meta.update(status='not_certified_invalid_graph_evidence', evidence_error=type(error).__name__ + ': ' + str(error))
        return {}
    repeated = {}
    for cell, (_, row) in targets.items():
        witness = positives.get(cell)
        if witness is None or row['cell_id'] not in {item['cell_id'] for item in witness['target_cells']}:
            continue
        # Recount from the verified directional transition trace, not from an associated region or label.
        usage = collections.Counter(tuple(sorted(set(t['ends']))) for t in witness['transitions'] if not t['continuation'])
        declared = {tuple(item['ends']): item['uses'] for item in witness['repeated_transitions']}
        repeated[cell] = {key for key, n in usage.items() if n >= 2 and declared.get(key) == n}
    keys = sorted(set().union(*repeated.values())) if repeated else []
    found = {}
    for key in keys:
        eligible = [cell for cell in targets if cell not in found and key in repeated.get(cell, ())]
        if not eligible:
            continue
        pair = by_key.get(key, [])
        if len(key) != 2 or len(pair) != 2 or {tuple(arc['ends']) for arc in pair} != {key, key[::-1]}:
            meta['skipped_keys'].append(dict(physical_transition=list(key), arcs=len(pair), reason='not_exactly_two_reciprocal_real_arcs'))
            continue
        cases = _cases(key, pair, states, arcs)
        meta['keys_examined'] += 1; meta['cases_examined'] += len(cases)
        cut_graph = dict(physical_transition=list(key), all_arc_ids=sorted(arc['arc_id'] for arc in pair),
                         cases=[case[0] for case in cases])
        cut_graph['cut_graph_id'] = _id('CUT_GRAPH', cut_graph)
        used = False
        for cell in eligible:
            group, row = targets[cell]
            proofs = [_blocked_junction(required(group, row), origins, case) for case in cases]
            if any(proof is None for proof in proofs):
                continue
            proof = dict(certificate_kind='directional_cut', cell_id=row['cell_id'], group_id=group['group_id'],
                         physical_transition=list(key), witness_id=positives[cell]['witness_id'],
                         cut_graph_id=cut_graph['cut_graph_id'], cases=proofs,
                         scope='at most one use of this physical key; both wider directional graphs exclude a required junction')
            proof['certificate_id'] = _id('CUT', proof)
            found[cell] = proof; used = True
        if used:
            coverage['transition_cut_graphs'].append(cut_graph)
    coverage['transition_cut_certificates'] = sorted(found.values(), key=lambda row: row['certificate_id'])
    meta.update(cells_certified=len(found), status='targets_satisfied' if len(found) == len(targets) else
                'partial_certificates' if found else 'no_certificate')
    return found
