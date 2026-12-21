"""Necessary junction origins in the *current* catalogue, with replayable structural obstructions.

Atomic origins retain outside-pair ownership and every concrete inner option. SCCs relax both visit caps and
transition use, so they can prove a model obstruction but never a biological absence or a supported circle.
External-allele ownership/boundary ambiguities deliberately disable the affected proofs.
"""
import collections
import hashlib
import itertools
import json
import os
import tempfile

from . import linkage
from .catalogue import MIN_PAIR, _region_paths
from .catalogue_diagnostics import _id
from .graph import flip
from .junctions import _end_out

SCHEMA_VERSION = 1
GRAPH_FILE = 'catalogue_context_graph.json'
COUNT_SCOPE = ('junction_context_* counts are nonexclusive evidence counts: each uncovered cell is counted '
               'once per evidence class; classes can overlap each other and an existing primary blocking reason')


def _strings(nodes):
    return [n + o for n, o in nodes]


def _reverse(nodes):
    return tuple(flip(n) for n in reversed(nodes))


def _junctions(cat, nodes):
    return {(unit, frozenset([entry, exit])) for unit, entry, exit, _, _ in
            linkage.events(nodes, cat.member_of, cat.zl, cat.forks)}


def required(group, cell):
    if group['kind'] == 'junction':
        return [(group['units'][0], frozenset(cell['ports']))]
    return [(unit, frozenset([far, near]))
            for unit, far, near in zip(group['units'], cell['ports'], group['near_ports'])]


def inventory(cat):
    """Finite atomic-event inventory. Alternative owners are never combined into a required footprint."""
    from .catalogue_witness import _graph, _components
    adj = _graph(cat)
    component, cyclic = _components(adj)
    sid = {state: f'S{state[0]}{state[1]}' for state in adj}
    components = collections.defaultdict(list)
    for state, cid in component.items():
        components[cid].append(sid[state])
    component_ids = {cid: _id('SCC', sorted(states)) for cid, states in components.items()}
    nodes_of, owners = {}, collections.defaultdict(set)
    region_units = set(cat.member_of.values())
    guards, origins, by_junction = [], [], collections.defaultdict(list)
    incomplete = collections.defaultdict(set)
    states, arcs, externals = [], [], []

    def guard(code, units, detail):
        row = dict(code=code, units=sorted(units), **detail)
        row['guard_id'] = _id('GUARD', row)
        guards.append(row)
        for unit in units:
            incomplete[unit].add(row['guard_id'])

    def add(nodes, source, dependencies):
        cids = {component[state] for state in dependencies}
        possible = len(cids) == 1 and next(iter(cids)) in cyclic
        ids = []
        for unit, ports in sorted(_junctions(cat, nodes), key=lambda key: (key[0], sorted(key[1]))):
            row = dict(unit=unit, ports=sorted(ports), source=source,
                       states=[sid[state] for state in dependencies],
                       component_ids=sorted(component_ids[cid] for cid in cids),
                       cyclic_scc_necessary_condition=possible)
            row['origin_id'] = _id('ORIGIN', (unit, sorted(ports), source, row['states']))
            ids.append(row['origin_id']); origins.append(row)
            by_junction[unit, ports].append(row)
        return ids

    for state in sorted(adj):
        i, orientation = state
        segment = cat.segments[i]
        nodes = tuple(segment['nodes']) if orientation == 'f' else _reverse(segment['nodes'])
        nodes_of[state] = nodes
        for node in nodes:
            owners[node].add(state)
        members = {cat.member_of[n] for n, _ in nodes if n in cat.member_of}
        if not nodes or members:
            guard('non_atomic_region_boundary', region_units if not nodes else members,
                  dict(state=sid[state], nodes=_strings(nodes)))
        origin_ids = add(nodes, dict(kind='segment', state=sid[state]), [state])
        states.append(dict(state=sid[state], segment=i, orientation=orientation, cap=cat.cap[i],
                           nodes=_strings(nodes), component_id=component_ids[component[state]], origin_ids=origin_ids))
    # Record the R events whose outside endpoint could be changed by an external replacement.
    boundary_units = collections.defaultdict(set)
    for state in sorted(adj):
        segment = cat.segments[state[0]]
        end = segment['b' if state[1] == 'f' else 'a']
        for child, key, transition in adj[state]:
            dest = cat.segments[child[0]]['a' if child[1] == 'f' else 'b']
            aid = _id('ARC', (sid[state], sid[child], end, dest, transition.get('unit')))
            options = []
            for option in transition.get('options', [transition]):
                nodes = nodes_of[state][-1:] + tuple(option['inner']) + nodes_of[child][:1]
                oid = option.get('option_id') or _id('INNER', (aid, option['inner']))
                source = dict(kind='transition', arc_id=aid, option_id=oid)
                ids = add(nodes, source, [state, child])
                events = _junctions(cat, nodes)
                for unit, _ in events:
                    if unit in region_units:
                        for boundary in (nodes_of[state][-1:], nodes_of[child][:1]):
                            for node, _ in boundary:
                                boundary_units[node].add(unit)
                options.append(dict(option_id=oid, inner=_strings(option['inner']), nodes=_strings(nodes),
                                    reads=option.get('reads'), origin_ids=ids))
            arcs.append(dict(arc_id=aid, source=sid[state], target=sid[child], ends=[''.join(end), ''.join(dest)],
                             transition_key=None if key is None else sorted(''.join(e) for e in key),
                             continuation=bool(transition.get('continuation')), unit=transition.get('unit'),
                             context_id=transition.get('context_id'), reads=transition['reads'], options=options))

    for major, options in getattr(getattr(cat, 'variant_plan', None), 'external', ()):
        for minor, locus in options:
            contacts = {cat.member_of[n] for n, _ in tuple(major) + tuple(minor) if n in cat.member_of}
            for n, _ in major[1:-1]:
                contacts.update(boundary_units[n])
            if contacts:
                guard('incomplete_external_region_boundary', contacts,
                      dict(locus_id=locus['locus_id'], major=_strings(major), minor=_strings(minor)))
            for main, allele, orientation in ((major, minor, 'f'), (_reverse(major), _reverse(minor), 'r')):
                candidate_owners = [sorted(owners[node]) for node in main[1:-1]]
                # Multiple owners are alternatives, not simultaneous requirements. Conservatively decline
                # this proof instead of selecting one, or incorrectly requiring their union in one SCC.
                footprint, unresolved = [], not candidate_owners or any(len(items) != 1 for items in candidate_owners)
                if not unresolved:
                    for items in candidate_owners:
                        if not footprint or footprint[-1] != items[0]:
                            footprint.append(items[0])
                    unresolved = any(not any(child == b and key is None for child, key, _ in adj[a])
                                     for a, b in zip(footprint, footprint[1:]))
                detail = dict(locus_id=locus['locus_id'], orientation=orientation,
                              major=_strings(main), minor=_strings(allele),
                              candidate_owners=[[sid[s] for s in items] for items in candidate_owners])
                if unresolved:
                    affected = {unit for unit, _ in _junctions(cat, allele)} | contacts
                    guard('incomplete_external_structural_footprint', affected, detail)
                    ids = []
                else:
                    ids = add(allele, dict(kind='external_allele', locus_id=locus['locus_id'],
                                          orientation=orientation), footprint)
                externals.append(dict(detail, footprint=[sid[s] for s in footprint], complete=not unresolved,
                                      reads=locus.get('minor_spanning_reads'), origin_ids=ids))
    graph = dict(schema_version=SCHEMA_VERSION,
                 scope='current allowed structural contexts; caps and real transition use relaxed for SCC proofs',
                 evidence_count_scope=COUNT_SCOPE,
                 id_scope='same named graph and complete canonical evidence key',
                 states=states, arcs=arcs, external_alleles=externals, origins=origins,
                 components=[dict(component_id=component_ids[cid], states=sorted(vertices), cyclic=cid in cyclic)
                             for cid, vertices in sorted(components.items())],
                 completeness_guards=guards,
                 observation_map=dict(member_of=dict(sorted(cat.member_of.items())),
                                      zero_links=[dict(ends=sorted(''.join(e) for e in key), unit=unit)
                                                  for key, unit in sorted(cat.zl.items(), key=lambda item: sorted(item[0]))],
                                      forks={unit: ''.join(end) for unit, end in sorted(cat.forks.items())}))
    return graph, by_junction, incomplete


def _support(cat, paths, mt_reads):
    """Complete original-read support, plus explicit zero queries for physical region outside-end pairs."""
    member_of = getattr(cat, 'structural_member_of', cat.member_of)
    full = _region_paths(paths, mt_reads, member_of)
    ports = collections.defaultdict(set)
    for a, b in cat.g.links:
        rid = member_of.get(b[0])
        if rid is not None and a[0] not in member_of:
            ports[rid].add((a[0], _end_out(a)))
    queries = {(rid, a, b) for rid, ends in ports.items() for a, b in itertools.combinations_with_replacement(sorted(ends), 2)}
    queries.update((rid, min(a, b), max(a, b)) for rid, a, b in full)
    rows, by_junction = [], collections.defaultdict(list)
    plan = getattr(cat, 'variant_plan', None)
    for rid, a, b in sorted(queries):
        ways = full.get((rid, a, b), {})
        reads = set().union(*ways.values()) if ways else set()
        current = cat.trans.get(a, {}).get(b)
        backward = cat.trans.get(b, {}).get(a)
        record = dict(support_id=_id('SUPPORT', (rid, a, b)), region=rid, ends=[''.join(a), ''.join(b)],
                      context_reads=len(reads), context_read_ids=sorted(reads),
                      represented_ends=[e in cat.seg_of_end for e in (a, b)], options=[])
        for inner, rds in sorted(ways.items()):
            nodes = [(a[0], '+' if a[1] == 'T' else '-')] + list(inner) + [(b[0], '+' if b[1] == 'H' else '-')]
            directions = [orientation for orientation, t, path in (('forward', current, inner), ('reverse', backward, _reverse(inner)))
                          if t is not None and t.get('unit') == rid and any(
                              tuple(path) == tuple(option['inner']) for option in t.get('options', [t]))]
            represented = bool(directions)
            reasons = []
            if not all(record['represented_ends']):
                reasons.append('outside_endpoint_not_represented')
            if len(reads) < MIN_PAIR:
                reasons.append('context_below_MIN_PAIR')
            if rid in getattr(plan, 'regions', ()) and len(rds) < MIN_PAIR:
                reasons.append('complete_option_below_MIN_PAIR')
            if not represented and not reasons:
                reasons.append('not_current_representative_or_option')
            option_id = _id('SUPPORTED_INNER', (rid, a, b, inner))
            junctions = sorted(_junctions(cat, nodes), key=lambda key: (key[0], sorted(key[1])))
            option = dict(option_id=option_id, inner=_strings(inner), reads=len(rds), read_ids=sorted(rds),
                          represented=represented, represented_directions=directions,
                          rejection_reasons=[] if represented else reasons,
                          junctions=[dict(unit=unit, ports=sorted(p)) for unit, p in junctions])
            record['options'].append(option)
            for junction in junctions:
                by_junction[junction].append((record, option))
        rows.append(record)
    return dict(scope='all complete outside-to-outside paths in the structural member map, original mt read union; '
                      'zero queries enumerate physical outside ends of each region, not read-supported pairings',
                representation_scope='represented means admitted in at least one direction; forward follows the listed '
                                     'outside ends and inner, reverse traverses their reverse complement',
                min_pair=MIN_PAIR, contexts=rows), by_junction


def explain(cat, coverage, paths, mt_reads):
    graph, origins, incomplete = inventory(cat)
    support, supported_events = _support(cat, paths, mt_reads)
    graph['complete_context_support'] = support
    proofs = {}
    counts = collections.Counter()
    for group in coverage['groups']:
        for cell in group['cells']:
            if cell['catalogue_circuits']:
                continue
            evidence, reasons = [], []
            for unit, ports in required(group, cell):
                key = unit, ports
                found, guards = origins[key], sorted(incomplete[unit])
                record = dict(unit=unit, ports=sorted(ports), origin_ids=sorted(o['origin_id'] for o in found),
                              inventory_complete=not guards, completeness_guard_ids=guards,
                              any_cyclic_origin=any(o['cyclic_scc_necessary_condition'] for o in found))
                records = supported_events[key]
                rds = set().union(*(set(option['read_ids']) for _, option in records)) if records else set()
                record['complete_support'] = dict(reads=len(rds), read_ids=sorted(rds),
                    options=[dict(support_id=item['support_id'], option_id=option['option_id']) for item, option in records],
                    scope='complete structural region options containing this exact observed junction; not local event support')
                if not guards and (not found or not record['any_cyclic_origin']):
                    code = 'required_junction_unrepresented' if not found else 'required_junction_not_on_structural_cycle'
                    proof = dict(code=code, junction=dict(record),
                                 scope='current allowed catalogue contexts, including every admitted inner option')
                    proof['proof_id'] = _id('PROOF', proof)
                    proofs[proof['proof_id']] = proof
                    record['proof_id'] = proof['proof_id']
                    reasons.append(dict(code=code, proven=True, proof_id=proof['proof_id'], unit=unit,
                                        ports=sorted(ports), evidence='complete junction-origin inventory and structural SCC certificate'))
                evidence.append(record)
            cell['context_evidence'] = evidence
            # Preserve the existing sufficient exclusions; add context proofs without re-labelling those cells.
            if reasons and not any(reason['proven'] for reason in cell['blocking_reasons']):
                cell['blocking_reasons'] = reasons
            counts['junction_context_unrepresented_cells'] += any(r['code'] == 'required_junction_unrepresented' for r in reasons)
            counts['junction_context_noncyclic_cells'] += any(r['code'] == 'required_junction_not_on_structural_cycle' for r in reasons)
            counts['junction_context_incomplete_cells'] += any(not item['inventory_complete'] for item in evidence)
    coverage['context_proofs'] = sorted(proofs.values(), key=lambda row: row['proof_id'])
    coverage['context_evidence_count_scope'] = COUNT_SCOPE
    coverage['summary']['context_evidence_count_scope'] = COUNT_SCOPE
    coverage['summary'].update({key: counts[key] for key in ('junction_context_unrepresented_cells',
        'junction_context_noncyclic_cells', 'junction_context_incomplete_cells')})
    return graph


def write(graph, coverage, out):
    """Publish exact bytes first; only then can coverage safely reference their immutable identity."""
    payload = (json.dumps(graph, indent=2, ensure_ascii=False, sort_keys=True) + '\n').encode()
    identity = dict(sha256=hashlib.sha256(payload).hexdigest(), bytes=len(payload), schema_version=SCHEMA_VERSION)
    fd, temporary = tempfile.mkstemp(prefix='.catalogue_context_graph.', suffix='.tmp', dir=out)
    try:
        with os.fdopen(fd, 'wb') as handle:
            handle.write(payload)
        os.replace(temporary, os.path.join(out, GRAPH_FILE))
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    coverage['context_graph_file'], coverage['context_graph_evidence'] = GRAPH_FILE, identity
    coverage['summary'].update(context_graph_file=GRAPH_FILE, context_graph_evidence=identity)
