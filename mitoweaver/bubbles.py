"""Audit popped graph branches against observed landmark paths, independently of carry.

Witness paths are the particular graph routes selected by reach at pop time. They are
not guaranteed to occur in any read. All observed support below comes exclusively from
build/read_paths.tsv; applied carry spans describe projections and never add support.
"""
from array import array
import collections
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import tempfile

from . import reference
from .graph import rc


FEATURES = ['weak_first', 'major_first', 'weak_anchored', 'major_anchored', 'weak_exact', 'major_exact']
READ_FIELDS = ['read_index', 'read', 'zmw', 'zmw_status']
MEMBERSHIP_FIELDS = ['observation_set', 'read_index', 'direction']


def _rows(path):
    with open(path) as f:
        yield from csv.DictReader(f, delimiter='\t', quoting=csv.QUOTE_NONE)


def _fasta(path):
    name, seq = None, []
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
        if name is not None:
            yield name, ''.join(seq)


def _events(build):
    events = []
    seen = set()
    for row in _rows(build / 'lossless' / 'bubble_events.tsv'):
        b = dict(row)
        if not b['event_id'] or b['event_id'] in seen:
            raise ValueError('bubble event IDs must be nonempty and unique')
        seen.add(b['event_id'])
        for k in reference.BUBBLE_FIELDS:
            if k in ['weak_path', 'major_path']:
                b[k] = list(map(int, b[k].split(',')))
            elif k not in ['event_id', 'weak_arc', 'major_arc']:
                b[k] = int(b[k])
        for branch in ['weak', 'major']:
            p = b[f'{branch}_path']
            if len(p) < 2 or p[0] != b['fork'] or p[-1] != b['merge']:
                raise ValueError(f'incomplete {branch} witness in {b["event_id"]}')
        if b['weak_path'][1] != b['weak']:
            raise ValueError(f'weak first state mismatch in {b["event_id"]}')
        events.append(b)
    return events


def _geometry(build):
    unitigs = dict(_fasta(build / 'unitigs.fa'))
    ust, vlen, sequences = collections.defaultdict(dict), {}, {}
    for r in _rows(build / 'unitig_landmarks.tsv'):
        vertex, orient = int(r['vertex']), int(r['orient'])
        state = vertex * 2 + orient
        ust[r['unitig']][int(r['rank'])] = state
        # No silent old-schema guess: clipped landmark coordinates can underestimate length.
        if not r.get('length'):
            raise ValueError('bubble auditing requires landmark length metadata; rebuild this older graph')
        vlen[vertex] = int(r['length'])
        start, end = int(r['pos_start']), int(r['pos_end'])
        seq = unitigs.get(r['unitig'], '')[start:end]
        if 0 <= start <= end <= len(unitigs.get(r['unitig'], '')) and len(seq) == vlen[vertex]:
            sequences[state] = seq
            sequences[state ^ 1] = rc(seq)
    arcs = {}
    for r in _rows(build / 'arcs.tsv'):
        a = ust[r['from_unitig']][int(r['from_rank'])] ^ (r['from_dir'] == '-')
        b = ust[r['to_unitig']][int(r['to_rank'])] ^ (r['to_dir'] == '-')
        info = dict(arc_id=r['arc_id'], reads=int(r['reads']), ov=int(r['ov']), gap=int(r['gap']), ext=r.get('ext', '.'))
        arcs[(a, b)] = info
        arcs[(b ^ 1, a ^ 1)] = dict(info, ext=rc(info['ext']) if info['ext'] != '.' else '.')
    return ust, vlen, sequences, arcs


def _witness_sequence(path, vlen, sequences, arcs):
    """Conservative spelling of stored unitig representatives; disagreement remains unknown."""
    span = vlen[path[0] >> 1]
    for a, b in zip(path, path[1:]):
        if (a, b) not in arcs:
            return dict(status='unknown', reason='missing_arc', walk_span_bp=None), None
        edge = arcs[(a, b)]
        span += vlen[b >> 1] + edge['gap'] - edge['ov']
    if any(st not in sequences for st in path):
        return dict(status='unknown', reason='clipped_or_unavailable_vertex_sequence', walk_span_bp=span), None
    seq = sequences[path[0]]
    for a, b in zip(path, path[1:]):
        edge, left, right = arcs[(a, b)], sequences[a], sequences[b]
        ov, gap = edge['ov'], edge['gap']
        if ov > min(len(left), len(right)) or (ov and left[-ov:] != right[:ov]):
            return dict(status='unknown', reason='inconsistent_representative_overlap', walk_span_bp=span), None
        if gap and (edge['ext'] == '.' or len(edge['ext']) != gap):
            return dict(status='unknown', reason='missing_gap_sequence', walk_span_bp=span), None
        seq += (edge['ext'] if gap else '') + right[ov:]
    return dict(status='available', reason=None, walk_span_bp=span, length=len(seq),
                sha256=hashlib.sha256(seq.encode()).hexdigest()), seq


def _sequence_difference(weak, major):
    if weak is None or major is None:
        return dict(status='unknown', reason='one_or_both_witness_sequences_unavailable')
    prefix = 0
    while prefix < min(len(weak), len(major)) and weak[prefix] == major[prefix]:
        prefix += 1
    suffix = 0
    while suffix < min(len(weak), len(major)) - prefix and weak[-suffix - 1] == major[-suffix - 1]:
        suffix += 1
    w = weak[prefix:len(weak) - suffix]
    m = major[prefix:len(major) - suffix]
    return dict(status='available', weak_minus_major_bp=len(weak) - len(major),
                common_prefix_bp=prefix, common_suffix_bp=suffix, weak_middle=w, major_middle=m,
                identical=(weak == major))


def _direction(bits):
    return {0: '.', 1: '+', 2: '-', 3: 'both'}[bits]


def _call(w, m):
    return 'ambiguous' if w and m else ('weak' if w else ('major' if m else 'unobserved'))


def _zmw(read):
    match = re.fullmatch(r'(m[0-9][A-Za-z0-9_]*)/([0-9]+)/(?:ccs|[0-9]+_[0-9]+)', read)
    return '/'.join(match.group(1, 2)) if match else None


def _anchored(states, i, direction, event, vlen):
    """Return the observed, anchor-bounded span in event orientation, within rule-6's bp bound."""
    anchors = {event['fork'], event['fork'] ^ 1, event['merge'], event['merge'] ^ 1}
    bp = 0
    if direction == 1:
        j = i + 1
        while j < len(states) and states[j] not in anchors and bp <= reference.BULGE_REACH:
            bp += vlen[states[j] >> 1]; j += 1
        if j < len(states) and states[j] == event['merge'] and bp <= reference.BULGE_REACH:
            return states[i:j + 1]
    else:
        j = i
        while j >= 0 and states[j] not in anchors and bp <= reference.BULGE_REACH:
            bp += vlen[states[j] >> 1]; j -= 1
        if j >= 0 and states[j] == event['merge'] ^ 1 and bp <= reference.BULGE_REACH:
            return [x ^ 1 for x in reversed(states[j:i + 2])]
    return None


def _relations(events, arcs):
    """Share groups avoid a quadratic expansion for repeat-rich graphs."""
    anchors, edges, interiors = collections.defaultdict(set), collections.defaultdict(set), collections.defaultdict(set)
    for b in events:
        eid = b['event_id']
        for st in [b['fork'], b['merge']]:
            anchors[st >> 1].add(eid)
        for branch in ['weak', 'major']:
            path = b[f'{branch}_path']
            for st in path[1:-1]:
                interiors[st >> 1].add((eid, branch))
            for a, c in zip(path, path[1:]):
                edge = arcs.get((a, c))
                if edge:
                    edges[edge['arc_id']].add(eid)
    for kind, groups in [('shared_anchor', anchors), ('shared_arc', edges)]:
        for key, ids in sorted(groups.items()):
            if len(ids) > 1:
                yield dict(kind=kind, key=key, event_ids=sorted(ids))
    anchor_pairs = collections.defaultdict(set)
    for b in events:
        anchor_pairs[tuple(sorted((b['fork'] >> 1, b['merge'] >> 1)))].add(b['event_id'])
    for pair, inner_ids in sorted(anchor_pairs.items()):
        candidates = interiors[pair[0]] & interiors[pair[1]]
        outer = [dict(event_id=eid, branch=branch) for eid, branch in sorted(candidates)
                 if len(inner_ids) > 1 or eid not in inner_ids]
        if outer:
            yield dict(kind='anchors_inside_witness', key=pair, inner_event_ids=sorted(inner_ids),
                       outer_witnesses=outer, self_pairs_excluded=True)


def _schema():
    raw = dict(event_id='b<number>: zero-based deterministic pop order within this build; not a biological locus ID',
               fork='oriented landmark state at the fork; state = 2 * vertex + orientation bit',
               weak='first oriented landmark state on the popped branch', merge='chosen rejoin oriented landmark state',
               weak_arc='original arcs.tsv ID of fork -> weak', major_arc='original arcs.tsv ID of the major first edge',
               weak_reads='stored distinct-read support of the weak first edge at pop time',
               major_reads='stored distinct-read support of the major first edge at pop time',
               weak_reach_bp='bounded nonnegative search distance from weak branch node start to merge node start; each negative step clamped at zero and fork edge excluded',
               major_reach_bp='same bounded search distance for the major branch; not an allele-length measurement',
               weak_span_bp='signed graph-coordinate span of complete selected weak witness: first vertex length plus sum(next vertex length + gap - overlap); includes both anchors and first edge',
               major_span_bp='same complete signed graph-coordinate span for major witness; both spans must be positive and differ by at most BULGE_DIFF; not an independent read consensus or called indel',
               weak_path='complete selected weak graph witness, including fork and merge; not an observed-read claim',
               major_path='complete selected major graph witness, including fork and merge; not an observed-read claim',
               carry_eligible='1 iff the selected major chain passed final-graph carry-index safeguards',
               carry_reads='distinct read IDs with at least one actually applied carry span for this event',
               carry_spans='number of actually applied spans for this event; one read may have several',
               changed_spans='applied spans whose landmark sequence differs from the observed span')
    reads = dict(event_id=raw['event_id'], read='exact input read ID',
                 zmw='movie/ZMW only for a recognized PacBio m<movie>/<numeric ZMW>/ccs or start_end read ID; otherwise unknown',
                 zmw_status='recognized or unknown; unknown read IDs are never grouped together',
                 first_call='weak/major/ambiguous/unobserved based only on observed first-edge adjacency',
                 anchored_call='same four-way call based only on observed anchor-bounded spans',
                 exact_call='same four-way call based only on complete exact witness matches',
                 carry_direction='+, -, both or . for applied projections relative to event orientation',
                 carry_spans=raw['carry_spans'], changed_spans=raw['changed_spans'])
    for branch in ['weak', 'major']:
        reads[branch + '_first'] = '+, -, both or .: consecutive retained landmarks traverse this first edge; original HPC gap eligibility is not re-estimated'
        reads[branch + '_anchored'] = '+, -, both or .: observed first edge and both anchors, with no intervening anchor in either orientation and summed internal landmark lengths <= BULGE_REACH; not proof of uninterrupted base alignment'
        reads[branch + '_exact'] = '+, -, both or .: an anchored span exactly equals the complete selected witness, after reversing/complementing reverse traversal'
    return dict(schema='mitoweaver-bubble-audit-1', provenance='native pop events and actual carry spans; observed supports exclusively from build/read_paths.tsv',
                raw_event_fields=raw, read_fields=reads,
                carry_fields=dict(event_id=raw['event_id'], read=reads['read'], direction='+ or - relative to event orientation',
                                  start='zero-based inclusive index in the original observed retained-landmark path',
                                  end='zero-based exclusive index in that same path', changed='1 iff replacement landmark states differ'),
                event_json=dict(raw='fields defined in raw_event_fields', observed='per observed_features feature: support_group join and total distinct read IDs with mutually exclusive +, -, both counts',
                                zmw='distinct recognized movie/ZMW supports per feature, unknown read IDs per feature, and ZMWs with both weak and major evidence per call type',
                                witnesses='weak/major representative sequence metadata; available or unknown with explicit reason; walk_span_bp includes both anchors and each original ov/gap',
                                sequence_difference='common-end trimming of representative graph witness sequences: weak_minus_major_bp, common_prefix_bp, common_suffix_bp, weak_middle, major_middle, identical; not a variant caller or phased read sequence'),
                relations=dict(shared_anchor='events share an unoriented fork/merge vertex; key is vertex ID',
                               shared_arc='selected witnesses share an original graph arc; key is arc_id',
                               anchors_inside_witness='both unoriented inner anchors occur strictly inside each named outer witness; expand inner_event_ids x outer_witnesses excluding equal event IDs; a candidate nesting relation, not proof of phase or physical locus identity'),
                relation_fields=dict(kind='relation type', key='shared_anchor: vertex ID; shared_arc: original arc ID; anchors_inside_witness: sorted pair of unoriented inner anchor vertex IDs',
                                     event_ids='all events in a shared_anchor/shared_arc group', inner_event_ids='inner events with the same anchor pair',
                                     outer_witnesses='objects with event_id and branch (weak or major)', self_pairs_excluded='always true: a containment group never relates an event to itself'),
                limitations=['Witnesses and their representative sequences can combine edges from different reads.',
                             'Carried paths and carry counts never establish observed allele support or sequence phase.',
                             'First-edge read counts can differ from stored arc support because adjacency alone does not reconstruct the original HPC gap gate.',
                             'Repeated visits on either strand count once per read/event/feature; both is its own category.',
                             'Recognized ZMW grouping reports shared sequencing wells, not proof of independent biological molecules or phase.',
                             'Related events are not assumed to be independent physical loci; source and biological mechanism remain unknown.'])


def export(build, destination):
    """Write normalized observed supports: shared witnesses share evidence, never duplicated votes."""
    build, destination = Path(build), Path(destination)
    events = _events(build)
    by_id = {b['event_id']: b for b in events}
    ust, vlen, sequences, arcs = _geometry(build)
    groups, group_keys, event_groups = [], {}, {}
    first = collections.defaultdict(set)
    def group(kind, states):
        key = (kind, tuple(states))
        if key not in group_keys:
            group_keys[key] = len(groups)
            groups.append(dict(support_group=f's{len(groups)}', kind=kind, states=list(states)))
        return group_keys[key]
    for b in events:
        mapping = {}
        for branch in ['weak', 'major']:
            path = b[branch + '_path']; a, c = path[:2]
            edge = arcs.get((a, c))
            if edge is None or edge['arc_id'] != b[branch + '_arc'] or edge['reads'] != b[branch + '_reads']:
                raise ValueError(f'{b["event_id"]} {branch} first edge disagrees with observed graph')
            fi = group('first', path[:2]); an = group('anchored', path[:2] + path[-1:]); ex = group('exact', path)
            mapping.update({branch + '_first': fi, branch + '_anchored': an, branch + '_exact': ex})
            first[(a, c)].add((fi, an, ex, 1)); first[(c ^ 1, a ^ 1)].add((fi, an, ex, 2))
        event_groups[b['event_id']] = mapping
    # Read indices use the input's strict unique-ID order. Packing the two strand
    # bits keeps exact membership sets compact without hashes or approximate joins.
    memberships = [array('Q') for _ in groups]
    read_ids = []
    actual = {b['event_id']: collections.Counter() for b in events}
    carry_by_read = collections.defaultdict(list)
    for row in _rows(build / 'lossless' / 'bubble_carries.tsv'):
        if row['event_id'] not in by_id or row['direction'] not in ['+', '-']:
            raise ValueError('invalid carry event or direction')
        carry_by_read[row['read']].append(dict(row, start=int(row['start']), end=int(row['end']), changed=int(row['changed'])))
    destination.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.bubbles-', dir=destination) as temp:
        temp = Path(temp)
        n_reads = carried_reads = 0
        for read, states in reference.read_state_paths(build, ust):
            read_index = len(read_ids)
            read_ids.append(read)
            n_reads += 1
            marks = collections.defaultdict(int)
            for i, pair in enumerate(zip(states, states[1:])):
                for fi, an, ex, direction in first.get(pair, ()):
                    marks[fi] |= direction
                    path = groups[ex]['states']
                    span = _anchored(states, i, direction, dict(fork=path[0], merge=path[-1]), vlen)
                    if span is not None:
                        marks[an] |= direction
                        if span == path:
                            marks[ex] |= direction
            traces = carry_by_read.pop(read, ())
            carried_reads += bool(traces)
            seen_events = set()
            for trace in traces:
                eid, start, end = trace['event_id'], trace['start'], trace['end']
                if not (0 <= start < end <= len(states)):
                    raise ValueError(f'carry interval outside observed path: {read} {eid}')
                old, new = states[start:end], by_id[eid]['major_path']
                oriented = old if trace['direction'] == '+' else [x ^ 1 for x in reversed(old)]
                if oriented[:2] != [by_id[eid]['fork'], by_id[eid]['weak']] or oriented[-1] != by_id[eid]['merge']:
                    raise ValueError(f'carry span does not traverse its own weak branch and anchors: {read} {eid}')
                if trace['direction'] == '-':
                    new = [x ^ 1 for x in reversed(new)]
                if trace['changed'] != int(old != new):
                    raise ValueError(f'carry changed flag disagrees with observed states: {read} {eid}')
                actual[eid]['carry_spans'] += 1; actual[eid]['changed_spans'] += trace['changed']
                if eid not in seen_events:
                    actual[eid]['carry_reads'] += 1; seen_events.add(eid)
            for gi, bits in sorted(marks.items()):
                memberships[gi].append((read_index << 2) | bits)
        if carry_by_read:
            raise ValueError('carry trace contains read IDs absent from observed input')
        # Different definitions often happen to have exactly the same observed
        # read/strand set. Retain every definition, but store that set once. Equality
        # is on the complete packed content, so hash collisions cannot merge sets.
        observation_sets, observation_ids = [], {}
        for gi in range(len(groups)):
            key = memberships[gi].tobytes()
            if key not in observation_ids:
                observation_ids[key] = len(observation_sets)
                observation_sets.append(memberships[gi])
            groups[gi]['observation_set'] = observation_ids[key]
            memberships[gi] = None
        del memberships, observation_ids
        counts = [collections.Counter() for _ in observation_sets]
        wells = [collections.defaultdict(int) for _ in observation_sets]
        unknown = collections.Counter()
        with open(temp / 'reads.tsv', 'w') as f:
            writer = csv.DictWriter(f, fieldnames=READ_FIELDS, delimiter='\t', lineterminator='\n', quoting=csv.QUOTE_NONE, quotechar=None)
            writer.writeheader()
            for ri, read in enumerate(read_ids):
                zmw = _zmw(read)
                writer.writerow(dict(read_index=ri, read=read, zmw=zmw or 'unknown', zmw_status='recognized' if zmw else 'unknown'))
        # Long movie/read IDs are kept once. The fully explicit membership table
        # uses dictionary indices and standard gzip, without approximating support.
        with gzip.GzipFile(filename=temp / 'support_reads.tsv.gz', mode='wb', compresslevel=6, mtime=0) as compressed, io.TextIOWrapper(compressed) as f:
            writer = csv.DictWriter(f, fieldnames=MEMBERSHIP_FIELDS, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for oi, members in enumerate(observation_sets):
                for packed in members:
                    read, direction = read_ids[packed >> 2], _direction(packed & 3)
                    zmw = _zmw(read)
                    counts[oi][direction] += 1; counts[oi]['total'] += 1
                    if zmw:
                        wells[oi][zmw] += 1
                    else:
                        unknown[oi] += 1
                    writer.writerow(dict(observation_set=f'o{oi}', read_index=packed >> 2, direction=direction))
        del observation_sets
        fields = ['event_id', 'fork', 'merge', 'weak_arc', 'major_arc', 'weak_reads', 'major_reads'] + FEATURES + [
            'carry_eligible', 'carry_reads', 'carry_spans', 'changed_spans', 'sequence_difference_status']
        with open(temp / 'events.jsonl', 'w') as js, open(temp / 'events.tsv', 'w') as tab, open(temp / 'sequences.fa', 'w') as fa:
            w = csv.DictWriter(tab, fieldnames=fields, delimiter='\t', lineterminator='\n'); w.writeheader()
            for b in events:
                eid = b['event_id']; mapping = event_groups[eid]
                for key in ['carry_reads', 'carry_spans', 'changed_spans']:
                    if actual[eid][key] != b[key]:
                        raise ValueError(f'{eid} {key} disagrees between raw event and actual carry trace')
                witness, seqs = {}, {}
                for branch in ['weak', 'major']:
                    witness[branch], seqs[branch] = _witness_sequence(b[branch + '_path'], vlen, sequences, arcs)
                    if witness[branch]['walk_span_bp'] != b[branch + '_span_bp']:
                        raise ValueError(f'{eid} {branch} complete span disagrees with the recorded witness and original graph')
                    if seqs[branch] is not None:
                        fa.write(f'>{eid}/{branch}\n{seqs[branch]}\n')
                diff = _sequence_difference(seqs['weak'], seqs['major'])
                obs = {feature: dict(support_group=groups[gi]['support_group'], **{d: counts[groups[gi]['observation_set']][d] for d in ['total', '+', '-', 'both']})
                       for feature, gi in mapping.items()}
                omap = {feature: groups[gi]['observation_set'] for feature, gi in mapping.items()}
                zmw = dict(support={feature: len(wells[oi]) for feature, oi in omap.items()},
                           unknown_read_ids={feature: unknown[oi] for feature, oi in omap.items()},
                           conflicts={kind: len(wells[omap['weak_' + kind]].keys() & wells[omap['major_' + kind]].keys())
                                      for kind in ['first', 'anchored', 'exact']})
                js.write(json.dumps(dict(raw=b, observed=obs, zmw=zmw, witnesses=witness, sequence_difference=diff), sort_keys=True) + '\n')
                row = {k: b[k] for k in fields if k in b}
                row.update({k: obs[k]['total'] for k in FEATURES}); row['sequence_difference_status'] = diff['status']; w.writerow(row)
        with open(temp / 'support_groups.tsv', 'w') as f:
            w = csv.DictWriter(f, fieldnames=['support_group', 'kind', 'states', 'observation_set'], delimiter='\t', lineterminator='\n'); w.writeheader()
            for g in groups:
                w.writerow(dict(g, states=','.join(map(str, g['states'])), observation_set=f'o{g["observation_set"]}'))
        relationship_count = 0
        with open(temp / 'relations.jsonl', 'w') as f:
            for relation in _relations(events, arcs):
                f.write(json.dumps(relation, sort_keys=True) + '\n'); relationship_count += 1
        # Carry spans retain event identity; normalization never changes their counts.
        (temp / 'carries.tsv').write_bytes((build / 'lossless' / 'bubble_carries.tsv').read_bytes())
        summary = dict(schema='mitoweaver-bubble-audit-1', events=len(events), observed_reads=n_reads, support_groups=len(groups), observation_sets=len(counts),
                       high_support_popped_forks=len({b['fork'] >> 1 for b in events if b['weak_reads'] >= 50 and b['weak_reads'] >= .2 * b['major_reads']}),
                       carry_eligible_events=sum(b['carry_eligible'] for b in events), events_carried=sum(bool(b['carry_spans']) for b in events),
                       carried_read_ids=carried_reads, carry_spans=sum(b['carry_spans'] for b in events),
                       changed_spans=sum(b['changed_spans'] for b in events), relation_records=relationship_count, sequence_phase_evidence=False)
        schema = _schema()
        schema['observed_features'] = {k: schema['read_fields'][k] for k in FEATURES}
        schema['read_fields'] = dict(read_index='zero-based index in the original unique-read input order; dictionary includes all checked reads',
                                    read='exact original read ID',
                                    zmw='recognized standard PacBio movie/ZMW or unknown', zmw_status='recognized or unknown; unknown IDs are never merged')
        schema['membership_fields'] = dict(observation_set='join support_groups.tsv observation_set: exact full read/direction sets are stored once',
                                          read_index='join reads.tsv read_index', direction='+, -, or both relative to the support group oriented states')
        schema['support_group_fields'] = dict(support_group='deterministic ID within this audit; join events.jsonl observed.<feature>.support_group', kind='first, anchored, or exact',
                                             states='first: two consecutive states; anchored: fork, first-branch state, merge; exact: complete witness including anchors',
                                             observation_set='join support_reads.tsv.gz; different definitions keep distinct support_group IDs even when complete observed read/direction sets are equal')
        schema['joins'] = 'events.jsonl observed.<feature>.support_group -> support_groups.tsv support_group -> observation_set -> support_reads.tsv.gz -> read_index -> reads.tsv. The membership file is ordinary gzip-compressed TSV. Read dictionary membership alone does not mean support. Equality-based normalization retains all events, definitions and observations, including empty sets; carry spans remain event-specific. ZMW totals and conflicts are exactly reconstructable by grouping recognized read-dictionary ZMWs after this join; unknown IDs are never merged.'
        schema['event_tsv_fields'] = {k: (schema['raw_event_fields'].get(k) or ('distinct observed read IDs; see observed_features' if k in FEATURES else 'available or unknown')) for k in fields}
        schema['summary_fields'] = dict(schema='audit schema identifier', events='number of popped branch events', observed_reads='number of input read IDs checked',
                                       support_groups='unique observed support definitions; normalization never merges different definitions',
                                       observation_sets='unique exact sets of (read ID, relative direction), shared only when complete memberships match',
                                       high_support_popped_forks='distinct unoriented fork vertices with weak first-edge support >=50 and >=20% of major; not physical loci',
                                       carry_eligible_events='events passing final carry safeguards', events_carried='events with an applied carry span',
                                       carried_read_ids='distinct read IDs with any applied span', carry_spans='all applied spans', changed_spans='applied spans changing landmark states',
                                       relation_records='number of relation/group records', sequence_phase_evidence='always false: graph witnesses and carry are not phase evidence')
        (temp / 'schema.json').write_text(json.dumps(schema, indent=1) + '\n')
        (temp / 'summary.json').write_text(json.dumps(summary, indent=1) + '\n')
        for name in ['reads.tsv', 'support_reads.tsv.gz', 'support_groups.tsv', 'carries.tsv', 'events.jsonl', 'events.tsv',
                     'relations.jsonl', 'sequences.fa', 'schema.json', 'summary.json']:
            os.replace(temp / name, destination / name)
    return dict(summary, directory=str(destination))
