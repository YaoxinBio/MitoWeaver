"""Concrete sequence options with explicit structural ownership and unchanged observed-event identities."""
import collections
import itertools

from .catalogue_diagnostics import _id
from .graph import flip
from .junctions import _end_in, _end_out


def reverse(path):
    return tuple(flip(node) for node in reversed(path))


def canonical(path):
    path = tuple(path)
    return min(path, reverse(path))


def node_strings(path):
    return [n + o for n, o in path]


def _edges(path):
    return {frozenset([(a[0], _end_out(a)), (b[0], _end_in(b))]) for a, b in zip(path, path[1:])}


def _supports(patterns, paths, mt_reads):
    starts = collections.defaultdict(set)
    for pattern in patterns:
        starts[pattern[0]].add(pattern)
        rev = reverse(pattern)
        starts[rev[0]].add(rev)
    support = collections.defaultdict(set)
    for read, path in paths.items():
        if read not in mt_reads:
            continue
        for k, node in enumerate(path):
            for pattern in starts.get(node, ()):
                if tuple(path[k:k + len(pattern)]) == pattern:
                    support[canonical(pattern)].add(read.rsplit('#', 1)[0])
    return support


class Plan:
    def __init__(self, g, nb, snb, chains, paths, mt_reads, region_of, min_pair):
        self.loci, self.external, self.contexts, self.extra_paths = [], [], [], []
        self.ownership_conflicts = []
        self.context_conflicts = []
        self.g = g
        self.structural_member_of = dict(region_of)
        self.regions = set()
        self.min_pair = min_pair
        kind = {node[0]: chain['kind'] for chain in chains for node in chain['nodes']}
        owner = {node[0]: i for i, chain in enumerate(chains) for node in chain['nodes']}
        candidates = []
        for chain in chains:
            if chain['kind'] != 'bubble':
                continue
            minor, major = tuple(chain['nodes']), tuple(chain.get('major', ()))
            row = dict(locus_id=_id('V', canonical(minor)), minor=node_strings(minor), major=node_strings(major),
                       status='unresolved', reason=None, mode=None, anchors=[], extra_exits=[], affected_cells=[])
            self.loci.append(row)
            if not major or any((a, b) not in g.links for path in (minor, major) for a, b in zip(path, path[1:])):
                row['reason'] = 'invalid_recorded_allele_path'; continue
            a, b = (major[0][0], _end_in(major[0])), (major[-1][0], _end_out(major[-1]))
            left, right = snb.get(a, set()), snb.get(b, set())
            if len(left) != 1 or len(right) != 1:
                row['reason'] = 'ambiguous_major_anchors'; continue
            ea, eb = next(iter(left)), next(iter(right))
            flank_a = (ea[0], '+' if ea[1] == 'T' else '-')
            flank_b = (eb[0], '+' if eb[1] == 'H' else '-')
            choices = [path for path in (minor, reverse(minor))
                       if nb.get((path[0][0], _end_in(path[0])), {}).get(ea, 0) >= min_pair and
                       nb.get((path[-1][0], _end_out(path[-1])), {}).get(eb, 0) >= min_pair]
            if len(choices) != 1 or ea[0] in {n for n, _ in major} or eb[0] in {n for n, _ in major}:
                row['reason'] = 'unmatched_or_ambiguous_allele_anchors'; continue
            minor = choices[0]
            whole_major, whole_minor = (flank_a,) + major + (flank_b,), (flank_a,) + minor + (flank_b,)
            if any((x, y) not in g.links for path in (whole_major, whole_minor) for x, y in zip(path, path[1:])):
                row['reason'] = 'missing_allele_graph_edge'; continue
            if reverse(whole_major) < whole_major:
                whole_major, whole_minor = reverse(whole_major), reverse(whole_minor)
                major, minor, ea, eb = reverse(major), reverse(minor), eb, ea
            row.update(major=node_strings(major), minor=node_strings(minor), anchors=[''.join(ea), ''.join(eb)])
            main_edges = _edges(whole_minor)
            extras = {}
            for node, _ in minor:
                for end in ((node, 'H'), (node, 'T')):
                    for other, count in nb.get(end, {}).items():
                        key = frozenset([end, other])
                        if key in main_edges:
                            continue
                        destination = kind.get(other[0])
                        eligible = count >= min_pair and (other[0] in region_of or
                                   destination not in ('tip', 'rare', 'bubble', None))
                        unknown = count >= min_pair and destination in ('bubble', None) and other[0] not in {n for n, _ in minor}
                        extras[key] = dict(ends=sorted(''.join(e) for e in key), reads=count,
                                           destination_kind=destination, eligible=eligible, eligibility_unknown=unknown)
            row['extra_exits'] = sorted(extras.values(), key=lambda item: item['ends'])
            candidates.append((row, whole_major, whole_minor))
            memberships = {region_of.get(n) for n, _ in major}
            if len(memberships) == 1 and None not in memberships:
                rid = next(iter(memberships))
                if any(n in region_of and region_of[n] != rid for n, _ in minor):
                    row['reason'] = 'conflicting_region_ownership'; continue
                row.update(mode='region_options', region=rid)
            elif memberships == {None} and len({owner.get(n) for n, _ in major}) == 1 and \
                    all(kind.get(n) not in ('tip', 'rare', 'bubble', None) for n, _ in major):
                row['mode'] = 'external_lifting'
                if any(exit['eligible'] or exit['eligibility_unknown'] for exit in row['extra_exits']):
                    row['reason'] = 'external_eligible_or_unknown_outlet'; continue
            else:
                row['reason'] = 'cross_region_or_conflicting_structural_ownership'; continue

        # Different alleles of the same anchored major path are one locus. Distinct loci must not replace
        # each other's anchors: disjoint interiors alone do not make their substitutions independent.
        conflicts = {}
        for i, (a, major_a, minor_a) in enumerate(candidates):
            nodes_a = {n for path in (major_a[1:-1], minor_a[1:-1]) for n, _ in path}
            anchors_a = {major_a[0][0], major_a[-1][0]}
            for b, major_b, minor_b in candidates[i + 1:]:
                nodes_b = {n for path in (major_b[1:-1], minor_b[1:-1]) for n, _ in path}
                anchors_b = {major_b[0][0], major_b[-1][0]}
                if major_a == major_b:
                    continue
                shared = nodes_a & nodes_b
                dependent = (nodes_a & anchors_b) | (nodes_b & anchors_a)
                if shared or dependent:
                    reason = 'overlapping_locus_ownership' if shared else 'dependent_locus_anchors'
                    for row, other in ((a, b), (b, a)):
                        conflicts.setdefault(row['locus_id'], reason)
                        row.setdefault('ownership_dependencies', []).append(dict(locus_id=other['locus_id'],
                            reason=reason, shared_interiors=sorted(shared), replaced_anchors=sorted(dependent)))
        patterns = {piece for _, a, b in candidates for path in (a, b) for piece in (path, path[:2], path[-2:])}
        support = _supports(patterns, paths, mt_reads)
        external = collections.defaultdict(list)
        for row, major, minor in candidates:
            major_reads, minor_reads = support[canonical(major)], support[canonical(minor)]
            row.update(major_spanning_reads=len(major_reads), minor_spanning_reads=len(minor_reads),
                       major_read_ids=sorted(major_reads), minor_read_ids=sorted(minor_reads))
            row['flank_support'] = [dict(allele=allele, side=side,
                                        ends=[part[0][0] + _end_out(part[0]), part[1][0] + _end_in(part[1])],
                                        reads=len(support[canonical(part)]), read_ids=sorted(support[canonical(part)]))
                                    for allele, path in (('major', major), ('minor', minor))
                                    for side, part in (('left', path[:2]), ('right', path[-2:]))]
            if row['reason'] is not None:
                continue
            if row['locus_id'] in conflicts:
                row['reason'] = conflicts[row['locus_id']]; continue
            if row['mode'] == 'region_options':
                self.structural_member_of.update({n: row['region'] for n, _ in minor[1:-1]})
                self.regions.add(row['region'])
                row.update(status='represented', reason='complete_region_options_required')
            elif len(minor_reads) >= min_pair:
                external[major].append((minor, row))
                self.extra_paths.append(minor)
                row.update(status='represented', reason='complete_allele_lifting')
            else:
                row['reason'] = 'insufficient_complete_allele_support'
        self.external = [(major, sorted(options, key=lambda option: option[0])) for major, options in sorted(external.items())]

    def expanded_context(self, rid, ea, eb, ways):
        """All complete pair reads contribute support; only independently supported full paths may be emitted."""
        context_id = _id('CTX', (rid, sorted([ea, eb])))
        reads = set().union(*ways.values())
        options, records = [], []
        for path, support in sorted(ways.items()):
            full = ((ea[0], '+' if ea[1] == 'T' else '-'),) + tuple(path) + ((eb[0], '+' if eb[1] == 'H' else '-'),)
            valid = all((a, b) in self.g.links for a, b in zip(full, full[1:]))
            admitted = len(support) >= self.min_pair and valid
            option_id = _id('OPT', (context_id, canonical(path)))
            records.append(dict(option_id=option_id, inner=node_strings(path), reads=len(support),
                                read_ids=sorted(support), admitted=admitted,
                                reason='missing_graph_edge' if not valid else 'complete_path_supported' if admitted
                                else 'insufficient_complete_path_support'))
            if admitted:
                options.append(dict(inner=path, reads=len(support), option_id=option_id))
        record = dict(context_id=context_id, region=rid, ends=[''.join(ea), ''.join(eb)], reads=len(reads),
                      read_ids=sorted(reads), options=records,
                      status='represented' if options else 'no_supported_inner_option')
        if ea <= eb:
            self.contexts.append(record)
        return options, record

    def lift(self, nodes):
        """Lazy independent full-locus substitutions, including occurrences crossing the circular start."""
        nodes = tuple(nodes)
        n = len(nodes)
        occurrences = []
        for major, options in self.external:
            for oriented, reverse_locus in ((major, False), (reverse(major), True)):
                if len(oriented) > n + 1:
                    continue
                for start in range(n):
                    if all(nodes[(start + k) % n] == node for k, node in enumerate(oriented)):
                        lo, length = (start + 1) % n, len(oriented) - 2
                        alternatives = [(oriented[1:-1], None)]
                        alternatives += [((reverse(minor) if reverse_locus else minor)[1:-1],
                                          dict(locus_id=row['locus_id'], orientation='r' if reverse_locus else 'f',
                                               reads=row['minor_spanning_reads'])) for minor, row in options]
                        occurrences.append((lo, length, alternatives))
        if not occurrences:
            yield list(nodes), []
            return
        occupied = set()
        for lo, length, _ in occurrences:
            positions = {(lo + k) % n for k in range(length)}
            if occupied & positions:
                raise ValueError('overlapping concrete allele occurrences escaped ownership validation')
            occupied |= positions
        # Cut at the start of an interval, or outside intervals, never inside a replacement.
        inside = {(lo + k) % n for lo, length, _ in occurrences for k in range(1, length)}
        cut = next(k for k in range(n) if k not in inside)
        ring = nodes[cut:] + nodes[:cut]
        spans = sorted(((lo - cut) % n, length, options) for lo, length, options in occurrences)
        for choices in itertools.product(*(span[2] for span in spans)):
            if not any(evidence for _, evidence in choices):
                yield list(nodes), []
                continue
            result, selected, before = [], [], 0
            for (lo, length, _), (replacement, evidence) in zip(spans, choices):
                result.extend(ring[before:lo])
                position = len(result)
                result.extend(replacement); before = lo + length
                if evidence:
                    selected.append(dict(evidence, position=position))
            result.extend(ring[before:])
            yield result, selected

    def summary(self):
        unresolved = sum(row['status'] == 'unresolved' for row in self.loci)
        bad_contexts = sum(row['status'] != 'represented' for row in self.contexts)
        status = 'none' if not self.loci else 'partial' if unresolved or bad_contexts or self.ownership_conflicts else 'represented'
        return dict(variant_representation_status=status, variant_loci=len(self.loci),
                    variant_loci_represented=len(self.loci) - unresolved, variant_loci_unresolved=unresolved,
                    variant_contexts_unresolved=bad_contexts, variant_ownership_conflicts=len(self.ownership_conflicts),
                    variant_context_ownership_conflicts=len(self.context_conflicts),
                    variant_ledger_file='catalogue_variants.json')

    def ledger(self):
        return dict(schema_version=1, id_scope='same named graph and canonical complete structural/allele key',
                    phase_scope='local complete-path read support; combinations do not establish whole-circuit allele phase',
                    choice_position_scope='zero-based index of the replacement start in the emitted concrete node_walk',
                    summary=self.summary(), loci=self.loci, contexts=sorted(self.contexts, key=lambda row: row['context_id']),
                    ownership_conflicts=self.ownership_conflicts, context_conflicts=self.context_conflicts)
