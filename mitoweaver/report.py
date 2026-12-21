"""README.md of a MitoWeaver run: the answer to three questions, for a person or an agent reading the output directory
without the code: which sub-conformations the sample has, how sure the reads make them, and what is not
resolved. Built from mitoweaver.json and the tables only; COLUMNS.md (copied next to it) defines every column."""
import collections
import csv
import os
import shutil

from . import qc

HERE = os.path.dirname(os.path.abspath(__file__))
SHOW = 25                         # rows shown per table; the TSV has them all


def _rows(path):
    return list(csv.DictReader(open(path), delimiter='\t')) if os.path.exists(path) else []


def _table(head, rows):
    out = ['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)]
    out += ['| ' + ' | '.join(str(x) for x in r) + ' |' for r in rows]
    return '\n'.join(out)


def _kb(bp):
    return f'{int(bp) / 1000:.1f} kb'


def _detail(s):
    return dict(kv.split('=', 1) for kv in s.split(';')) if s and s != '.' else {}


def reads_table(src_tsv, path, numt_tsv=None, overrides=None):
    """reads.tsv: the read sources (source first; overrides: {read: source} set after classification, nuclear_numt),
    and the NUMT allele typing when given"""
    sites = {r['read']: r for r in _rows(numt_tsv)} if numt_tsv and os.path.exists(numt_tsv) else {}
    with open(path, 'w') as f:
        f.write('read\tsource\tnuc_only_bp\tshared_bp\tmt_edits_kb\tnuc_edits_kb' +
                ('\tsite_call\tsite_numt\tnumt_alleles\tmt_alleles' if sites else '') + '\n')
        for r in _rows(src_tsv):
            x = sites.get(r['read'])
            extra = (f"\t{x['site_call']}\t{x['numt']}\t{x['numt_alleles']}\t{x['mt_alleles']}" if x else
                     '\tno_sites\t.\t0\t0') if sites else ''
            f.write(f"{r['read']}\t{(overrides or {}).get(r['read'], r['source'])}\t{r['nuc_only_bp']}\t{r['shared_bp']}\t{r['mt_edits_kb']}\t{r['nuc_edits_kb']}{extra}\n")


def _more(shown, total, where):
    return f' ({total - shown} more in {where})' if total > shown else ''


def write(out, doc):
    shutil.copy(os.path.join(HERE, 'COLUMNS.md'), out + 'COLUMNS.md')
    res = doc.get('results', {})
    g, jn, ci, rd = res.get('mt_graph', {}), res.get('junctions', {}), res.get('circuits'), res.get('reads', {})
    units = _rows(out + 'junctions.tsv')
    by = lambda kind: [u for u in units if u['kind'] == kind]
    circuits = _rows(out + 'circuits.tsv') if ci is not None else []
    zero = [c for c in circuits if c['layer'] == '0']
    st = _rows(out + 'states.tsv')
    states = {r['unit']: r for r in st if r['component'] == '0'}
    subs = {}
    for r in st:
        if r['component'] != '0':
            subs.setdefault(r['unit'], []).append(r)
    reps = by('repeat_region') + by('zero_length')
    lk = jn.get('linkage', {})

    items = []
    for u in by('long_stem'):
        d = _detail(u['detail'])
        items.append(f"- **{u['unit']}** long stem ({d.get('stem_kind', '?')}, {_kb(u['bp'])}, fork {d.get('fork')}): "
                     f"{u['spanning_reads']} reads span it, so which branch at the fork pairs with which on the far side is "
                     f"not measured; circuits walking it list it in long_stems.")
    for u in reps:
        if u['partial_reads'] not in ('.', '') and int(u['partial_reads']) > int(u['spanning_reads']):
            items.append(f"- **{u['unit']}** ({_kb(u['bp'])}): more reads end inside ({u['partial_reads']}) than pass "
                         f"through ({u['spanning_reads']}); its pairings rest on the reads that pass.")
    if zero:
        unt = [c['circuit'] for c in zero if c.get('untestable', '0') not in ('0', '.')]
        if unt:
            items.append(f"- {len(unt)} of {len(zero)} layer-0 circuits combine adjacent junction choices no read spans "
                         f"(untestable): {', '.join(unt[:12])}{_more(min(12, len(unt)), len(unt), 'circuits.tsv')}.")
    if ci is not None:
        off = ci.get('segments_off_layer0', [])
        for flag, text in ((True, 'are seen only on higher-layer circuits in the enumerated catalogue'),
                           (False, 'have not been seen on any enumerated circuit')):
            seg = [x for x in off if x.get('in_higher_layer', True) == flag]
            if seg:
                items.append(f"- {len(seg)} single-copy segments ({sum(x['bp'] for x in seg)} bp) {text}: " +
                             ', '.join(f"{x['nodes']} ({x['bp']} bp)" for x in seg[:12]) +
                             _more(min(12, len(seg)), len(seg), 'mitoweaver.json results.circuits.segments_off_layer0') + '.')
        if off and ci.get('truncated'):
            items.append('- The catalogue is truncated: unenumerated walks may still cover these segments or put '
                         'them on layer 0. These observations do not establish their absence from closed walks.')
        un = ci.get('share_unpassed_groups', [])
        if un:
            items.append(f"- {len(un)} read-count groups are passed by no circuit in the bounded catalogue "
                         f"(left out of share_ref; counts are summed cell votes, not independent reads): " +
                         ', '.join(f"{x['group']} ({x['reads']} cell votes)" +
                                   (f" [{x['group_id']}]" if x.get('group_id') else '') for x in un[:8]) +
                         _more(min(8, len(un)), len(un), 'mitoweaver.json results.circuits.share_unpassed_groups') + '.')
        if ci.get('coverage_status') == 'complete' and ci.get('unpassed_observed_cells'):
            items.append(f"- **{ci['unpassed_observed_cells']} observed cells are not covered** by the bounded catalogue "
                         f"({ci['unpassed_observed_unique_reads']} distinct original reads support at least one; "
                         f"{ci['unpassed_observed_cell_support']} cell votes). A covered group may still contain "
                         f"uncovered observed cells. Full routes, stable IDs and inspectable blocking evidence are "
                         f"in catalogue_groups.tsv, catalogue_cells.tsv and catalogue_coverage.json; unknown reasons "
                         f"remain unknown. This is not evidence that the molecules are non-circular.")
        elif ci.get('coverage_status') == 'partial':
            items.append(f"- **Catalogue coverage is partial**: {ci.get('coverage_observed_cells_covered', 0)} observed "
                         f"cells are covered and {ci.get('coverage_observed_cells_not_seen', 0)} have not been seen in "
                         f"the truncated catalogue. The latter are not established unpassed cells.")
        if ci.get('visit_bound_cells'):
            items.append(f"- **Visit-bound evidence**: {ci['visit_bound_cells']} uncovered observed cells have "
                         f"read-supported closed-walk witnesses exceeding an existing segment visit cap. "
                         f"The {ci['visit_bound_witnesses']} witnesses and their exact cap/support checks are in "
                         f"catalogue_coverage.json. These are diagnostic counterexamples to the catalogue bounds; "
                         f"they are not added to the catalogue or mixture fit and do not establish whole molecules.")
        if ci.get('junction_context_unrepresented_cells') or ci.get('junction_context_noncyclic_cells'):
            items.append(f"- **Junction context evidence**: {ci.get('junction_context_unrepresented_cells', 0)} "
                         f"uncovered cells require a junction absent from all allowed concrete contexts; "
                         f"{ci.get('junction_context_noncyclic_cells', 0)} require a junction outside every directed "
                         'structural cycle. Reconstructable context and cycle certificates are in '
                         'catalogue_context_graph.json and catalogue_coverage.json. These evidence counts may '
                         'overlap each other and existing blocking reasons. These are limits of the '
                         'current catalogue model; local edge support alone does not establish a complete pairing.')
        if ci.get('junction_context_incomplete_cells'):
            items.append(f"- Context inventories are incomplete for {ci['junction_context_incomplete_cells']} "
                         'uncovered cells. An incomplete inventory does not establish that a junction is absent.')
        if ci.get('transition_reuse_bound_cells'):
            items.append(f"- **Transition-use evidence**: {ci['transition_reuse_bound_cells']} uncovered cells have "
                         'a complete exclusion certificate for the single-use transition limit and an exact '
                         'closed-walk witness that repeats a transition. The diagnostic walks are retained in '
                         'catalogue_coverage.json; they do not enter the catalogue or mixture fit. Their visit-cap '
                         'excesses are retained too: several catalogue constraints can apply to the same cell.')
        if ci.get('witness_search_status') == 'search_incomplete':
            items.append('- The visit-bound witness search is incomplete because of a finite search budget or '
                         'a continuation guard. Cells without a completed obstruction certificate remain '
                         'unresolved; this is not evidence against circular molecules.')
    for kind, text in (('tip', 'tips (dead ends; no circle passes them)'),
                       ('rare_node', 'rare nodes (carried only by rare links; on no circuit)'),
                       ('variant', 'variants (minor alleles beside a major one)'),
                       ('rare_link', 'rare links (>= 3 reads, < 2 % at an end; not in the structural backbone, '
                                     'circuits may use them as minor transitions)')):
        us = by(kind)
        if us:
            show = {'variant': lambda u: f"{u['unit']} ({u['bp']} bp, {u['spanning_reads']} reads)",
                    'rare_link': lambda u: f"{u['unit']} ({u['ports']}, {u['spanning_reads']} reads)"}.get(
                kind, lambda u: f"{u['unit']} ({u['bp']} bp)")
            items.append(f"- {len(us)} {text}: " + ', '.join(map(show, us[:12])) +
                         _more(min(12, len(us)), len(us), 'junctions.tsv') + '.')
    nl = jn.get('nuclear_level_nodes', [])
    source_qc = qc.from_results(res)
    if source_qc['status'] == 'not_separated':
        items.insert(0, f"- **Source ambiguity**: mt per-copy depth {source_qc['mt_per_copy_depth']:.2f} is within "
                        f"the nuclear-level QC band (<= {source_qc['nuclear_level_fold']:g} x nuclear depth "
                        f"{source_qc['nuclear_depth']:.2f}). Depth alone cannot distinguish mt sequence from nuclear "
                        f"copies; low-depth nodes do not establish NUMT origin.")
    if nl:
        items.insert(0, f"- **{len(nl)} mt graph nodes ({sum(x['bp'] for x in nl)} bp) have a per-copy coverage at the nuclear "
                        f"level**. This depth flag does not assign sequence origin; inspect nuclear-flank and sequence "
                        f"evidence: " + ', '.join(f"{x['node']} ({x['bp']} bp, {x['coverage']} relative coverage)" for x in nl[:12]) +
                     _more(min(12, len(nl)), len(nl), 'mitoweaver.json results.junctions.nuclear_level_nodes') + '.')
    ds = res.get('depth_sensitivity') or {}
    if ds:
        held = ds.get('decisions_hold_for') or {}
        lo, hi = held.get('low'), held.get('high')
        line = (f"Nuclear depth: {', '.join(f'{k} {v:g}' for k, v in ds.get('estimates', {}).items())}; rules hold for "
                f"{lo or 0:g}-{'inf' if hi is None else format(hi, 'g')} x" +
                (f"; changed: {', '.join(ds['sensitive'])} (depth_sensitivity.tsv)." if ds.get('sensitive') else '.'))
        if ds.get('sensitive'):
            items.insert(0, f'- **{line}**')
        else:
            items.append(f'- {line}')
    if rd.get('unexplained'):
        items.append(f"- {rd['unexplained']} candidate reads have no source under the current rules (unexplained; reads.tsv); "
                     f"they are not in the mt graph.")
    audit = res.get('bubble_audit')
    if audit and audit.get('high_support_popped_forks'):
        items.append(f"- **Popped-branch evidence**: {audit['events']} simplification events at "
                     f"{audit['high_support_popped_forks']} high-support forks; {audit['carried_read_ids']} distinct "
                     f"reads received {audit['carry_spans']} applied carry spans. Overlapping/nested events are not "
                     f"independent physical loci. The observed first-edge, anchor-spanning and exact-witness support, "
                     f"strand/ZMW conflicts and actual carry records are retained in evidence/bubbles/. "
                     f"Representative graph sequences and carried paths do not establish observed allele phase.")

    L = []
    w = L.append
    w(f"# MitoWeaver: {doc['sample']}\n")
    w(f"MitoWeaver {doc['mitoweaver']['version']} ({doc['mitoweaver'].get('revision') or 'unknown revision'}). Everything below is taken "
      f"from the tables in this directory; COLUMNS.md defines every column and name (m12H, R1, C3, ...).\n")
    w('## In short\n')
    gq = res.get('graph_qc')
    if gq and gq.get('status') == 'provisional':
        w(f"- **PROVISIONAL — graph QC**: {', '.join(gq['rules'])} ({gq.get('n80')} NUMT loci, {gq.get('f5', 0):.0%} of them "
          f">= 5 % divergent; graph {_kb(gq.get('graph_bp') or 0)}). The graph may hold nuclear repeats or be incomplete: "
          f"repeat states and circuits below are not to be interpreted until the sources are resolved and the graph rebuilt.")
    elif gq and gq.get('status') == 'review':
        w(f"- **Graph QC: review** ({', '.join(gq['rules'])}; {gq.get('n80')} NUMT loci, {gq.get('f5', 0):.0%} >= 5 % "
          f"divergent, graph {_kb(gq.get('graph_bp') or 0)}).")
    cand = sum(v for k, v in rd.items() if k != 'nuclear_depth' and isinstance(v, int))
    w(f"- **mt graph**: {g.get('nodes')} nodes, {_kb(g.get('bp', 0))} of sequence (repeats counted once), "
      f"{g.get('links')} links, from {g.get('mt_reads')} mt reads" + (f" (of {cand} candidate reads)" if cand else '') + '.')
    w(f"- **Junctions**: {jn.get('repeat_regions', 0)} repeat regions and {jn.get('zero_length', 0)} zero-length "
      f"junctions whose pairings reads measure; {jn.get('long_stems', 0)} long stems fewer than 10 reads span "
      f"(pairing across them not measured).")
    if ci is not None:
        lay = ci.get('by_layer', {})
        through = ci.get('complete_through_layer')
        layered = bool(ci.get('truncated')) and through is not None and through >= 0   # layers 0..through complete
        stem0 = sum(1 for c in zero if c['long_stems'] != '.')
        unt0 = sum(1 for c in zero if c.get('untestable', '0') not in ('0', '.'))
        if 'structural_circuits' in ci:
            w(f"- **Candidate structures**: {ci['structural_by_layer'].get('0', 0)} layer-0 structural closed walks, "
              f"{ci['structural_circuits']} structural walks across all layers. They expand to {lay.get('0', 0)} "
              f"layer-0 concrete sequence paths and {ci['circuits']} concrete paths in all. Allele choices can "
              f"multiply sequence paths without adding structures; neither count establishes whole-molecule phase. "
              f"Both counts are " + (f"complete for layers 0..{ci['complete_through_layer']} and absent above (the listing passed the "
                  f"{ci['max_circuits']} cap)." if layered else
                  '**incomplete counts seen so far** because the catalogue is truncated.'
                  if ci['truncated'] else f"complete within the represented graph, support rules and visit bounds "
                                         f"(below the {ci['max_circuits']} concrete-path cap)."))
            w('- `catalogue_structures.tsv` groups concrete paths by structural_key and reports summed reference '
              'shares. The prior gives equal mass to structures, then to their distinct exact observation classes; '
              'indistinguishable paths within a class split its mass. This prevents duplication of an equivalent '
              'allele option from changing a structure\'s abundance solely through candidate count. The shares remain '
              'model reference values, not measured allele frequencies or molecule counts.')
        else:
            w(f"- **Candidate sub-conformations**: {lay.get('0', 0)} layer-0 circuits (closed walks using only major "
              f"transitions, {ci.get('transitions_major', '?')} in this sample). With the "
              f"{ci.get('transitions_minor', '?')} minor transitions there are {ci['circuits']} circuits in all, "
              f"{ci['compound']} compound. Total circuit counts grow with depth and should not be compared as "
              f"molecule counts. Enumerated within the structural backbone and segment visit limits; " +
              (f"complete for layers 0..{ci['complete_through_layer']} only (the listing passed the {ci['max_circuits']} cap)"
               if layered else
               '**truncated**' if ci['truncated'] else f"complete within those limits (below the {ci['max_circuits']} cap)") + '.')
        w(f"- **How sure**: each step of a circuit is measured, the whole molecule is not. Of the {len(zero)} layer-0 "
          f"circuits, {stem0} walk a long stem (pairing assumed) and {unt0} combine adjacent junction choices no read "
          f"spans; {ci['contradicted']} circuits in all combine choices the reads contradict. Linkage between junctions "
          f"was testable in {lk.get('testable', 0)} of {lk.get('strata', 0)} strata. `layer` counts minor transitions; "
          f"it is not a confidence. " + (
              f"share_ref is not estimated: {ci['share_skipped']}."
              if ci.get('share_skipped') else
              "share_ref is a reference value only; no fit was obtained within the configured tolerance search."
              if ci.get('share_fit') is None else
              f"share_ref is a reference value only (fit {ci['share_fit']}: the factor by which each count's ~2 SE "
              f"tolerance must widen before some mixture of circuits meets every count)."))
        if ci.get('catalogue_status') == 'empty':
            w('- **Catalogue status: empty**. No circuit was enumerated within the current representation, supported '
              'passages and visit bounds. Observed-cell coverage was still evaluated; this is not proof that the '
              'sample has no circular molecules.')
        if ci.get('variant_representation_status') == 'partial':
            w(f"- **Variant representation remains partial**: {ci.get('variant_loci_unresolved', 0)} unresolved "
              f"loci, {ci.get('variant_contexts_unresolved', 0)} unsupported or ambiguous contexts and "
              f"{ci.get('variant_ownership_conflicts', 0)} conflicting structural assignments. Original observations "
              f"remain in the coverage tables; inspect catalogue_variants.json for exact reasons.")
    o = (doc.get('stages', {}).get('oatk', {}).get('result') or {}).get('report') or {}
    if o.get('core_genes') is not None:
        tried = [f"{x['c_factor']} x" for x in o.get('attempts', [])]
        w(f"- **mt bait** (Oatk's mt contigs, which recruit the candidate reads): {o['mt_bp'] / 1000:.1f} kb carrying "
          f"{o['core_genes']} of {o['core_genes_of']} core mt genes, at a minimum k-mer coverage of {o['c_factor']} x "
          f"the nuclear peak" + (f" (tried {', '.join(tried)})" if len(tried) > 1 else '') + '.')
        if o.get('supplemental_nodes'):
            w(f"- **Supplemental recruitment bait**: {o['supplemental_nodes']} "
              f"sample mt-graph nodes contribute additional core-profile intervals. See bait_candidates.json/tsv "
              f"and supplemental_baits.fa. They recruit and explain reads; nuclear eligibility still uses the "
              f"primary organelle contigs. Inclusion is not proof of mitochondrial origin or final-graph recovery.")
    core = res.get('core_genes')
    if core and core.get('status') == 'done':
        w(f"- **Final-graph core-profile evidence** ({core['core_genes_of']} profiles): {core['present']} with present "
          f"homologous intervals, {core['partial']} partial, {len(core['not_detected'])} not detected; "
          f"{len(core['dead_end'])} have evidence only on dead-end nodes. These states do not establish intact CDS, "
          f"gene function or a complete mt genome. Oatk's bait count is a separate observation.")
    pt = res.get('plastid', {}).get('contigs', [])
    if pt:
        w(f"- **Plastid** (as Oatk assembled it, plastid.fa" + (' / plastid.gfa' if res['plastid'].get('graph') else '') +
          "): " + ', '.join(f"{c['bp']:,} bp{' circular' if c['circular'] else ''}" for c in pt) + '.')
    asm = res.get('assembly')
    if asm:
        w(f"- **Nuclear assembly**: {asm['numts']} NUMT loci ({asm['numt_bp'] / 1000:.1f} kb, {asm['anchored_both_edges']} with "
          f"reads crossing both edges into the chromosome; numts.tsv); {asm['organelle_contigs']} organelle contigs "
          f"({asm['organelle_contig_bp'] / 1000:.1f} kb) in the assembly, set aside.")
    nc = res.get('numt_catalogue')
    if nc:
        w(f"- **NUMT catalogue**: {nc['numts']} NUMTs ({nc['numt_mt_bp'] / 1000:.1f} kb of mt sequence) outside organelle "
          f"contigs ({nc.get('diverged_5pct', 0)} at >= 5 % divergence), {nc['supported_both_boundaries']} with >= 2 "
          f"reads aligned across each boundary ({nc['supported_mt_ge_2kb']} of them carrying >= 2 kb of mt); "
          f"numt_catalogue.tsv. Candidate reads only: a NUMT whose flanks no candidate read reaches is reported, not "
          f"supported.")
    of = res.get('orfs')
    if of:
        se = of.get('search', {})
        w(f"- **ORFs** (DNA ORFs >= 70 codons on graph windows; RNA editing not modelled): {of['orfs']}, "
          f"{of['spanning_links']} across a link; {of['read_supported']} whose structure mt reads carry at the "
          f"main-genome screen level ({of['read_supported_spanning_links']} across a link, {of['read_supported_tm_like']} "
          f"TM-like); orfs.tsv. Search bounds: {se.get('starts_path_capped', 0)} window starts hit the path limit, "
          f"{se.get('paths_cut_at_depth', 0)} paths were cut at the depth limit; an ORF not listed is not shown absent. "
          f"Whether one is absent from a normal cytoplasm or chimeric is a cohort question (mw chimeric).")
    w(f"- **Not resolved**: {len(items)} items, listed below." if items else "- **Not resolved**: nothing.")
    w(f"- **Warnings**: {len(doc.get('warnings', []))}" + (' (below).' if doc.get('warnings') else '.') + '\n')

    if circuits:
        w('## Candidate sub-conformations\n')
        w('Layer-0 circuits (only major transitions), longest first; phased / untestable / zero: pairs of consecutive '
          'junction choices along the circuit that reads made together / that no read spans / that reads span but never '
          'made. All circuits are in circuits.tsv; circuits.fa holds the layer-0 sequences (any other: '
          '`mw circuit . C12`).\n')
        w(_table(['circuit', 'length', 'compound', 'long stems walked', 'phased / untestable / zero', 'contradicted',
                  'share_ref'],
                 [[c['circuit'], _kb(c['bp']), 'yes' if c['compound'] == '1' else 'no', c['long_stems'],
                   f"{c.get('phased', '.')} / {c.get('untestable', '.')} / {c.get('zero', '.')}",
                   'yes' if c.get('contradicted') == '1' else 'no', c['share_ref']] for c in zero[:SHOW]]))
        w(_more(min(SHOW, len(zero)), len(zero), 'circuits.tsv').strip() + '\n' if len(zero) > SHOW else '')
        w('Circuits per layer: ' + ', '.join(f'layer {k}: {v}' for k, v in ci.get('by_layer', {}).items()) + '.\n')

    if reps:
        w('## Repeats\n')
        w('Each repeat region is a set of copies with entry and exit ports; the reads that pass it show which entry '
          'goes with which exit (states.tsv, pairings.tsv). Largest first. major share: reads on the best one-to-one '
          'pairing; V: association of entry and exit (0 freely mixed, near 1 strong); sub-tables: groups of ports that '
          'pair only among themselves, with the lowest V among them (a region can be locked overall and mix inside).\n')
        rows = []
        for u in reps[:SHOW]:
            s = states.get(u['unit'], {})
            sv = [float(x['cramers_v']) for x in subs.get(u['unit'], []) if x['cramers_v'] not in ('.', '')]
            rows.append([u['unit'], _kb(u['bp']) if u['bp'] != '0' else '0 (in the overlaps)', len(u['ports'].split(',')),
                         u['spanning_reads'], u['partial_reads'], s.get('major_share', '.'), s.get('cramers_v', '.'),
                         f"{len(subs.get(u['unit'], []))}" + (f" (min V {min(sv):.3f})" if sv else '')])
        w(_table(['unit', 'length', 'ports', 'reads through', 'reads ending inside', 'major share', "Cramer's V",
                  'sub-tables'], rows))
        w(_more(min(SHOW, len(reps)), len(reps), 'junctions.tsv and states.tsv').strip() + '\n')

    ns = res.get('numt_sites')
    cells = [r for r in _rows(out + 'pairings.tsv')
             if r.get('numt_typed_reads', '.') not in ('.', '0') or r.get('numt_copies', '0') not in ('.', '0')]
    if (ns and ns.get('numts')) or cells:
        w('## NUMT evidence\n')
        if ns and ns.get('numts'):
            m = ns.get('by_source', {}).get('mt', {})
            moved = rd.get('nuclear_numt', 0)
            w(f"The nuclear assembly holds {ns.get('numts', 0)} NUMTs near-identical to mt sequence (>= 2 kb, >= 99 %); "
              f"{ns.get('sites_kept', 0)} of their base differences from the mt reference are usable sites. Of the reads the "
              f"source score took for mt, {m.get('numt_strong', 0)} carry one NUMT's alleles at >= 2 sites and the mt allele at "
              f"none (reads.tsv site_call numt_strong): {moved} of them lie within the NUMT and are source nuclear_numt, out "
              f"of the mt graph; the others go on in mt sequence and stay mt. {m.get('numt_weak', 0)} carry one NUMT allele "
              f"(numt_weak, still mt: the pairings scenario column), {m.get('mt_sites', 0)} the mt allele. Reads covering no "
              f"site cannot be typed.\n")
        if cells:
            w('Cells a NUMT copies, or holding numt_weak reads. "share without typed" treats those reads as nuclear '
              '(a scenario, not a bound); "expected NUMT reads" is what the copies can give from their edge depth '
              '(pairings.tsv).\n')
            w(_table(['unit', 'pairing', 'mt reads', 'share', 'typed', 'share without typed', 'NUMT copies',
                      'expected NUMT reads'],
                     [[r['unit'], f"{r['port_a']} / {r['port_b']}", r['mt_reads'], r['mt_share'], r['numt_typed_reads'],
                       r['mt_share_excl_numt_typed'], r['numt_copies'], r['expected_numt_reads']] for r in cells[:SHOW]]))
            w(_more(min(SHOW, len(cells)), len(cells), 'pairings.tsv').strip() + '\n')

    if core and core.get('status') == 'done':
        w('## Core-profile evidence on the final graph\n')
        w('`present` means a credible homologous interval without visible query-boundary truncation; `partial` means '
          'boundary truncation or only a candidate graph join. `not_detected` is limited to the scanned nodes and local '
          'walks, and does not establish biological loss or nuclear transfer. Structure is reported separately: a '
          'present interval on a dead-end node does not repair a structural gap. HMM fractions are measurements, not '
          'thresholds certifying a complete CDS. Whole-walk support uses carried read paths and cannot establish '
          'observed allele phase. Full intervals and scan provenance remain in core_genes.json and core_gene_scan/.\n')
        w(_table(['profile', 'homology', 'structure', 'nodes', 'best-hit model fraction'],
                 [[row['gene'], row['sequence_status'], row['structure_status'], ','.join(row['nodes']) or '.',
                   f"{row['best_hit_model_fraction']:.3f}"] for row in core['genes']]))
        recovered = [row for row in core['genes'] if row['gene'] in o.get('core_missing', []) and
                     row['sequence_status'] == 'present']
        if recovered:
            w('\nAbsent from selected Oatk bait but present as final-graph homologous intervals: ' +
              ', '.join(f"{row['gene']} ({row['structure_status']})" for row in recovered) +
              '. This updates the location of the evidence, not gene-function or molecule-completeness claims.\n')
        if core.get('catalogue_status') == 'truncated':
            w('Circuit coverage was checked only in the truncated catalogue; a locus not seen there may still be '
              'covered by unenumerated walks.\n')

    ctx_all = _rows(out + 'observed_contexts.tsv')
    ctx = sorted((r for r in ctx_all if r['catalogue_status'] == 'unpassed'), key=lambda r: -int(r['reads']))
    unseen = sum(1 for r in ctx_all if r['catalogue_status'] != 'unpassed')
    if unseen:
        items.append(f"- {unseen} observed cells are not seen in the listed layers of a catalogue past its limit "
                     f"(observed_contexts.tsv, catalogue_status): circuits of higher layers were not listed.")
    if ctx:
        items.append(f"- **{len(ctx)} observed routes no circuit closes** (observed_contexts.tsv; topology undetermined). "
                     f"closure_block: " +
                     ', '.join(f'{k} {v}' for k, v in collections.Counter(r.get('closure_block', '.') for r in ctx).most_common()) +
                     '. Top: ' +
                     '; '.join(f"{r['observed_route']} ({r['reads']} reads, {r.get('closure_block', '.')}: "
                               f"{r.get('closure_detail', '.')})" for r in ctx[:3]) + '.')
    w('## Not resolved\n')
    w('\n'.join(items) if items else 'Nothing.')
    w('')
    if doc.get('warnings'):
        w('## Warnings\n')
        w('\n'.join(f'- {x}' for x in doc['warnings']) + '\n')
    w('## Files\n')
    if res.get('path_evidence'):
        w('Retain `evidence/` with these results. It covers the mt graph input reads, not all candidate reads. '
          '`evidence/observed/read_paths.tsv` preserves retained landmark '
          'paths before bubble carrying and path filling, with the maps needed to decode them. '
          '`evidence/carried/read_nodes.tsv` projects reads onto the simplified graph; it must not be used '
          'to infer observed sequence-allele support or phase. These paths use different coordinate systems '
          'from the final mt graph. Before any audit, require `evidence/manifest.json` and verify all its '
          'file sizes and SHA-256 checksums; an interrupted export may be incomplete.\n')
    w(_table(['file', 'what'], [
        ['mitoweaver.json', 'version, command, inputs, parameters, stages (status, seconds), key numbers, warnings'],
        ['mt_graph.gfa', 'the mt graph'],
        ['junctions.tsv', 'every junction unit (R Z L T N V J)'],
        ['pairings.tsv', 'reads per pairing of each unit'],
        ['observed_contexts.tsv', 'local routes reads walk that no circuit closes (topology undetermined)'],
        ['states.tsv', 'entry x exit tables of the repeats'],
        ['linkage.tsv', 'association between two junctions one read passes'],
        ['circuits.tsv / .fa', 'candidate sub-conformations; sequences of the layer-0 ones'],
        *([['catalogue_groups.tsv / catalogue_cells.tsv', 'complete group keys, observed read IDs and cell coverage'],
           ['catalogue_coverage.json', 'coverage status, blocking evidence and the allowed transition graph']]
          if ci and ci.get('coverage_file') else []),
        *([['catalogue_structures.tsv / catalogue_variants.json', 'structural groups, local allele supports and unresolved ownership']]
          if ci and ci.get('structural_catalogue_file') else []),
        *([['catalogue_context_graph.json', 'oriented contexts, all concrete event origins, cycle certificates and proof guards; retain with catalogue_coverage.json']]
          if ci and ci.get('context_graph_file') else []),
        ['projection.fa / .tsv', 'a linear copy-number projection: a coordinate system, not a molecule or the master circle; its length is not a genome size'],
        ['reads.tsv', 'the source of every candidate read'],
        ['plastid.fa / .gfa', 'the plastid as Oatk assembled it'],
        ['numts.tsv', 'NUMTs of the nuclear assembly per mt node (the audit behind expected_numt_reads)'],
        *([['numt_catalogue.tsv', 'the NUMT list to count and compare, with reads across each boundary']]
          if res.get('numt_catalogue') else []),
        *([['orfs.tsv', 'ORFs of the mt graph (also across links) and the reads covering each whole ORF']]
          if res.get('orfs') else []),
        *([['core_genes.tsv / core_gene_hits.tsv / core_genes.json', 'final-graph homology, partial and dead-end evidence'],
           ['core_gene_scan/', 'retained scan queries, coordinate maps and HMMER output; keep for audit']]
          if core and core.get('status') == 'done' else []),
        ['COLUMNS.md', 'every column and name'],
        *([['evidence/', 'observed / carried read paths and decoding maps; retain for evidence and phase audits']]
          if res.get('path_evidence') else []),
        *([['evidence/bubbles/', 'per-event observed support, ZMWs, actual carry spans, relationships and schema']]
          if audit else []),
        *([['bait_candidates.json / .tsv; supplemental_baits.fa', 'accepted/rejected candidate intervals and sample-derived supplemental bait']]
          if o.get('candidate_ledger') else []),
        *([['cohort/', 'NUMT flanks and sequences for cohort steps (insertion sites, fossil pairings); keep']]
          if res.get('numt_catalogue') else []),
        ['work/', 'Keep for resuming runs. For mw chimeric, keep the original candidate reads for both targets '
                  'and references at their recorded paths (work/candidates.fa or the external --reads file).']]))
    with open(out + 'README.md', 'w') as f:
        f.write('\n'.join(L) + '\n')
    return dict(readme='README.md')
