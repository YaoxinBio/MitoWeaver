"""One line per sample, from the samples' mitoweaver.json files: what to compare across samples and what to check first.

mw samples RUN [RUN ...] > samples.tsv

Compare the mt graph, repeats, long stems, structural layer-0 walks and major transitions with their evidence
limits. Concrete allele paths may multiply without adding structures: use layer0_structures separately from
the legacy layer0_circuits column. Reported for context, not as molecule counts: all circuits, compound
circuits and minor transitions grow with depth (more rare pairings reach 3 reads; library A / library B of one cultivar:
137 / 24 circuits at 19,499 / 12,829 mt reads, the same 32 major transitions and 6 layer-0 circuits). `check` lists
what to look at before trusting a sample: a stage that failed, warnings that change conclusions, no circuit, a
truncated catalogue, groups of read counts no circuit passes, few mt reads, many unexplained reads.
high_support_popped_forks / bubble_max_share: graph forks at which a weaker branch of >= 50 reads and >= 20 %
of the heavier one was removed, and the largest weaker/heavier ratio (>= 50 reads). They are not independent
physical loci or phased haplotypes. Review >= 3 forks or a single near-balanced event (ratio >= 0.8).
bubble_loci is retained as a legacy alias for the fork count.
"""
import argparse
import csv
import json
import os
import sys

from . import qc

COLUMNS = ['sample', 'status', 'mitoweaver', 'mt_reads', 'unexplained_reads', 'nuclear_depth', 'extension_bp', 'graph_bp',
           'nodes', 'links', 'repeat_regions', 'zero_length', 'long_stems', 'tips', 'rare_nodes', 'variants',
           'rare_links', 'nuclear_level_bp', 'numts', 'numt_kb', 'organelle_contig_kb', 'catalogue_numts', 'catalogue_numts_supported', 'catalogue_diverged_5pct', 'graph_qc', 'layer0_circuits', 'layer0_lengths_kb', 'transitions_major', 'transitions_minor', 'circuits',
           'compound', 'contradicted', 'share_fit', 'unpassed_groups', 'bubble_loci', 'bubble_max_share', 'warnings',
           'source_depth_status', 'high_support_popped_forks', 'bubble_review_status',
           'catalogue_status', 'coverage_status', 'unpassed_observed_cells', 'unpassed_observed_unique_reads',
           'visit_bound_cells', 'witness_search_status',
           'structural_circuits', 'layer0_structures', 'variant_representation_status',
           'core_present', 'core_partial', 'core_not_detected', 'core_dead_end', 'check']
MIN_MT_READS = 3000
# warnings that change conclusions ('of 24 core mt genes': fewer than 24; a lower Oatk floor alone is information)
CRITICAL = ('no nuclear assembly', 'nuclear depth unknown', 'no mt node >= 5 kb', 'at the nuclear level',
            'of 24 core mt genes', 'bubble loci had a popped weaker branch', 'high-support popped forks')
MAX_UNEXPLAINED = 0.05


def row(run):
    d = json.load(open(os.path.join(run, 'mitoweaver.json')))
    res, st = d.get('results', {}), d.get('stages', {})
    rd, g, j, c = res.get('reads', {}), res.get('mt_graph', {}), res.get('junctions', {}), res.get('circuits', {})
    unfinished = [k for k, v in st.items() if v.get('status') != 'done']
    built = st.get('build', {}).get('result') or {}                  # the mt graph builder's summary
    ext = sum(r.get('accepted_bp') or 0 for r in st.get('source', {}).get('result', {}).get('extension', []))
    lengths = []
    tsv = os.path.join(run, 'circuits.tsv')
    if c and os.path.exists(tsv):
        lengths = [round(int(r['bp']) / 1000, 1) for r in csv.DictReader(open(tsv), delimiter='\t') if r['layer'] == '0']
    cand = sum(v for k, v in rd.items() if isinstance(v, int))
    check = [f'stage {k} {st[k].get("status")}' for k in unfinished]
    status = d.get('status', 'done')
    if unfinished:
        status = 'running' if all(st[k].get('status') == 'running' for k in unfinished) else 'failed'
    elif status != 'done':
        check.append('run ' + status)
    candidate = res.get('candidate_qc') or {}
    if candidate.get('status') == 'candidate_inflation' and status != 'candidate_inflation':
        check.append('candidate_inflation (override)')
    if candidate.get('mt_signal_weak'):
        check.append('mt_signal_weak')
    core = res.get('core_genes') or {}
    core_done = core.get('status') == 'done'
    check += [w for w in d.get('warnings', []) if any(k in w for k in CRITICAL) and
              not (core_done and w.startswith("Oatk's mt contigs carry"))]
    if core_done:
        partial = [g['gene'] for g in core['genes'] if g['sequence_status'] == 'partial']
        for label, names in [('partial core-profile evidence', partial), ('core profiles not detected', core['not_detected']),
                             ('core-profile evidence on dead-end nodes', core['dead_end'])]:
            if names:
                check.append(label + ': ' + ', '.join(names))
    source_qc = qc.from_results(res)
    if source_qc['status'] == 'not_separated':
        check.append('source ambiguity: mt and nuclear depths are not separated by the current QC band')
    bubble_qc = res.get('bubble_qc') or qc.bubble_review(built)
    if bubble_qc['status'] == 'review' and not any('popped' in item for item in check):
        check.append('popped-branch sequence evidence needs review: ' + ', '.join(bubble_qc['reasons']))
    if c and not c.get('circuits'):
        check.append('no circuit')
    if c.get('truncated'):
        t = c.get('complete_through_layer')
        check.append(f'catalogue past the limit: complete through layer {t}' if t is not None and t >= 0
                     else 'catalogue truncated')
    if c.get('share_groups_unpassed'):
        check.append(f"{c['share_groups_unpassed']} count groups in no circuit")
    if c.get('unpassed_observed_cells'):
        check.append(f"{c['unpassed_observed_cells']} observed cells outside the bounded catalogue")
    if c.get('variant_representation_status') == 'partial':
        check.append('variant representation is partial; inspect catalogue_variants.json')
    gq = res.get('graph_qc') or {}
    if gq.get('status') in ('provisional', 'review'):
        check.append(f"graph QC {gq['status']}: {', '.join(gq.get('rules', []))}")
    if g.get('mt_reads') is not None and g['mt_reads'] < MIN_MT_READS:
        check.append(f"< {MIN_MT_READS} mt reads")
    if cand and rd.get('unexplained', 0) > MAX_UNEXPLAINED * cand:
        check.append(f"> {MAX_UNEXPLAINED:.0%} unexplained reads")
    v = dict(sample=d.get('sample'), status=status, mitoweaver=d.get('mitoweaver', {}).get('version'),
             mt_reads=g.get('mt_reads'), unexplained_reads=rd.get('unexplained', 0),
             nuclear_depth=round(rd['nuclear_depth'], 1) if rd.get('nuclear_depth') else '.', extension_bp=ext,
             graph_bp=g.get('bp'), nodes=g.get('nodes'), links=g.get('links'),
             repeat_regions=j.get('repeat_regions'), zero_length=j.get('zero_length'), long_stems=j.get('long_stems'),
             tips=j.get('tips'), rare_nodes=j.get('rare_nodes'), variants=j.get('variants'), rare_links=j.get('rare_links'),
             nuclear_level_bp=sum(x['bp'] for x in j.get('nuclear_level_nodes', [])),
             numts=res.get('assembly', {}).get('numts'),
             numt_kb=round(res['assembly']['numt_bp'] / 1000, 1) if res.get('assembly') else None,
             organelle_contig_kb=round(res['assembly']['organelle_contig_bp'] / 1000, 1) if res.get('assembly') else None,
             catalogue_numts=(res.get('numt_catalogue') or {}).get('numts', '.'),
             catalogue_numts_supported=(res.get('numt_catalogue') or {}).get('supported_both_boundaries', '.'),
             catalogue_diverged_5pct=(res.get('numt_catalogue') or {}).get('diverged_5pct', '.'),
             graph_qc=(res.get('graph_qc') or {}).get('status', '.'),
             layer0_circuits=c.get('by_layer', {}).get('0', 0) if c else '.',
             layer0_lengths_kb=','.join(map(str, lengths)) or '.',
             transitions_major=c.get('transitions_major'), transitions_minor=c.get('transitions_minor'),
             circuits=c.get('circuits'), compound=c.get('compound'), contradicted=c.get('contradicted'),
             share_fit=c.get('share_fit'), unpassed_groups=c.get('share_groups_unpassed'),
             bubble_loci=built.get('bubble_loci_high_support'), bubble_max_share=built.get('bubble_max_share'),
             source_depth_status=source_qc['status'], high_support_popped_forks=bubble_qc['high_support_popped_forks'],
             bubble_review_status=bubble_qc['status'],
             catalogue_status=c.get('catalogue_status', 'not_run' if not c else 'truncated' if c.get('truncated') else
                                    'empty' if not c.get('circuits') else 'complete'),
             coverage_status=c.get('coverage_status', 'unavailable'),
             unpassed_observed_cells=c.get('unpassed_observed_cells'),
             unpassed_observed_unique_reads=c.get('unpassed_observed_unique_reads'),
             visit_bound_cells=c.get('visit_bound_cells'), witness_search_status=c.get('witness_search_status'),
             structural_circuits=c.get('structural_circuits'),
             layer0_structures=c.get('structural_by_layer', {}).get('0'),
             variant_representation_status=c.get('variant_representation_status'),
             core_present=core.get('present'), core_partial=core.get('partial'),
             core_not_detected=len(core['not_detected']) if core_done else None,
             core_dead_end=len(core['dead_end']) if core_done else None,
             warnings=len(d.get('warnings', [])), check='; '.join(check) or 'ok')
    return {k: '.' if v[k] is None else v[k] for k in COLUMNS}


def main(argv=None):
    parser = argparse.ArgumentParser(prog='mw samples', description=__doc__.splitlines()[0])
    parser.add_argument('runs', metavar='RUN', nargs='+')
    runs = parser.parse_args(argv).runs
    w = csv.DictWriter(sys.stdout, COLUMNS, delimiter='\t', lineterminator='\n')
    w.writeheader()
    for r in runs:
        if os.path.exists(os.path.join(r, 'mitoweaver.json')):
            w.writerow(row(r))
        else:
            w.writerow({k: '.' for k in COLUMNS} | dict(sample=os.path.basename(r.rstrip('/')), status='no mitoweaver.json',
                                                       check='missing run metadata'))


if __name__ == '__main__':
    main()
