"""Which conclusions depend on the nuclear depth D, at every estimate of it the sample gives.

D (reads per copy of the nuclear assembly: hifiasm's contig read depth when mw assemble made it, else raw bases /
assembly length) can be wrong where the reads or the assembly are unusual (heterozygous, low-accuracy reads,
polyploid). Rather than choosing, every rule that uses D is re-evaluated at each other estimate (contig_read_depth,
raw_over_assembly, hifiasm_kmer_peak where the histogram has a peak; no new parameter):
  new_sequence_round<k>   the nodes a gap-filling round accepts (joining reads above nuclear_bound((c + 1) x D x
                          span_fraction), per-base depth above nuclear_bound((c + 1) x D); the round runs with
                          one-gap reads above nuclear_bound(D x gate_span_fraction)). Exact from the round's own table; a first round
                          that never ran at D but would run at another estimate is rebuilt there (a failed rebuild
                          is reported, never stops the run). A round after one that changes is unevaluated.
  numt_sites              the NUMT sites the validity cap keeps and the reads typed numt_strong (same observations).
  pairings_mt_share       pairings.tsv mt_share with the typing at that estimate (numt_strong reads are nuclear_numt):
                          the mt reads it would type numt_strong leave; reads numt_strong only at D are counted.
  expected_numt_reads     proportional to D (pairings.tsv: x estimate / D).
and for each rule the D interval over which its outcome is the one reported (decisions_hold_for: their intersection,
between low and high; at an endpoint itself a rule may already differ).
Outputs depth_sensitivity.tsv and mitoweaver.json results.depth_sensitivity; nothing reported elsewhere changes.
"""
import csv
import os

from . import extend


def _rows(path):
    return list(csv.DictReader(open(path), delimiter='\t')) if os.path.exists(path) else []


def evaluate(D, estimates, rounds, src_dir, numt, excl_by_depth, rerun_first=None):
    """-> (summary, table rows). rerun_first(label, depth) -> accepted {node: seq} of a first round built at depth"""
    others = {k: v for k, v in estimates.items() if v and v != D}
    table, lows, highs, sensitive, unevaluated = [], [], [], set(), []
    def put(decision, label, depth, outcome, detail):
        table.append(dict(decision=decision, estimate=label, nuclear_depth=round(depth, 2), outcome=outcome,
                          detail=detail))
        if outcome in ('changed', 'unevaluated'):
            sensitive.add(decision)
    changed_before = set()                       # estimates at which an earlier round changed
    for info in rounds:
        k = info.get('round')
        rows = _rows(os.path.join(src_dir, f'extend{k}', 'new_sequence.tsv'))
        m = extend.depth_margin(info, rows, D)
        if m['low'] is not None:
            lows.append(m['low'])
        if m['high'] is not None:
            highs.append(m['high'])
        if m['unevaluated_below'] is not None:
            unevaluated.append(m['unevaluated_below'])
        here = {r['node'] for r in rows if r['accepted'] == 'True'}
        name = f'new_sequence_round{k}'
        for label, d in sorted(others.items()):
            if label in changed_before:
                put(name, label, d, 'unevaluated', 'earlier round changed')
                continue
            there = extend.accepted_at(info, rows, d)
            if there is None and k == 1 and rerun_first is not None:
                try:
                    acc = rerun_first(label, d)
                except Exception as e:                   # an audit: never stops the run
                    put(name, label, d, 'unevaluated', f'rebuild failed: {type(e).__name__}: {e}'[:200])
                else:
                    put(name, label, d, 'changed' if acc else 'same',
                        f'rebuilt: {len(acc)} nodes {sum(len(x) for x in acc.values())} bp (D: 0)')
            elif there is None:
                put(name, label, d, 'unevaluated', 'not run at D')
            else:
                outcome = 'same' if there == here else 'changed'
                put(name, label, d, outcome, f'nodes {len(there)} (D: {len(here)})' +
                    (f"; differ {','.join(sorted(there ^ here))}" if there != here else ''))
            if table[-1]['outcome'] != 'same':
                changed_before.add(label)
    cap = (numt or {}).get('cap_margin') or {}
    if cap.get('low') is not None:
        lows.append(cap['low'])
    if cap.get('high') is not None:
        highs.append(cap['high'])
    for label, d in sorted(others.items()):
        alt = (numt or {}).get('by_depth', {}).get(label)
        if alt is None or not (numt or {}).get('sites'):
            put('numt_sites', label, d, 'not_applicable', '.')
        else:
            changed = alt['reads_changed'] > 0 or alt['sites_kept'] != numt.get('sites_kept')
            put('numt_sites', label, d, 'changed' if changed else 'same',
                f"sites {alt['sites_kept']} (D: {numt.get('sites_kept')}); strong mt reads {alt['mt_reads_numt_strong']} "
                f"(D: {numt.get('mt_reads_numt_strong')}); calls changed {alt['reads_changed']}")
        x = (excl_by_depth or {}).get(label)
        if x is not None:
            put('pairings_mt_share', label, d, 'changed' if x['cells_changed_over_1pt'] else 'same',
                f"max {x['max_share_change']:.3f} {x['cell']}; cells > 0.01: {x['cells_changed_over_1pt']}; "
                f"reads leaving {x['reads_leaving']}, returning {x['reads_returning']}")
        put('expected_numt_reads', label, d, 'scaled', f'x{d / D:.2f}')
    lo, hi = max(lows, default=None), min(highs, default=None)
    summary = dict(nuclear_depth=D, estimates={k: round(v, 2) for k, v in estimates.items()},
                   decisions_hold_for=dict(low=None if lo is None else round(lo, 2),
                                           high=None if hi is None else round(hi, 2)),
                   new_sequence_unevaluated_below=round(max(unevaluated), 2) if unevaluated else None,
                   sensitive=sorted(sensitive), file='depth_sensitivity.tsv')
    return summary, table


def write(table, path):
    fields = ['decision', 'estimate', 'nuclear_depth', 'outcome', 'detail']
    with open(path, 'w') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(table)
